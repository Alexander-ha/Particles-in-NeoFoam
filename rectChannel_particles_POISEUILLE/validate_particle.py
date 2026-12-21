#!/usr/bin/env python3
"""
validation_analytics.py — отдельные графики валидации в векторном формате.
"""
import glob
import re
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt


plt.rcParams.update({
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "font.size": 11,
})


def read_particle_properties(path="constant/particleProperties"):
    text = Path(path).read_text()
    text = re.sub(r"//.*", "", text)
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)

    def get_scalar(name, default):
        m = re.search(rf"\b{name}\s+([0-9eE.+\-]+)\s*;", text)
        return float(m.group(1)) if m else default

    def get_vec(name, default):
        m = re.search(
            rf"\b{name}\s*\(\s*([0-9eE.+\-]+)\s+([0-9eE.+\-]+)\s+([0-9eE.+\-]+)\s*\)\s*;",
            text,
        )
        return tuple(float(m.group(i)) for i in (1, 2, 3)) if m else default

    return {
        "dp": get_scalar("diameter", 1e-4),
        "rho_p": get_scalar("particleDensity", 2500.0),
        "rho_f": get_scalar("fluidDensity", 1000.0),
        "nu_f": get_scalar("fluidViscosity", 1e-6),
        "gravity": get_vec("gravity", (0.0, -9.81, 0.0)),
        "startTime": get_scalar("startTime", 0.0),
    }


def parse_vtu(path):
    root = ET.parse(path).getroot()
    piece = root.find(".//Piece")
    pts = np.fromstring(piece.find(".//Points/DataArray").text, sep=" ").reshape(-1, 3)
    vel = np.fromstring(
        piece.find(".//PointData/DataArray[@Name='U_p']").text, sep=" "
    ).reshape(-1, 3)
    hits = np.fromstring(
        piece.find(".//PointData/DataArray[@Name='hitCount']").text, sep=" ", dtype=int
    )
    return pts, vel, hits


def solve_poiseuille_settling(t_eval, y_min, y_max, u_max, dp, nu_f, tau_p, g_eff, n_y=40):
    H = 0.5 * (y_max - y_min)
    y_c = 0.5 * (y_max + y_min)
    margin = 0.02 * (y_max - y_min)
    y0_grid = np.linspace(y_min + margin, y_max - margin, n_y)

    def rhs(t, state):
        y, vx, vy = state
        ux = u_max * max(0.0, 1.0 - ((y - y_c) / H) ** 2)
        re_p = np.hypot(ux - vx, vy) * dp / nu_f
        f_drag = (1.0 + 0.15 * re_p**0.687) if re_p < 1000.0 else (0.0183 * re_p)
        inv_tau_eff = f_drag / tau_p
        return [vy, inv_tau_eff * (ux - vx), -inv_tau_eff * vy + g_eff]

    vy_ensemble = []
    t_end = max(t_eval[-1], 1e-12)
    for y0 in y0_grid:
        sol = solve_ivp(
            rhs, [0.0, t_end], [y0, 0.0, 0.0],
            t_eval=t_eval, rtol=1e-9, atol=1e-11
        )
        vy_ensemble.append(sol.y[2])
    return np.mean(vy_ensemble, axis=0)


def savefig(name):
    """Сохраняет в SVG и PDF."""
    plt.tight_layout()
    plt.savefig(f"{name}.svg", bbox_inches='tight')
    plt.savefig(f"{name}.pdf", bbox_inches='tight')
    print(f"Saved: {name}.svg / .pdf")
    plt.close()


def main():
    cfg = read_particle_properties()
    dp = cfg["dp"]
    rho_p = cfg["rho_p"]
    rho_f = cfg["rho_f"]
    nu_f = cfg["nu_f"]
    g_y = cfg["gravity"][1]
    t_start = cfg["startTime"]

    mu_f = rho_f * nu_f
    tau_p = (rho_p * dp**2) / (18.0 * mu_f)
    g_eff = g_y * (1.0 - rho_f / rho_p)
    v_t = tau_p * g_eff

    vtu_files = []
    for f in glob.glob("particles_*.vtu"):
        m = re.search(r"particles_([0-9eE.+\-]+)\.vtu$", f)
        if m:
            vtu_files.append((float(m.group(1)), f))
    vtu_files.sort(key=lambda x: x[0])

    if not vtu_files:
        raise FileNotFoundError("Файлы particles_*.vtu не найдены.")

    times, vy_mean, vy_std, vy_sem, n_free, n_total, mean_hits = [], [], [], [], [], [], []
    last_pts, last_vel, last_hits = None, None, None

    for t, f in vtu_files:
        pts, vel, hits = parse_vtu(f)
        free = (hits == 0) & (pts[:, 0] >= 0.0) & (pts[:, 0] <= 0.5) & (pts[:, 1] >= 0.0) & (pts[:, 1] <= 0.1)
        if np.any(free):
            times.append(t - t_start)
            vy_mean.append(np.mean(vel[free, 1]))
            vy_std.append(np.std(vel[free, 1]))
            vy_sem.append(np.std(vel[free, 1]) / np.sqrt(np.sum(free)))
            n_free.append(int(np.sum(free)))
            n_total.append(len(hits))
            mean_hits.append(float(np.mean(hits)))
        last_pts, last_vel, last_hits = pts, vel, hits

    times = np.array(times)
    vy_mean = np.array(vy_mean)
    vy_std = np.array(vy_std)
    vy_sem = np.array(vy_sem)
    n_free = np.array(n_free)
    n_total = np.array(n_total)
    mean_hits = np.array(mean_hits)

    free_last = (last_hits == 0) & (last_pts[:, 0] >= 0.0) & (last_pts[:, 0] <= 0.5) & (last_pts[:, 1] >= 0.0) & (last_pts[:, 1] <= 0.1)
    dev_mask = free_last & (last_pts[:, 0] >= 0.35)
    vx_all = last_vel[free_last, 0]
    vx_last = last_vel[dev_mask, 0]
    vy_last = last_vel[free_last, 1]
    y_pois = last_pts[dev_mask, 1]
    has_flow = np.max(np.abs(vx_all)) > 1e-6

    t_eval = np.maximum(times, 0.0)
    vy_stokes = v_t * (1.0 - np.exp(-t_eval / tau_p))

    def rhs_settling(t, y):
        vy = y[0]
        re_p = abs(vy) * dp / nu_f
        f_drag = (1.0 + 0.15 * re_p**0.687) if re_p < 1000.0 else (0.0183 * re_p)
        return [-(f_drag / tau_p) * vy + g_eff]

    sol = solve_ivp(
        rhs_settling, [0.0, max(t_eval[-1], 1e-12)], [0.0],
        t_eval=t_eval, rtol=1e-11, atol=1e-13
    )
    vy_sn = sol.y[0]

    y_min, y_max = 0.0, 0.1
    u_max_est = np.percentile(vx_last, 99) if has_flow else 0.0
    vy_pois_sn = solve_poiseuille_settling(
        t_eval, y_min, y_max, u_max_est, dp, nu_f, tau_p, g_eff, n_y=40
    ) if has_flow else vy_sn

    mask = times > 0
    denom = max(abs(v_t), 1e-15)
    err_stokes_t = np.abs(vy_mean - vy_stokes) / denom * 100.0
    err_sn_t = np.abs(vy_mean - vy_sn) / denom * 100.0
    err_pois_sn_t = np.abs(vy_mean - vy_pois_sn) / denom * 100.0

    err_stokes_max = np.max(err_stokes_t[mask]) if np.any(mask) else 0.0
    err_sn_max = np.max(err_sn_t[mask]) if np.any(mask) else 0.0
    err_sn_l2 = np.sqrt(np.mean((vy_mean[mask] - vy_sn[mask]) ** 2)) / denom * 100.0 if np.any(mask) else 0.0
    err_pois_sn_max = np.max(err_pois_sn_t[mask]) if np.any(mask) else 0.0
    err_pois_sn_l2 = np.sqrt(np.mean((vy_mean[mask] - vy_pois_sn[mask]) ** 2)) / denom * 100.0 if np.any(mask) else 0.0

    print("=== Validation Summary ===")
    print(f"dp = {dp:.3e} m | rho_p = {rho_p:.1f} | rho_f = {rho_f:.1f} | nu_f = {nu_f:.3e}")
    print(f"tau_p = {tau_p:.4e} s | v_t (Stokes) = {v_t:.5e} m/s | Re_p(v_t) = {abs(v_t)*dp/nu_f:.4f}")
    print(f"VTU snapshots: {len(vtu_files)} | Free particles at last step: {n_free[-1]}")
    print(f"Settling L_inf rel. error vs Stokes:                  {err_stokes_max:.4f}%")
    print(f"Settling L_inf rel. error vs 1D Schiller-Naumann:     {err_sn_max:.4f}%")
    print(f"Settling L_2   rel. error vs 1D Schiller-Naumann:     {err_sn_l2:.4f}%")
    print(f"Settling L_inf rel. error vs 2D Poiseuille-SN ODE:    {err_pois_sn_max:.4f}%")
    print(f"Settling L_2   rel. error vs 2D Poiseuille-SN ODE:    {err_pois_sn_l2:.4f}%")

    norm_vt = v_t if abs(v_t) > 1e-15 else 1.0

    # ========== plot 1: Settling velocity ==========
    fig, ax = plt.subplots(figsize=(8, 5))
    t_fine = np.linspace(0.0, max(t_eval[-1], 1e-12), 300)
    ax.plot(t_fine / tau_p, (v_t * (1.0 - np.exp(-t_fine / tau_p))) / norm_vt, "k:", lw=1.5, label="Stokes 1D")
    ax.plot(t_eval / tau_p, vy_sn / norm_vt, "b--", lw=1.5, label="Schiller–Naumann 1D")
    if has_flow:
        ax.plot(t_eval / tau_p, vy_pois_sn / norm_vt, "g-", lw=1.8, label="Poiseuille–SN 2D")
    ax.plot(t_eval / tau_p, vy_mean / norm_vt, "r-", lw=1.6, label="GPU mean (free)")

    ax.set_xlabel(r"$(t - t_0) / \tau_p$")
    ax.set_ylabel(r"$v_y / v_t$")
    ax.set_title("Settling Velocity Validation")
    ax.legend(frameon=True, fontsize=9, loc="lower right")
    savefig("fig_settling_velocity")

    # ========== plot 2: Error evolution ==========
    fig, ax = plt.subplots(figsize=(8, 5))
    if has_flow:
        ax.semilogy(t_eval[mask] / tau_p, np.maximum(err_pois_sn_t[mask], 1e-6), "g-", lw=1.8, label="vs 2D Poiseuille–SN")
    ax.semilogy(t_eval[mask] / tau_p, np.maximum(err_sn_t[mask], 1e-6), "b--", lw=1.5, label="vs 1D Schiller–Naumann")
    ax.semilogy(t_eval[mask] / tau_p, np.maximum(err_stokes_t[mask], 1e-6), "k:", lw=1.4, alpha=0.7, label="vs 1D Stokes")
    ax.axhline(err_pois_sn_l2, color="tab:green", ls=":", lw=1.5, label=rf"$L_2$ (2D) = {err_pois_sn_l2:.2f}%")
    ax.set_xlabel(r"$(t - t_0) / \tau_p$")
    ax.set_ylabel("Relative error [%]")
    ax.set_title("Settling Error Evolution")
    ax.legend(frameon=True, fontsize=9)
    savefig("fig_error_evolution")

    # ========== plot 3: Channel velocity profile с uncertainty ==========
    if has_flow:
        H = 0.5 * (y_max - y_min)
        y_c = 0.5 * (y_max + y_min)
        y_grid = np.linspace(y_min, y_max, 200)
        u_pois = u_max_est * np.maximum(0.0, 1.0 - ((y_grid - y_c) / H) ** 2)
        u_pois_at_p = u_max_est * np.maximum(0.0, 1.0 - ((y_pois - y_c) / H) ** 2)
        err_vx_l2 = np.sqrt(np.mean((vx_last - u_pois_at_p) ** 2)) / max(u_max_est, 1e-15) * 100.0
        print(f"Poiseuille L_2 rel. error in v_x(y) (U_max≈{u_max_est:.4f} m/s): {err_vx_l2:.2f}%")


        n_bins = 60
        bins = np.linspace(y_min, y_max, n_bins + 1)
        bin_centers = 0.5 * (bins[:-1] + bins[1:])
        idx = np.digitize(y_pois, bins) - 1
        vx_bin = np.array([np.mean(vx_last[idx == k]) if np.sum(idx == k) > 0 else np.nan for k in range(n_bins)])
        vx_bin_std = np.array([np.std(vx_last[idx == k]) if np.sum(idx == k) > 1 else np.nan for k in range(n_bins)])
        vx_bin_sem = np.array([np.std(vx_last[idx == k]) / np.sqrt(np.sum(idx == k)) if np.sum(idx == k) > 1 else np.nan for k in range(n_bins)])

        fig, ax = plt.subplots(figsize=(7, 6))
        ax.scatter(vx_last[::3], y_pois[::3], s=2, alpha=0.15, c="tab:red", label="Particles GPU ($x \\geq 0.35$)")
        ax.plot(vx_bin, bin_centers, "b-", lw=1.8, label="Binned mean")
        # Uncertainty region: ±1 std (spread within bin)
        ax.fill_betweenx(bin_centers, vx_bin - vx_bin_std, vx_bin + vx_bin_std,
                         alpha=0.2, color="blue", label="±1 std (bin spread)")
        # Error bars: SEM (uncertainty of the mean)
        valid = ~np.isnan(vx_bin_sem)
        ax.errorbar(vx_bin[valid], bin_centers[valid],
                    xerr=vx_bin_sem[valid], fmt='none',
                    ecolor='blue', alpha=0.6, capsize=2, elinewidth=1.0)
        ax.plot(u_pois, y_grid, "k--", lw=1.8, label=rf"Poiseuille ($U_{{\max}}={u_max_est:.3f}$)")
        ax.set_xlabel(r"$u_x, v_x$ [m/s]")
        ax.set_ylabel(r"$y$ [m]")
        ax.set_title(f"Channel Profile ($t={vtu_files[-1][0]:.3f}$ s, $L_2={err_vx_l2:.2f}$%)")
        ax.legend(frameon=True, fontsize=9)
        savefig("fig_channel_profile")

    # ========== plot 4: Spatial distribution ==========
    fig, ax = plt.subplots(figsize=(10, 5))
    hit_mask = ~free_last
    if np.any(hit_mask):
        ax.scatter(last_pts[hit_mask, 0][::5], last_pts[hit_mask, 1][::5],
                   s=2, c="lightgray", alpha=0.4, label="Outside / hit")
    sc = ax.scatter(last_pts[free_last, 0][::4], last_pts[free_last, 1][::4],
                    s=3, c=vx_all[::4] if has_flow else vy_last[::4],
                    cmap="viridis", alpha=0.7)
    cbar = plt.colorbar(sc, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label(r"$v_x$ [m/s]" if has_flow else r"$v_y$ [m/s]")
    ax.set_xlabel(r"$x$ [m]")
    ax.set_ylabel(r"$y$ [m]")
    ax.set_title(f"Spatial Distribution ($t={vtu_files[-1][0]:.3f}$ s)")
    ax.legend(frameon=False, fontsize=9)
    savefig("fig_spatial_distribution")

    # ========== plot 5: Domain retention & wall hits ==========
    fig, ax = plt.subplots(figsize=(8, 5))
    frac_free = n_free / np.maximum(n_total, 1) * 100.0
    l1 = ax.plot(t_eval, frac_free, "tab:blue", lw=1.8, label="In-domain particles [%]")
    ax.set_xlabel("Time [s]")
    ax.set_ylabel("In-domain particles [%]", color="tab:blue")
    ax.tick_params(axis="y", labelcolor="tab:blue")

    ax_r = ax.twinx()
    ax_r.spines["top"].set_visible(False)
    l2 = ax_r.plot(t_eval, mean_hits, "tab:orange", ls="--", lw=1.5, label="Mean hits / particle")
    ax_r.set_ylabel("Mean wall hits", color="tab:orange")
    ax_r.tick_params(axis="y", labelcolor="tab:orange")
    ax_r.grid(False)

    lines = l1 + l2
    ax.legend(lines, [l.get_label() for l in lines], frameon=True, fontsize=9, loc="center right")
    ax.set_title("Domain Retention & Wall Hits")
    savefig("fig_retention_hits")

    # ========== plot 6: Velocity PDF ==========
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.hist(vy_last, bins=80, density=True, color="tab:red", alpha=0.55, edgecolor="none", label="GPU free $v_y$")
    ax.axvline(vy_pois_sn[-1], color="g", ls="-", lw=1.8, label=rf"$v_{{t,\mathrm{{2D}}}}={vy_pois_sn[-1]:.4f}$")
    ax.axvline(vy_sn[-1], color="b", ls="--", lw=1.5, label=rf"$v_{{t,\mathrm{{SN}}}}={vy_sn[-1]:.4f}$")
    ax.axvline(v_t, color="k", ls=":", lw=1.5, label=rf"$v_{{t,\mathrm{{Stokes}}}}={v_t:.4f}$")
    vy_mean_last = np.mean(vy_last)
    vy_std_last = np.std(vy_last)
    ax.axvspan(vy_mean_last - vy_std_last, vy_mean_last + vy_std_last,
               alpha=0.15, color="red", label=f"±1 std = {vy_std_last:.4f}")
    ax.set_xlabel(r"$v_y$ [m/s]")
    ax.set_ylabel("PDF")
    ax.set_title(f"Vertical Velocity PDF ($t={vtu_files[-1][0]:.3f}$ s)")
    ax.legend(frameon=True, fontsize=9)
    savefig("fig_velocity_pdf")

    print("\n=== All figures saved (SVG + PDF) ===")


if __name__ == "__main__":
    main()