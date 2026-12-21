#!/usr/bin/env python3
"""
fig4_particle_profiles.py — воспроизведение Fig.4 (Fessler & Eaton 1999):
профили U_p/U_0 по y/H на станциях x/H = 2,5,7,9,12.
Запуск: python3 fig4_particle_profiles.py [--x0 0.1] [--U0 10.5]
"""
import argparse, glob, re
import numpy as np
import matplotlib.pyplot as plt
from xml.etree import ElementTree as ET
from pathlib import Path

plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.alpha": 0.25, "grid.linestyle": "--"})

# --- геометрия (blockMeshDict) ---
H      = 0.0267      # step height
y_top  = 0.0667      # top wall
xA = np.linspace(0.0025, 0.0975, 20);  yA = np.linspace(0.0287, 0.0647, 10)
xB = np.linspace(0.102, 0.498, 100);   yB = np.linspace(0.001335, 0.025365, 10)
xC = np.linspace(0.102, 0.498, 100);   yC = np.linspace(0.0287, 0.0647, 10)
centers = np.array([(x, y) for y in yA for x in xA] +
                   [(x, y) for y in yB for x in xB] +
                   [(x, y) for y in yC for x in xC])

def parse_vtu(path):
    root = ET.parse(path).getroot()
    piece = root.find(".//Piece")
    pts = np.fromstring(piece.find(".//Points/DataArray").text, sep=" ").reshape(-1, 3)
    vel = np.fromstring(piece.find(".//PointData/DataArray[@Name='U_p']").text, sep=" ").reshape(-1, 3)
    hits = np.fromstring(piece.find(".//PointData/DataArray[@Name='hitCount']").text, sep=" ", dtype=int)
    return pts, vel, hits

def read_U_field(time_dir):
    """Читает internalField U из последнего времени, возвращает (centers, Ux)."""
    text = (Path(time_dir) / "U").read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<vector>\s*\d+\s*\((.*?)\)\s*;', text, re.S)
    if not m:
        return None
    rows = [list(map(float, v.strip('() \n').split())) for v in m.group(1).strip().split('\n') if v.strip()]
    vecs = np.array(rows)
    n = min(len(vecs), len(centers))
    return centers[:n], vecs[:n, 0]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--x0", type=float, default=0.1, help="x координата уступа [m]")
    ap.add_argument("--U0", type=float, default=10.5, help="centreline velocity [m/s]")
    ap.add_argument("--dx", type=float, default=0.002, help="x-окно станции [m]")
    ap.add_argument("--nbins", type=int, default=24)
    args = ap.parse_args()

    # --- поле жидкости (последний кадр) ---
    times = sorted([d for d in Path('.').iterdir() if d.is_dir() and re.match(r'^[\d.]+$', d.name)],
                   key=lambda d: float(d.name))
    fluid = read_U_field(times[-1]) if times else None

    # --- все VTU ---
    files = sorted(glob.glob("particles_*.vtu"),
                   key=lambda f: float(re.search(r"particles_([\d.eE+\-]+)\.vtu", f).group(1)))
    if not files:
        raise FileNotFoundError("No particles_*.vtu")
    X, Y, VX = [], [], []
    for f in files:
        pts, vel, hits = parse_vtu(f)
        alive = (pts[:, 0] < 1e5) & (pts[:, 1] < 1e5) & (hits == 0)
        X.append(pts[alive, 0]); Y.append(pts[alive, 1]); VX.append(vel[alive, 0])
    X, Y, VX = np.concatenate(X), np.concatenate(Y), np.concatenate(VX)
    print(f"Collected {len(X)} particle samples over {len(files)} frames")

    stations = [2, 5, 7, 9, 12]
    yb = np.linspace(0, y_top / H, args.nbins + 1)
    yc = 0.5 * (yb[:-1] + yb[1:])

    fig, axes = plt.subplots(1, len(stations), figsize=(4.2 * len(stations), 4.2))
    for ax, xH in zip(axes, stations):
        xs = args.x0 + xH * H                       # x в метрах (отсчёт от уступа)
        m = (np.abs(X - xs) < args.dx / 2)
        if m.sum() < 10:
            ax.text(0.5, 0.5, "no data", ha='center', va='center', transform=ax.transAxes)
        else:
            idx = np.digitize(Y[m] / H, yb) - 1
            vx, vy = VX[m], Y[m] / H
            mean = np.array([vx[idx == k].mean() if np.sum(idx == k) > 0 else np.nan for k in range(args.nbins)])
            std  = np.array([vx[idx == k].std()  if np.sum(idx == k) > 1 else np.nan for k in range(args.nbins)])
            sem  = np.array([vx[idx == k].std() / np.sqrt(np.sum(idx == k)) if np.sum(idx == k) > 1 else np.nan for k in range(args.nbins)])
            ax.errorbar(mean / args.U0, yc, xerr=sem, fmt='o-', ms=4, lw=1.6,
                        ecolor='tab:red', elinewidth=1.0, capsize=2,
                        color='tab:red', label=r"$U_p/U_0$ (GPU)")
            ax.fill_betweenx(yc, (mean - std) / args.U0, (mean + std) / args.U0,
                             alpha=0.15, color='tab:red', label="±1 std")
        # профиль жидкости на той же станции
        if fluid is not None:
            fc, fu = fluid
            mf = np.abs(fc[:, 0] - xs) < args.dx / 2
            if mf.sum() > 0:
                ifidx = np.digitize(fc[mf, 1] / H, yb) - 1
                fmean = np.array([fu[mf][ifidx == k].mean() if np.sum(ifidx == k) > 0 else np.nan for k in range(args.nbins)])
                ax.plot(fmean / args.U0, yc, 'k--', lw=1.6, label=r"$U_x/U_0$ (fluid)")
        ax.axhline(1.0, color='gray', ls=':', lw=0.8, alpha=0.5)
        ax.set_xlim(0, 1.3)
        ax.set_ylim(0, y_top / H)
        ax.set_xlabel(r"$U_p/U_0$")
        ax.set_ylabel(r"$y/H$")
        ax.set_title(f"$x/H = {xH}$")
        if xH == 2:
            ax.legend(frameon=False, fontsize=8, loc='lower right')
    fig.suptitle(r"Fig.4 analog — particle streamwise mean velocities "
                 f"(glass 150 μm, St≈7, $U_0$={args.U0} m/s)", y=1.02)
    plt.tight_layout()
    plt.savefig("fig4_particle_profiles.svg", bbox_inches='tight')
    plt.savefig("fig4_particle_profiles.pdf", bbox_inches='tight')
    print("Saved fig4_particle_profiles.svg / .pdf")
    plt.show()

if __name__ == "__main__":
    main()