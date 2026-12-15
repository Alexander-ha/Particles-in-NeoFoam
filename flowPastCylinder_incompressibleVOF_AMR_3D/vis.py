#!/usr/bin/env python3
"""
Lift decomposition for fully-wetted cylinder:
  Cl_p = Cl_p_rgh + Clb,   Clb = pi/2 * Bo/We
  Rl   = Cl_p - Cl_p_rgh - Clb
"""
import glob
import pandas as pd
import matplotlib.pyplot as plt

# --- Constants (from constant/caseParameters) ---
Bo, We = 100.0, 1000.0
Clb = 0.5 * 3.141592653589793 * (Bo / We)   # pi/2 * Bo/We
print(f"Clb = pi/2 * Bo/We = {Clb:.6f}")

# --- Locate forceCoeffs.dat (any name, any restart dir) ---
def find_dat(fo):
    files = []
    for n in ("forceCoeffs.dat", "coefficient.dat"):
        files += glob.glob(f"postProcessing/{fo}/*/{n}")
    if not files:
        raise FileNotFoundError(
            f"No forceCoeffs.dat in postProcessing/{fo}/*/\n"
            f"Wait for first writeTime, or check FO in system/functions."
        )
    print(f"[{fo}] {len(files)} file(s):")
    for f in files: print(f"    {f}")
    return files

def load(files):
    df = pd.concat(
        [pd.read_csv(f, sep=r'\s+', comment='#', header=None) for f in files],
        ignore_index=True,
    )
    return df.drop_duplicates(subset=0).sort_values(0).reset_index(drop=True)

df = load(find_dat("cylinderCoeffsP_rgh"))

t        = df.iloc[:, 0].to_numpy()
Cd       = df.iloc[:, 1].to_numpy()
Cl_p_rgh = df.iloc[:, 2].to_numpy()

Cl_p = Cl_p_rgh + Clb                  # full-pressure lift (analytic)
Rl   = Cl_p - Cl_p_rgh - Clb           # ≡ 0 by construction

print(f"\nSamples: {len(t)},  t = [{t.min():.4g}, {t.max():.4g}]")
print(f"Cl_p_rgh : mean={Cl_p_rgh.mean():+.4f}  std={Cl_p_rgh.std():.4f}")
print(f"Cl_p     : mean={Cl_p.mean():+.4f}  std={Cl_p.std():.4f}")
print(f"Rl       : mean={Rl.mean():+.2e}  std={Rl.std():.2e}")

# --- Plot ---
fig, ax = plt.subplots(3, 1, figsize=(11, 9), sharex=True)

ax[0].plot(t, Cl_p_rgh, label=r'$C_L^{p\_rgh}$ (dynamic)', lw=1.2)
ax[0].plot(t, Cl_p,     label=r'$C_L^{p}=C_L^{p\_rgh}+C_{L,b}$', lw=1.2, ls='--')
ax[0].set_ylabel('Cl'); ax[0].legend(); ax[0].grid(alpha=0.3)
ax[0].set_title(r'Lift decomposition (fully-wetted cylinder)')

ax[1].plot(t, Cd, color='tab:green', lw=1.2)
ax[1].set_ylabel('Cd'); ax[1].grid(alpha=0.3)

ax[2].plot(t, Rl, color='crimson', lw=1.2)
ax[2].axhline(0, color='k', lw=0.8, ls=':')
ax[2].set_xlabel('Time (s)')
ax[2].set_ylabel(r'$R_l=C_L^p-C_L^{p\_rgh}-C_{L,b}$')
ax[2].grid(alpha=0.3)

plt.tight_layout()
plt.savefig("lift_decomposition.png", dpi=150)
print("\nSaved: lift_decomposition.png")
plt.show()