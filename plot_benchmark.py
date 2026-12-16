import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({
    "axes.spines.top": False,
    "axes.spines.right": False,
    "font.size": 10,
})

np_vals = np.array([1_000, 10_000, 50_000, 100_000], dtype=float)
cpu_total = np.array([0.62, 1.88, 7.32, 16.33])
gpu_total = np.array([3.65, 3.78, 3.98, 4.05])

fig, ax = plt.subplots(figsize=(5.6, 3.8))

ax.loglog(np_vals, cpu_total, "o-", color="#1f77b4", lw=1.8, ms=5.5, label="OpenFOAM v2412 (CPU)")
ax.loglog(np_vals, gpu_total, "s-", color="#d62728", lw=1.8, ms=5.5, label="neoPimpleFoam_particles (GPU)")

ax.grid(True, which="major", ls="--", alpha=0.25)
ax.set_xlabel(r"$N_p$")
ax.set_ylabel("Execution time [s]")
ax.legend(frameon=False, loc="upper left")

plt.tight_layout()
plt.savefig("benchmark_loglog.png", dpi=300)
plt.savefig("benchmark_loglog.pdf")
print("Saved: benchmark_loglog.png and benchmark_loglog.pdf")
