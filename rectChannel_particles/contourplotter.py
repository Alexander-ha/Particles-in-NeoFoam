#!/usr/bin/env python3
"""
particle_density_contour.py — contour plot of particle number density (analog of Fig.3 in Fessler & Eaton 1999).
Usage: python3 particle_density_contour.py [--file particles_0.2.vtu] [--bins 80]
"""
import argparse
import numpy as np
import matplotlib.pyplot as plt
from xml.etree import ElementTree as ET
from pathlib import Path


def parse_vtu(path):
    root = ET.parse(path).getroot()
    piece = root.find(".//Piece")
    pts = np.fromstring(piece.find(".//Points/DataArray").text, sep=" ").reshape(-1, 3)
    hits = np.fromstring(
        piece.find(".//PointData/DataArray[@Name='hitCount']").text, sep=" ", dtype=int
    )
    return pts, hits


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--file", type=str, default=None,
                        help="VTU file (default: last particles_*.vtu)")
    parser.add_argument("--bins", type=int, default=80, help="Grid resolution")
    parser.add_argument("--out", type=str, default="particle_density.png")
    args = parser.parse_args()

    # Find file
    if args.file:
        vtu_path = args.file
    else:
        import glob, re
        files = sorted(glob.glob("particles_*.vtu"),
                       key=lambda f: float(re.search(r"particles_([\d.eE+\-]+)\.vtu", f).group(1)))
        if not files:
            raise FileNotFoundError("No particles_*.vtu found")
        vtu_path = files[-1]

    print(f"Reading: {vtu_path}")
    pts, hits = parse_vtu(vtu_path)

    # Filter alive particles
    alive = (pts[:, 0] < 1e5) & (pts[:, 1] < 1e5)
    x, y = pts[alive, 0], pts[alive, 1]
    print(f"Alive particles: {len(x)}")

    # Geometry parameters (Fessler & Eaton)
    H = 0.0267       # step height [m]
    h_up = 0.04      # upstream channel height [m]
    y_step = H       # step top y-coordinate
    y_top = H + h_up # top wall
    x_step = 0.1     # step location
    x_end = 0.5      # domain end

    # Normalize by H (as in paper)
    x_norm = x / H
    y_norm = y / H

    # 2D histogram
    x_bins = np.linspace(0, x_end / H, args.bins)
    y_bins = np.linspace(0, y_top / H, args.bins)
    counts, xe, ye = np.histogram2d(x_norm, y_norm, bins=[x_bins, y_bins])

    # Smooth slightly for visualization
    from scipy.ndimage import gaussian_filter
    counts_smooth = gaussian_filter(counts, sigma=2.0) 

    # Plot
    fig, ax = plt.subplots(figsize=(12, 5))
    X, Y = np.meshgrid(0.5 * (xe[:-1] + xe[1:]), 0.5 * (ye[:-1] + ye[1:]))
    cf = ax.contourf(X, Y, counts_smooth.T, levels=30, cmap="hot_r")
    cbar = plt.colorbar(cf, ax=ax, fraction=0.03, pad=0.02)
    cbar.set_label("Particle count per bin")

    # Geometry overlay
    # Upstream channel walls
    ax.plot([0, x_step/H], [y_step/H, y_step/H], 'k-', lw=2)  # step top (upstream bottom)
    ax.plot([0, x_end/H], [y_top/H, y_top/H], 'k-', lw=2)     # top wall
    # Step face
    ax.plot([x_step/H, x_step/H], [0, y_step/H], 'k-', lw=2)
    # Bottom wall downstream
    ax.plot([x_step/H, x_end/H], [0, 0], 'k-', lw=2)
    # Inlet
    ax.plot([0, 0], [y_step/H, y_top/H], 'k-', lw=2)

    # Reattachment reference (x/H ≈ 7.4 from paper)
    ax.axvline(7.4, color='cyan', ls='--', lw=1.5, alpha=0.7, label=r"$x/H \approx 7.4$ (reattachment)")

    ax.set_xlabel(r"$x/H$")
    ax.set_ylabel(r"$y/H$")
    ax.set_title(f"Particle Number Density (analog of Fig.3, Fessler & Eaton 1999)\n{vtu_path}")
    ax.set_xlim(0, x_end / H)
    ax.set_ylim(0, y_top / H)
    ax.set_aspect('equal')
    ax.legend(loc='upper right', fontsize=9)

    plt.tight_layout()
    plt.savefig(args.out.replace(".png", ".svg"), bbox_inches='tight')
    plt.savefig(args.out.replace(".png", ".pdf"), bbox_inches='tight')
    print(f"Saved: {args.out.replace('.png','.svg')} and .pdf")
    plt.show()


if __name__ == "__main__":
    main()