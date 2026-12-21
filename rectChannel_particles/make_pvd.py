#!/usr/bin/env python3
"""
make_pvd.py - regather all particles_*.vtu files in a case directory and create a particles.pvd file.

usage:
    python3 make_pvd.py [case_dir]

no case dir -> current dir is used.
"""
import os
import re
import sys
import glob

def extract_time(filename):
    """particles_0.001.vtu -> 0.001; particles_1e-3.vtu -> 0.001"""
    base = os.path.basename(filename)
    m = re.match(
        r'particles_([-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\.vtu$',
        base
    )
    if m:
        try:
            return float(m.group(1))
        except ValueError:
            return None
    return None


def main():
    case_dir = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else ".")

    if not os.path.isdir(case_dir):
        print(f"ERROR: {case_dir} is not a directory", file=sys.stderr)
        return 1

    files = sorted(glob.glob(os.path.join(case_dir, "particles_*.vtu")))
    if not files:
        print(f"ERROR: no particles_*.vtu files in {case_dir}", file=sys.stderr)
        return 1

    entries = []
    skipped = []
    for f in files:
        t = extract_time(f)
        if t is None:
            skipped.append(f)
            continue
        entries.append((t, os.path.basename(f)))

    if not entries:
        print("ERROR: no valid particle files", file=sys.stderr)
        return 1

    entries.sort(key=lambda pair: pair[0])

    seen = {}
    for t, fname in entries:
        if t in seen:
            print(f"WARNING: duplicate time t={t}: {seen[t]} vs {fname}",
                  file=sys.stderr)
        seen[t] = fname

    pvd_path = os.path.join(case_dir, "particles.pvd")
    with open(pvd_path, "w") as out:
        out.write('<?xml version="1.0"?>\n')
        out.write('<VTKFile type="Collection" version="0.1" '
                  'byte_order="LittleEndian">\n')
        out.write('  <Collection>\n')
        for t, fname in entries:
            out.write(f'    <DataSet timestep="{t}" group="" part="0" '
                      f'file="{fname}"/>\n')
        out.write('  </Collection>\n')
        out.write('</VTKFile>\n')

    print(f"Wrote: {pvd_path}")
    print(f"  entries: {len(entries)}")
    print(f"  first:   t={entries[0][0]}  ({entries[0][1]})")
    print(f"  last:    t={entries[-1][0]}  ({entries[-1][1]})")
    if skipped:
        print(f"  skipped: {len(skipped)}")
        for f in skipped[:5]:
            print(f"    {f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())