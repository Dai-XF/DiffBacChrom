#!/usr/bin/env python3
"""
filter_hic.py
-----------------------
Bootstrap Hi-C for stock GROMACS + PBC by keeping only those Hi-C "bonds"
whose current minimum-image distance is safely below half the smallest box edge.

This avoids "inconsistent shifts over periodic boundaries" at startup,
so you can run EM/MD with PBC+Verlet on standard GROMACS.

Usage:
  python filter_hic.py --gro start_whole.gro \
      --hic-in hic.itp --hic-out hic_bootstrap.itp \
      --margin 0.45

Arguments:
  --gro       Path to the GRO structure used for PBC (coords + box).
  --hic-in    Original Hi-C bonds file (itp-like: i j funct r0 k), comments allowed with ';'.
  --hic-out   Output filtered Hi-C bonds file.
  --margin    Keep pairs with d <= margin * min(box). Default: 0.45
              (You can increase margin later, e.g., 0.48–0.49, as the system relaxes.)

Notes:
  * Assumes an orthorhombic box (standard for this pipeline).
  * Indices in hic.itp are 1-based (GROMACS style); preserved in output.
  * The output format mirrors the input (funct=1 harmonic bonds retained as-is).
"""

from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np

def read_gro_coords_and_box(gro_path: Path):
    with gro_path.open('r') as f:
        header = f.readline().rstrip("\n")
        try:
            n = int(f.readline().strip())
        except ValueError as e:
            raise RuntimeError(f"Failed parsing atom count on 2nd line of {gro_path}") from e

        xyz = []
        for _ in range(n):
            line = f.readline()
            if not line:
                raise RuntimeError(f"Unexpected EOF reading atom lines in {gro_path}")
            # Robust parsing: try fixed-width slices first, fall back to split
            try:
                x = float(line[20:28]); y = float(line[28:36]); z = float(line[36:44])
            except Exception:
                parts = line.split()
                # positions are usually last three numeric fields
                x, y, z = map(float, parts[-3:])
            xyz.append((x, y, z))

        # box line: 3 or 9 numbers; we take first 3 as lengths (nm)
        last = f.readline()
        if not last:
            raise RuntimeError(f"Missing box line in {gro_path}")
        box_vals = list(map(float, last.split()))
        if len(box_vals) < 3:
            raise RuntimeError(f"Bad box line in {gro_path}: {last!r}")
        Lx, Ly, Lz = box_vals[0], box_vals[1], box_vals[2]
    return np.asarray(xyz, dtype=float), np.array([Lx, Ly, Lz], dtype=float), header

def minimum_image(dr: np.ndarray, box: np.ndarray) -> np.ndarray:
    """Return minimum-image displacement for orthorhombic boxes."""
    return dr - box * np.round(dr / box)

def parse_hic_itp_lines(hic_path: Path):
    """
    Read an itp-like file with lines: i j funct r0 k
    Returns a list of tuples (i, j, funct, r0, k, raw_line) for robustness.
    Skips empty/comment lines (starting with ';').
    """
    entries = []
    with hic_path.open('r') as f:
        for ln in f:
            s = ln.strip()
            if not s or s.startswith(';') or s.startswith('['):
                continue
            parts = s.split()
            if len(parts) < 5:
                # ignore short/unknown lines
                continue
            try:
                i = int(parts[0]); j = int(parts[1])
                funct = int(parts[2])
                r0 = float(parts[3]); k = float(parts[4])
            except Exception:
                # skip unparsable lines
                continue
            entries.append((i, j, funct, r0, k, ln))
    return entries

def write_hic_itp(entries, out_path: Path):
    with out_path.open('w') as g:
        g.write("; filtered Hi-C pairs for bootstrapping under PBC\n")
        for i, j, funct, r0, k, _ in entries:
            g.write(f"{i:6d} {j:6d} {funct:d} {r0:.6f} {k:.6f}\n")

def main():
    ap = argparse.ArgumentParser(description="Filter Hi-C bonds to avoid PBC inconsistent shifts.")
    ap.add_argument("--gro", required=True, type=Path, help="GRO file with coordinates and box")
    ap.add_argument("--hic-in", required=True, type=Path, help="Input Hi-C itp file")
    ap.add_argument("--hic-out", required=True, type=Path, help="Output filtered Hi-C itp file")
    ap.add_argument("--margin", type=float, default=0.45, help="Keep pairs with d <= margin * min(box) (default: 0.45)")
    ap.add_argument("--abs-cut", type=float, default=None, help="Optional absolute cutoff in nm (overrides margin if given)")
    args = ap.parse_args()

    xyz, box, header = read_gro_coords_and_box(args.gro)
    Lmin = float(np.min(box))
    if args.abs_cut is not None:
        cutoff = float(args.abs_cut)
        mode = f"abs-cut={cutoff:.3f} nm"
    else:
        cutoff = args.margin * Lmin
        mode = f"margin={args.margin:.3f} * Lmin={Lmin:.3f} -> cutoff={cutoff:.3f} nm"

    entries = parse_hic_itp_lines(args.hic_in)

    kept = []
    total = 0
    dmax = 0.0
    for i, j, funct, r0, k, raw in entries:
        total += 1
        # 1-based indexing in itp; xyz is 0-based
        dr = xyz[i-1] - xyz[j-1]
        dr = minimum_image(dr, box)
        d = float(np.linalg.norm(dr))
        if d <= cutoff:
            kept.append((i, j, funct, r0, k, raw))
        if d > dmax:
            dmax = d

    write_hic_itp(kept, args.hic_out)

    print(f"[OK] GRO: {args.gro}  box = ({box[0]:.3f}, {box[1]:.3f}, {box[2]:.3f}) nm")
    print(f"[OK] HIC in:  {args.hic_in}")
    print(f"[OK] HIC out: {args.hic_out}")
    print(f"[INFO] Mode: {mode}")
    print(f"[INFO] Kept {len(kept)} / {total} pairs  ({(len(kept)/total*100.0 if total else 0):.1f}%)")
    print(f"[INFO] Max current Hi-C distance: {dmax:.3f} nm; half-box min: {Lmin/2:.3f} nm")

if __name__ == "__main__":
    main()
