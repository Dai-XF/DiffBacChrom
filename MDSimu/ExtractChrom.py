#!/usr/bin/env python3
import sys

if len(sys.argv) != 3:
    print("Usage: python extract_chromosome_from_gro.py input.gro output.gro")
    sys.exit(1)

in_gro = sys.argv[1]
out_gro = sys.argv[2]

with open(in_gro, "r") as f:
    lines = f.readlines()

if len(lines) < 3:
    raise ValueError("Input .gro file looks too short to be valid.")

title = lines[0].rstrip("\n")
box_line = lines[-1]  # last line is the box
atom_lines = lines[2:-1]  # between atom count and box

chrom_lines = []

for line in atom_lines:
    if not line.strip():
        continue
    # Atom name is in columns 11–15 (0-based 10:15)
    atom_name = line[10:15].strip()
    if atom_name in ("F", "T", "B"):
        chrom_lines.append(line)

n_chrom = len(chrom_lines)
print(f"Found {n_chrom} chromosome atoms (F/T/B).")

with open(out_gro, "w") as w:
    # New title and atom count
    w.write(f"{title} - chromosome only\n")
    w.write(f"{n_chrom:5d}\n")

    # Rewrite atom lines with new atom numbers, keep original resid/resname
    for new_idx, line in enumerate(chrom_lines, start=1):
        resid = int(line[0:5])
        resname = line[5:10].strip()
        atom_name = line[10:15].strip()

        # coordinates (nm)
        x = float(line[20:28])
        y = float(line[28:36])
        z = float(line[36:44])

        # Write .gro line without velocities (they’re not needed for visualization)
        w.write(f"{resid:5d}{resname:<5s}{atom_name:>5s}{new_idx:5d}"
                f"{x:8.3f}{y:8.3f}{z:8.3f}\n")

    # Keep original box
    w.write(box_line)

print(f"Wrote chromosome-only GRO file to: {out_gro}")
