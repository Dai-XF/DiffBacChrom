#!/usr/bin/env python3
import sys
import numpy as np

usage = (
    "Usage:\n"
    "  python wrap_to_box.py input.gro output.gro\n"
    "  python wrap_to_box.py input.gro output.gro Lx Ly Lz\n"
    "    (Lx, Ly, Lz in the same units as the .gro file)\n"
)

# --- parse arguments ---
if len(sys.argv) not in (3, 6):
    print(usage)
    sys.exit(1)

in_gro = sys.argv[1]
out_gro = sys.argv[2]

with open(in_gro, "r") as f:
    lines = f.readlines()

if len(lines) < 3:
    raise ValueError("Input .gro file is too short to be valid.")

title = lines[0].rstrip("\n")
natoms = int(lines[1].strip())
orig_box_line = lines[-1]

# box lengths: either from CLI or from .gro
if len(sys.argv) == 6:
    Lx, Ly, Lz = map(float, sys.argv[3:6])
else:
    Lx, Ly, Lz = map(float, orig_box_line.split())

def wrap(coord, L):
    # map to [-L/2, L/2)
    return coord - L * np.round(coord / L)

out_lines = []
out_lines.append(title + "\n")
out_lines.append(f"{natoms:5d}\n")

for line in lines[2:-1]:
    if not line.strip():
        continue

    resid   = int(line[0:5])
    resname = line[5:10]
    atname  = line[10:15]
    atnr    = int(line[15:20])
    x       = float(line[20:28])
    y       = float(line[28:36])
    z       = float(line[36:44])

    vx = vy = vz = None
    if len(line) >= 68 and line[44:68].strip():
        try:
            vx = float(line[44:52])
            vy = float(line[52:60])
            vz = float(line[60:68])
        except ValueError:
            vx = vy = vz = None

    xw = wrap(x, Lx)
    yw = wrap(y, Ly)
    zw = wrap(z, Lz)

    if vx is not None:
        out_lines.append(
            f"{resid:5d}{resname:5s}{atname:5s}{atnr:5d}"
            f"{xw:8.3f}{yw:8.3f}{zw:8.3f}"
            f"{vx:8.4f}{vy:8.4f}{vz:8.4f}\n"
        )
    else:
        out_lines.append(
            f"{resid:5d}{resname:5s}{atname:5s}{atnr:5d}"
            f"{xw:8.3f}{yw:8.3f}{zw:8.3f}\n"
        )

# write box from the values we actually used
box_line = f"{Lx:10.5f}{Ly:10.5f}{Lz:10.5f}\n"
out_lines.append(box_line)

with open(out_gro, "w") as f:
    f.writelines(out_lines)

print(f"Wrote wrapped structure to {out_gro}")
print(f"Box used: Lx={Lx}, Ly={Ly}, Lz={Lz}")
