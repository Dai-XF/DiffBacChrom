# #!/usr/bin/env python3
# """
# Usage:
#     python gro_hic_merge_npy.py input.gro bead_to_hic_map.json output.npy

# Output:
#     NumPy array of shape (N_beads, 5) with columns:
#     [bead_index, x, y, z, hic_index]
# """

# import sys
# import json
# import numpy as np


# def parse_gro(gro_path):
#     atoms = []
#     with open(gro_path, "r") as f:
#         title = f.readline()
#         natoms = int(f.readline().strip())
#         for _ in range(natoms):
#             line = f.readline()
#             bead_index = int(line[15:20])
#             x = float(line[20:28])
#             y = float(line[28:36])
#             z = float(line[36:44])
#             atoms.append((bead_index, x, y, z))
#     return atoms


# def load_hic_map(json_path):
#     with open(json_path, "r") as f:
#         mapping_raw = json.load(f)
#     return {str(k): v for k, v in mapping_raw.items()}


# def main(gro_path, json_path, out_path):
#     atoms = parse_gro(gro_path)
#     hic_map = load_hic_map(json_path)

#     data = []
#     for bead_index, x, y, z in atoms:
#         key = str(bead_index)
#         if key not in hic_map:
#             raise KeyError(f"Bead index {bead_index} not in Hi-C map JSON.")
#         hic_index = hic_map[key]
#         data.append([bead_index, x, y, z, hic_index])

#     arr = np.array(data, dtype=np.float32)
#     np.save(out_path, arr)


# if __name__ == "__main__":
#     if len(sys.argv) != 4:
#         print("Usage: python gro_hic_merge_npy.py input.gro bead_to_hic_map.json output.npy")
#         sys.exit(1)
#     main(sys.argv[1], sys.argv[2], sys.argv[3])


#!/usr/bin/env python3
"""
Usage:
    python gro_hic_merge.py input.gro bead_to_hic_map.json output.tsv

Output:
    Tab-separated file with columns:
    bead_index    x    y    z    hic_index
"""

import sys
import json
import csv


def parse_gro(gro_path):
    """
    Parse a .gro file and return a list of tuples:
    (bead_index, x, y, z)

    Uses fixed-width fields according to GROMACS .gro format:
        cols 15-20: atom index
        cols 20-28: x
        cols 28-36: y
        cols 36-44: z
    """
    atoms = []
    with open(gro_path, "r") as f:
        title = f.readline()          # title line
        natoms = int(f.readline().strip())  # number of atoms

        for _ in range(natoms):
            line = f.readline()
            # Fixed-width parsing
            bead_index = int(line[15:20])
            x = float(line[20:28])
            y = float(line[28:36])
            z = float(line[36:44])
            atoms.append((bead_index, x, y, z))

        # optional box line at the end is ignored
    return atoms


def load_hic_map(json_path):
    """
    Load bead->hic_index mapping from JSON.
    Handles both string and integer keys.
    """
    with open(json_path, "r") as f:
        mapping_raw = json.load(f)

    # Normalize keys to strings for easier lookup
    mapping = {}
    for k, v in mapping_raw.items():
        mapping[str(k)] = v
    return mapping


def main(gro_path, json_path, out_path):
    atoms = parse_gro(gro_path)
    hic_map = load_hic_map(json_path)

    with open(out_path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["bead_index", "x", "y", "z", "hic_index"])

        for bead_index, x, y, z in atoms:
            key = str(bead_index)
            if key not in hic_map:
                raise KeyError(
                    f"Bead index {bead_index} not found in Hi-C map JSON."
                )
            hic_index = hic_map[key]
            writer.writerow([bead_index, x, y, z, hic_index])


if __name__ == "__main__":
    if len(sys.argv) != 4:
        print(
            "Usage: python gro_hic_merge.py input.gro bead_to_hic_map.json output.tsv",
            file=sys.stderr,
        )
        sys.exit(1)

    gro_file = sys.argv[1]
    json_file = sys.argv[2]
    out_file = sys.argv[3]
    main(gro_file, json_file, out_file)
