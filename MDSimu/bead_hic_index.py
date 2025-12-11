#!/usr/bin/env python3
"""
bead_hic_index.py

Build a mapping from bead index in chrom_in_box.gro to Hi-C matrix index.

Assumptions (matching build.py / genRepFork.py):
- Genome size: 4.64 Mb
- Bead resolution: 500 bp
- Hi-C resolution: 5 kb (10 beads per Hi-C bin)
- Chromosome is circular, replication fork symmetric around oriC.

For a given chrom_in_box.gro:
    bead_index (1-based atom index in .gro)
        -> hic_index (0-based bin index in Hi-C matrix)
"""

import argparse
import json
from typing import Dict, List


GENOME_BP = 4.64e6       # bp
RES_BP = 500.0           # bp per bead
# Same oriC definition as in build.py / genRepFork.py
ORIC_BP_START = 3925744
ORIC_BP_END = 3925975


def read_natoms_from_gro(path: str) -> int:
    """Read the number of atoms (beads) from a GROMACS .gro file."""
    with open(path, "r") as f:
        lines = f.readlines()
    if len(lines) < 2:
        raise ValueError(f"{path} does not look like a valid .gro file.")
    try:
        natoms = int(lines[1].strip().split()[0])
    except Exception as e:
        raise ValueError(f"Could not parse atom count from {path}: {e}")
    return natoms


def build_indices_from_natoms(n_atoms: int,
                              genome_bp: float = GENOME_BP,
                              res_bp: float = RES_BP) -> List[int]:
    """
    Reconstruct 'indices' array used in genRepFork.py Hi-C code, based only
    on the total number of beads.

    Returns:
        indices_final: list of length n_atoms
            indices_final[serial] = original (unreplicated) bead index (1-based)
    """
    N0 = int(genome_bp / res_bp)  # unreplicated chromosome bead count (9280)
    if n_atoms < N0:
        raise ValueError(
            f"n_atoms={n_atoms} is less than base chromosome bead count N0={N0}."
        )

    indices0 = list(range(1, N0 + 1))  # 1..N0

    # No replication: G = 1
    if n_atoms == N0:
        return indices0

    # Replicated beads:
    rep_len = n_atoms - N0
    # In the original code: rep_len = 2*M + 1 with M = int(0.5*genome*(G-1)/res)
    if (rep_len - 1) % 2 != 0:
        raise ValueError(
            f"Replica length {rep_len} is inconsistent with model (rep_len-1 must be even)."
        )
    M = (rep_len - 1) // 2

    # Same oriC definition as in build.py/genRepFork.py
    oriC = int(0.5 * (ORIC_BP_START + ORIC_BP_END) / res_bp)

    # Unwrapped replication region in bead indices (1-based)
    rep_start = oriC - M
    rep_end = oriC + M
    ori_plus_M = rep_end

    # For all G in [1, 2] used in this pipeline, rep_start >= 1.
    # Only upper boundary (rep_end > N0) needs wrapping.
    if ori_plus_M > N0:
        # Wrap-around case: region crosses the end of the chromosome.
        rep_end_wrapped = rep_end - N0  # now in [1, N0]
        indices_final = (
            indices0[:] +
            indices0[rep_start - 1:] +   # from rep_start..N0
            indices0[:rep_end_wrapped]   # from 1..rep_end_wrapped
        )
    else:
        # No wrap-around: contiguous region
        indices_final = (
            indices0[:] +
            indices0[rep_start - 1:rep_end]  # inclusive rep_end
        )

    if len(indices_final) != n_atoms:
        raise RuntimeError(
            f"Constructed indices length {len(indices_final)} != n_atoms {n_atoms}."
        )

    return indices_final


def bead_to_hic_dict(n_atoms: int,
                     genome_bp: float = GENOME_BP,
                     res_bp: float = RES_BP) -> Dict[int, int]:
    """
    Build mapping:
        bead_index (1-based atom index in chrom_in_box.gro)
            -> hic_index (0-based Hi-C bin index)

    Hi-C binning is 10 beads per bin: hic_index = floor((orig_idx - 1) / 10),
    where orig_idx is the 1-based index on the unreplicated chromosome.
    """
    indices_final = build_indices_from_natoms(n_atoms, genome_bp, res_bp)

    mapping: Dict[int, int] = {}
    for bead_idx in range(1, n_atoms + 1):
        orig_idx = indices_final[bead_idx - 1]       # 1-based
        hic_idx = (orig_idx - 1) // 10              # 0-based bin index
        mapping[bead_idx] = int(hic_idx)

    return mapping


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Build bead_index -> Hi-C_index mapping for chrom_in_box.gro "
            "from the BacChrom pipeline."
        )
    )
    parser.add_argument(
        "gro",
        help="Path to chrom_in_box.gro (chromosome only)."
    )
    parser.add_argument(
        "-o", "--out",
        default="bead_to_hic_map.json",
        help="Output JSON file (default: bead_to_hic_map.json)."
    )
    args = parser.parse_args()

    natoms = read_natoms_from_gro(args.gro)
    mapping = bead_to_hic_dict(natoms)

    with open(args.out, "w") as f:
        json.dump(mapping, f, indent=2)
    print(f"Wrote mapping for {natoms} beads to {args.out}")
    print("Example entries:")
    for k in list(mapping.keys())[:10]:
        print(f"  bead {k} -> Hi-C index {mapping[k]}")


if __name__ == "__main__":
    main()
