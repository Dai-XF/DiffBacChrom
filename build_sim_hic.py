#!/usr/bin/env python3
import argparse
import os
from typing import List, Optional

import numpy as np
import pandas as pd


# ------------------------------------------------------------
# 1. Read one structure TSV -> mean coordinates per hic_index
# ------------------------------------------------------------
def coords_from_tsv(path: str) -> pd.DataFrame:
    """
    Load one chrom_*_dl_sub*.tsv file and return mean coordinates per hic_index.

    Expected columns (current format):
        hic_index, bead_index1, x1, y1, z1, mask1,
        bead_index2, x2, y2, z2, mask2

    Each row always has bead1 (mask1 == 1, coords x1,y1,z1).
    Some rows also have bead2 (mask2 == 1, coords x2,y2,z2).

    Returns
    -------
    coords : DataFrame
        Index: hic_index (int)
        Columns: x, y, z (mean per hic_index)
    """
    df = pd.read_csv(path, sep="\t")

    expected_cols = [
        "hic_index",
        "bead_index1", "x1", "y1", "z1", "mask1",
        "bead_index2", "x2", "y2", "z2", "mask2",
    ]
    if not set(expected_cols).issubset(df.columns):
        raise ValueError(
            f"{path}: unexpected columns.\n"
            f"  Found:   {list(df.columns)}\n"
            f"  Missing: {[c for c in expected_cols if c not in df.columns]}"
        )

    records = []

    # Bead 1: always present (mask1 == 1)
    m1 = df["mask1"] == 1
    if m1.any():
        rec1 = pd.DataFrame({
            "hic_index": df.loc[m1, "hic_index"].values,
            "x": df.loc[m1, "x1"].values,
            "y": df.loc[m1, "y1"].values,
            "z": df.loc[m1, "z1"].values,
        })
        records.append(rec1)

    # Bead 2: only where mask2 == 1
    m2 = df["mask2"] == 1
    if m2.any():
        rec2 = pd.DataFrame({
            "hic_index": df.loc[m2, "hic_index"].values,
            "x": df.loc[m2, "x2"].values,
            "y": df.loc[m2, "y2"].values,
            "z": df.loc[m2, "z2"].values,
        })
        records.append(rec2)

    if not records:
        raise ValueError(f"{path}: no beads with mask1 or mask2 == 1")

    beads = pd.concat(records, ignore_index=True)

    # Average all beads per Hi-C bin to get one coordinate per hic_index
    coords = beads.groupby("hic_index")[["x", "y", "z"]].mean().sort_index()

    return coords


# ------------------------------------------------------------
# 2. Build clean contact-frequency matrix (no noise yet)
# ------------------------------------------------------------
def hic_from_structures(
    tsv_paths: List[str],
    r_cutoff: float = 3.0,
    soft: bool = True,
    lengthscale: Optional[float] = None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Build a Hi-C-like contact frequency matrix from multiple structure TSV files.

    Parameters
    ----------
    tsv_paths : list of str
        Paths to chrom_*_dl_sub*.tsv files (each = one structure).
    r_cutoff : float
        Contact radius for hard contact definition (if soft=False).
    soft : bool
        If True, use an exponential kernel exp(-d / lengthscale).
    lengthscale : float or None
        Length scale for the exponential kernel. If None, uses r_cutoff.

    Returns
    -------
    freq : ndarray, shape (N, N)
        Clean contact frequency (before noise), averaged over structures.
    hic_index : ndarray, shape (N,)
        Sorted list of hic_index values corresponding to rows/cols.
    """
    if len(tsv_paths) == 0:
        raise ValueError("No TSV files found – check your folder path.")

    coords_list = [coords_from_tsv(p) for p in tsv_paths]

    # Ensure all structures have the same hic_index ordering
    base_index = coords_list[0].index.to_numpy()
    for p, c in zip(tsv_paths[1:], coords_list[1:], strict=False):
        if not np.array_equal(c.index.to_numpy(), base_index):
            raise ValueError(
                f"hic_index mismatch between {tsv_paths[0]} and {p}"
            )

    N = len(base_index)
    counts = np.zeros((N, N), dtype=float)
    if lengthscale is None:
        lengthscale = r_cutoff

    for coords in coords_list:
        pos = coords[["x", "y", "z"]].to_numpy()  # (N, 3)

        # Pairwise distances
        diffs = pos[:, None, :] - pos[None, :, :]  # (N, N, 3)
        dists = np.linalg.norm(diffs, axis=-1)     # (N, N)

        if soft:
            w = np.exp(-dists / lengthscale)
            np.fill_diagonal(w, 0.0)  # remove self-contacts if desired
            counts += w
        else:
            contact = (dists <= r_cutoff).astype(float)
            np.fill_diagonal(contact, 0.0)
            counts += contact

    freq = counts / len(coords_list)
    return freq, base_index


# ------------------------------------------------------------
# 3. CLI: build freq, add Poisson noise, save final noisy freq
# ------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(
        description=(
            "Build a simulated Hi-C frequency matrix from MD-generated "
            "structures in a folder, add Poisson noise, and output ONLY "
            "the noisy frequency map (no intermediate counts)."
        )
    )
    parser.add_argument(
        "folder",
        help="Folder containing structure TSVs (e.g. Dataset/Structure)"
    )
    parser.add_argument(
        "--r_cutoff", type=float, default=3.0,
        help="Contact distance cutoff for hard contacts if soft=False. "
             "Default: 3.0"
    )
    parser.add_argument(
        "--soft", action="store_true",
        help="Use soft exponential kernel exp(-d/lengthscale) instead of "
             "hard distance cutoff. (Recommended.)"
    )
    parser.add_argument(
        "--lengthscale", type=float, default=None,
        help="Length scale for soft kernel (default: r_cutoff)."
    )
    parser.add_argument(
        "--suffix", type=str, default=".tsv",
        help="Only use files in the folder that end with this suffix. "
             "Default: .tsv"
    )
    parser.add_argument(
        "--noise_depth", type=float, default=50.0,
        help=(
            "Poisson noise depth: counts_ij ~ Poisson(noise_depth * freq_ij). "
            "Final output is counts_ij / noise_depth (noisy frequency). "
            "Set to 0 to disable noise. Default: 50.0"
        )
    )
    parser.add_argument(
        "--out", type=str, default="sim_hic_freq_noisy.tsv",
        help="Output TSV (saved inside the input folder) for the final "
             "noisy frequency Hi-C map."
    )

    args = parser.parse_args()

    folder = args.folder
    if not os.path.isdir(folder):
        raise SystemExit(f"{folder!r} is not a folder.")

    # Collect structure TSVs
    tsv_paths = [
        os.path.join(folder, f)
        for f in os.listdir(folder)
        if f.endswith(args.suffix)
    ]
    tsv_paths.sort()

    print(f"Found {len(tsv_paths)} structure files in {folder}.")
    if not tsv_paths:
        raise SystemExit("No TSV files found; aborting.")

    # Build clean frequency map
    freq_clean, hic_index = hic_from_structures(
        tsv_paths,
        r_cutoff=args.r_cutoff,
        soft=args.soft,
        lengthscale=args.lengthscale,
    )

    # Add noise (if requested)
    if args.noise_depth > 0.0:
        D = args.noise_depth
        print(f"Adding Poisson noise with noise_depth = {D} ...")

        lam = D * freq_clean
        rng = np.random.default_rng()
        counts_noisy = rng.poisson(lam).astype(float)

        # Convert back to noisy frequency (same scale as freq_clean)
        freq_noisy = counts_noisy / D
    else:
        print("noise_depth = 0 -> no noise added; using clean frequency map.")
        freq_noisy = freq_clean

    # Save final noisy frequency map inside input folder
    idx = pd.Index(hic_index, name="hic_index")
    df_out = pd.DataFrame(freq_noisy, index=idx, columns=idx)
    out_path = os.path.join(folder, args.out)
    df_out.to_csv(out_path, sep="\t")

    print(f"Saved noisy frequency Hi-C map to {out_path}")


if __name__ == "__main__":
    main()
