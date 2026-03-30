"""Compile all Campaign 5 metrics into a single all_metrics.csv.

Adapted from Campaign4_Cyclic/scripts/compile_metrics.py.
Merges confidence metrics with MPNN scores and computes sequence properties.

Usage:
    python compile_metrics.py --length-dir Length_50
"""

import argparse
from collections import Counter
from pathlib import Path

import pandas as pd

CAMPAIGN_DIR = Path(__file__).resolve().parent.parent

AA_3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
AA_1TO3 = {v: k for k, v in AA_3TO1.items()}
AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"


def compute_aa_fractions(sequence: str) -> dict:
    """Compute amino acid fractions for a protein sequence."""
    counts = Counter(sequence)
    total = len(sequence)
    if total == 0:
        return {}
    return {
        f"{AA_1TO3.get(aa, aa)}_fraction": counts.get(aa, 0) / total
        for aa in AA_ORDER
    }


def main():
    parser = argparse.ArgumentParser(description="Compile all metrics into all_metrics.csv")
    parser.add_argument("--length-dir", type=Path, required=True,
                        help="Length directory (e.g. Length_50, Length_55)")
    args = parser.parse_args()
    length_dir = args.length_dir.resolve()

    # Load confidence metrics
    conf_path = length_dir / "all_confidence_metrics.csv"
    if not conf_path.exists():
        print(f"ERROR: {conf_path} not found. Run extract_all_metrics.py first.")
        return
    conf_df = pd.read_csv(conf_path)
    print(f"Loaded {len(conf_df)} confidence metric rows")

    # Load MPNN scores
    mpnn_path = length_dir / "mpnn_scores.csv"
    if not mpnn_path.exists():
        print(f"ERROR: {mpnn_path} not found.")
        return
    mpnn_df = pd.read_csv(mpnn_path)
    print(f"Loaded {len(mpnn_df)} MPNN scores")

    # C5 mpnn_scores uses batch_num; confidence uses seq_idx — both map to the same value
    if "batch_num" in mpnn_df.columns and "seq_idx" not in mpnn_df.columns:
        mpnn_df = mpnn_df.rename(columns={"batch_num": "seq_idx"})

    # Merge on design_id
    df = conf_df.merge(mpnn_df, on="design_id", how="left", suffixes=("", "_mpnn"))

    # Resolve duplicate columns from merge
    for col in ["backbone_id", "mpnn_method", "seq_idx"]:
        mpnn_col = f"{col}_mpnn"
        if mpnn_col in df.columns:
            df[col] = df[col].fillna(df[mpnn_col])
            df.drop(columns=[mpnn_col], inplace=True)

    # Compute AA fractions from sequences
    if "sequence" in df.columns:
        aa_fracs = df["sequence"].dropna().apply(compute_aa_fractions).apply(pd.Series)
        df = pd.concat([df, aa_fracs], axis=1)
        if "seq_length" not in df.columns:
            df["seq_length"] = df["sequence"].str.len()

    # Convert numeric columns
    numeric_cols = [
        "iptm", "ptm", "confidence_score", "complex_plddt", "complex_iplddt",
        "complex_pde", "complex_ipde", "protein_iptm", "nc_distance",
        "target_ptm", "binder_ptm", "binder_to_target_iptm", "mpnn_score",
        "complex_rmsd", "internal_rmsd",
    ]
    for col in numeric_cols:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    # Check for cysteines
    if "sequence" in df.columns:
        df["has_cysteine"] = df["sequence"].str.contains("C", na=False)
        df["glu_fraction"] = df.get("GLU_fraction", 0)

    # N-C distance bins
    if "nc_distance" in df.columns:
        df["nc_closure_good"] = df["nc_distance"] < 5.0
        df["nc_closure_moderate"] = df["nc_distance"] < 10.0

    # Merge ipSAE results (if available)
    ipsae_path = length_dir / "ipsae_results.csv"
    if ipsae_path.exists():
        ipsae_df = pd.read_csv(ipsae_path)
        ipsae_cols = ["design_id", "ipSAE", "ipSAE_d0chn", "ipSAE_d0dom",
                      "ipTM_af", "ipTM_d0chn", "pDockQ", "pDockQ2", "LIS"]
        ipsae_cols = [c for c in ipsae_cols if c in ipsae_df.columns]
        ipsae_df = ipsae_df[ipsae_cols]
        for col in ipsae_cols:
            if col != "design_id":
                ipsae_df[col] = pd.to_numeric(ipsae_df[col], errors="coerce")
        df = df.merge(ipsae_df, on="design_id", how="left")
        n_with_ipsae = df["ipSAE"].notna().sum()
        print(f"Merged {n_with_ipsae} ipSAE results from {ipsae_path.name}")
    else:
        print(f"No ipSAE results found at {ipsae_path} (skipping)")

    # Save
    out_path = length_dir / "all_metrics.csv"
    df.to_csv(out_path, index=False)
    print(f"\nSaved {len(df)} rows x {len(df.columns)} columns to {out_path}")

    # Summary
    print(f"\nipTM summary:")
    print(f"  Mean: {df['iptm'].mean():.3f}")
    print(f"  Median: {df['iptm'].median():.3f}")
    print(f"  >= 0.6 (tier 1): {(df['iptm'] >= 0.6).sum()}")
    print(f"  >= 0.4 (tier 1+2): {(df['iptm'] >= 0.4).sum()}")

    if "nc_distance" in df.columns:
        print(f"\nN-C distance summary:")
        print(f"  Mean: {df['nc_distance'].mean():.2f} A")
        print(f"  Median: {df['nc_distance'].median():.2f} A")
        print(f"  < 5 A (good closure): {(df['nc_distance'] < 5).sum()}")
        print(f"  < 10 A (moderate): {(df['nc_distance'] < 10).sum()}")

    if "ipSAE" in df.columns and df["ipSAE"].notna().any():
        scored = df["ipSAE"].dropna()
        print(f"\nipSAE summary ({len(scored)} scored designs):")
        print(f"  Mean: {scored.mean():.3f}")
        print(f"  Median: {scored.median():.3f}")
        print(f"  >= 0.7 (high): {(scored >= 0.7).sum()}")
        print(f"  < 0.1 (fail): {(scored < 0.1).sum()}")

    print(f"\nBy method:")
    for method, group in df.groupby("mpnn_method"):
        iptm_str = f"mean ipTM={group['iptm'].mean():.3f}"
        nc_str = f"mean NC dist={group['nc_distance'].mean():.2f} A" if "nc_distance" in group.columns else ""
        ipsae_str = ""
        if "ipSAE" in group.columns:
            scored = group["ipSAE"].dropna()
            if len(scored) > 0:
                n_high = (scored >= 0.7).sum()
                ipsae_str = f", ipSAE hits={n_high}/{len(scored)}"
        print(f"  {method}: {iptm_str}, {nc_str}{ipsae_str}, n={len(group)}")


if __name__ == "__main__":
    main()
