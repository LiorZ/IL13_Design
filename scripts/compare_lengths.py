"""Cross-length comparative analysis for Campaign 5.

For each design across Length_50/55/60, computes per-model metrics and takes
the MAX across diffusion samples (worst-case). Also computes NC SASA.

Metrics:
1. complex_rmsd (max across models)
2. internal_rmsd (max across models)
3. nc_distance (max across models)
4. nc_rsa (max across models) - sum of N-term + C-term binder residue SASA
5. Per-backbone ipSAE > 0.5 breakdown by MPNN method (from existing data)
"""

import argparse
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

# Import functions from extract_all_metrics.py
sys.path.insert(0, str(Path(__file__).resolve().parent))
from extract_all_metrics import (
    parse_cif_atoms,
    parse_nc_distance,
    compute_complex_rmsd,
    compute_internal_rmsd,
    parse_design_id,
    build_scaffold_map,
)

from Bio.PDB import MMCIFParser, ShrakeRupley

BIOPDB_PARSER = MMCIFParser(QUIET=True)
SR = ShrakeRupley()

# Max SASA per residue type (Tien et al. 2013, empirical Gly-X-Gly)
MAX_SASA = {
    "ALA": 129, "ARG": 274, "ASN": 195, "ASP": 193, "CYS": 167,
    "GLN": 225, "GLU": 223, "GLY": 104, "HIS": 224, "ILE": 197,
    "LEU": 201, "LYS": 236, "MET": 224, "PHE": 240, "PRO": 159,
    "SER": 155, "THR": 172, "TRP": 285, "TYR": 263, "VAL": 174,
}


def compute_nc_rsa(cif_path, binder_chain="B"):
    """Compute NC relative SASA: mean RSA of N-terminal + C-terminal binder residues."""
    try:
        struct = BIOPDB_PARSER.get_structure("s", str(cif_path))
        SR.compute(struct, level="R")
        model = struct[0]
        chain = model[binder_chain]
        residues = [r for r in chain.get_residues() if r.id[0] == " "]
        if len(residues) < 2:
            return float("nan")
        n_res = residues[0]
        c_res = residues[-1]
        n_max = MAX_SASA.get(n_res.get_resname(), 200)
        c_max = MAX_SASA.get(c_res.get_resname(), 200)
        n_rsa = n_res.sasa / n_max
        c_rsa = c_res.sasa / c_max
        return (n_rsa + c_rsa) / 2.0
    except Exception:
        return float("nan")


def process_design(
    design_id,
    pred_dir,
    backbone_atoms,
    n_models,
    bb_binder_chain,
    bb_target_chain,
    ref_binder_chain,
    ref_target_chain,
):
    """Process one design: compute per-model metrics, return max values."""
    complex_rmsds = []
    internal_rmsds = []
    nc_distances = []
    nc_rsas = []

    for model_idx in range(n_models):
        cif_path = pred_dir / f"{design_id}_model_{model_idx}.cif"
        if not cif_path.exists():
            continue

        try:
            refolded_atoms = parse_cif_atoms(cif_path)
        except Exception:
            continue

        # NC distance
        nc = parse_nc_distance(refolded_atoms, ref_binder_chain)
        if nc is not None:
            nc_distances.append(nc)

        # NC SASA
        sasa = compute_nc_rsa(cif_path, ref_binder_chain)
        if not np.isnan(sasa):
            nc_rsas.append(sasa)

        # RMSD (need backbone)
        if backbone_atoms is not None:
            cr = compute_complex_rmsd(
                backbone_atoms, refolded_atoms,
                bb_target_chain, bb_binder_chain,
                ref_target_chain, ref_binder_chain,
            )
            if cr is not None:
                complex_rmsds.append(cr)

            ir = compute_internal_rmsd(
                backbone_atoms, refolded_atoms,
                bb_binder_chain, ref_binder_chain,
            )
            if ir is not None:
                internal_rmsds.append(ir)

    return {
        "complex_rmsd_max": max(complex_rmsds) if complex_rmsds else float("nan"),
        "internal_rmsd_max": max(internal_rmsds) if internal_rmsds else float("nan"),
        "nc_distance_max": max(nc_distances) if nc_distances else float("nan"),
        "nc_rsa_max": max(nc_rsas) if nc_rsas else float("nan"),
    }


def process_length(
    length_dir,
    loop_prefix,
    scaffolds_dir,
    scaffold_prefix,
    predictions_subdir,
    design_id_parts,
    n_models=3,
    bb_binder="A",
    bb_target="B",
    ref_binder="B",
    ref_target="A",
):
    """Process all designs for one length directory."""
    length_dir = Path(length_dir)
    pred_base = length_dir / predictions_subdir

    if not pred_base.exists():
        print(f"  Predictions not found at {pred_base}")
        return pd.DataFrame()

    design_dirs = sorted([d for d in pred_base.iterdir() if d.is_dir()])
    print(f"  Found {len(design_dirs)} designs")

    # Load scaffolds
    scaffold_map = {}
    scaf_dir = length_dir / scaffolds_dir
    if scaf_dir.exists():
        scaffold_map = build_scaffold_map(scaf_dir, scaffold_prefix, design_dirs, design_id_parts)
        print(f"  Loaded {len(scaffold_map)} backbone scaffolds")

    # Pre-parse backbone CIFs
    backbone_cache = {}
    for bb_id, scaf_path in scaffold_map.items():
        try:
            backbone_cache[bb_id] = parse_cif_atoms(scaf_path)
        except Exception:
            pass
    print(f"  Parsed {len(backbone_cache)} backbone CIFs")

    rows = []
    t0 = time.time()
    for i, ddir in enumerate(design_dirs):
        design_id = ddir.name
        parts = parse_design_id(design_id, design_id_parts)
        backbone_id = parts["backbone_id"]
        mpnn_method = parts["mpnn_method"]
        seq_idx = parts["seq_idx"]

        # Get backbone atoms for RMSD
        backbone_atoms = backbone_cache.get(backbone_id)

        metrics = process_design(
            design_id,
            ddir,
            backbone_atoms,
            n_models,
            bb_binder,
            bb_target,
            ref_binder,
            ref_target,
        )

        row = {
            "design_id": design_id,
            "backbone_id": backbone_id,
            "mpnn_method": mpnn_method,
            "seq_idx": seq_idx,
            **metrics,
        }
        rows.append(row)

        if (i + 1) % 500 == 0:
            elapsed = time.time() - t0
            rate = (i + 1) / elapsed
            eta = (len(design_dirs) - i - 1) / rate
            print(f"  {i+1}/{len(design_dirs)} ({rate:.1f}/s, ETA {eta:.0f}s)")

    elapsed = time.time() - t0
    print(f"  Done: {len(rows)} designs in {elapsed:.0f}s ({len(rows)/elapsed:.1f}/s)")
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description="Cross-length comparative analysis")
    parser.add_argument("--base-dir", type=str, required=True, help="Campaign5 base directory")
    parser.add_argument("--output", type=str, default="length_comparison.csv")
    args = parser.parse_args()

    base = Path(args.base_dir)

    # Configuration for each length
    lengths_config = [
        {
            "name": "Length_50",
            "dir": base / "Length_50",
            "prefix": "loop50",
            "scaffolds_dir": "passing_scaffolds",
            "scaffold_prefix": "design_def_loop_defined_",
            "predictions": "boltz_outputs/boltz_results_boltz_inputs/predictions",
            "id_parts": 2,
        },
        {
            "name": "Length_55",
            "dir": base / "Length_55",
            "scaffolds_dir": "passing_scaffolds",
            "prefix": "loop55",
            "scaffold_prefix": "design_def_loop_defined_55aa_",
            "predictions": "boltz_outputs/boltz_results_boltz_inputs/predictions",
            "id_parts": 2,
        },
        {
            "name": "Length_60",
            "dir": base / "Length_60",
            "prefix": "loop60",
            "scaffolds_dir": "passing",
            "scaffold_prefix": "design_def_loop_defined_60aa_",
            "predictions": "boltz_outputs/boltz_results_boltz_inputs/predictions",
            "id_parts": 2,
        },
    ]

    all_dfs = []
    for cfg in lengths_config:
        if not cfg["dir"].exists():
            print(f"\nSkipping {cfg['name']}: directory not found")
            continue
        print(f"\n=== Processing {cfg['name']} ===")
        df = process_length(
            length_dir=cfg["dir"],
            loop_prefix=cfg["prefix"],
            scaffolds_dir=cfg["scaffolds_dir"],
            scaffold_prefix=cfg["scaffold_prefix"],
            predictions_subdir=cfg["predictions"],
            design_id_parts=cfg["id_parts"],
        )
        if not df.empty:
            df["length"] = cfg["name"]
            all_dfs.append(df)

    if not all_dfs:
        print("No data found!")
        return

    combined = pd.concat(all_dfs, ignore_index=True)

    # Merge with ipSAE data
    for cfg in lengths_config:
        ipsae_path = cfg["dir"] / "ipsae_results.csv"
        if ipsae_path.exists():
            ipsae = pd.read_csv(ipsae_path)[["design_id", "ipSAE"]]
            combined = combined.merge(ipsae, on="design_id", how="left")
            # Deduplicate ipSAE column if merged multiple times
            if "ipSAE_y" in combined.columns:
                combined["ipSAE"] = combined["ipSAE_x"].fillna(combined["ipSAE_y"])
                combined.drop(columns=["ipSAE_x", "ipSAE_y"], inplace=True)

    outpath = base / args.output
    combined.to_csv(outpath, index=False)
    print(f"\nSaved {len(combined)} rows to {outpath}")

    # === Summary Statistics ===
    print("\n" + "=" * 70)
    print("COMPARATIVE ANALYSIS: MAX-ACROSS-MODELS METRICS")
    print("=" * 70)

    for metric in ["complex_rmsd_max", "internal_rmsd_max", "nc_distance_max", "nc_rsa_max"]:
        print(f"\n--- {metric} ---")
        for length_name in ["Length_50", "Length_55", "Length_60"]:
            sub = combined[combined["length"] == length_name][metric].dropna()
            if len(sub) == 0:
                continue
            print(
                f"  {length_name}: n={len(sub)}, "
                f"mean={sub.mean():.2f}, median={sub.median():.2f}, "
                f"p25={sub.quantile(0.25):.2f}, p75={sub.quantile(0.75):.2f}, "
                f"min={sub.min():.2f}, max={sub.max():.2f}"
            )

    # Metric 5: per-backbone ipSAE > 0.5 by MPNN method
    print(f"\n--- Per-backbone ipSAE > 0.5 by MPNN method ---")
    has_ipsae = combined.dropna(subset=["ipSAE"])
    if len(has_ipsae) > 0:
        for length_name in ["Length_50", "Length_55", "Length_60"]:
            sub = has_ipsae[has_ipsae["length"] == length_name]
            if len(sub) == 0:
                continue
            print(f"\n  {length_name} ({len(sub)} designs with ipSAE):")

            # Group by backbone_id and mpnn_method
            grouped = sub.groupby(["backbone_id", "mpnn_method"]).agg(
                total=("ipSAE", "size"),
                hits=("ipSAE", lambda x: (x > 0.5).sum()),
            ).reset_index()
            grouped["hit_rate"] = grouped["hits"] / grouped["total"]

            # Backbones with at least 1 hit
            bb_with_hits = grouped[grouped["hits"] > 0]
            n_backbones = sub["backbone_id"].nunique()
            n_bb_with_hits = bb_with_hits["backbone_id"].nunique()
            print(f"    Backbones with ipSAE>0.5 hits: {n_bb_with_hits}/{n_backbones}")

            # Method breakdown
            method_summary = grouped.groupby("mpnn_method").agg(
                n_backbones=("backbone_id", "nunique"),
                total_designs=("total", "sum"),
                total_hits=("hits", "sum"),
                bb_with_hits=("hits", lambda x: (x > 0).sum()),
            ).reset_index()
            method_summary["hit_rate"] = method_summary["total_hits"] / method_summary["total_designs"]
            for _, row in method_summary.iterrows():
                print(
                    f"    {row['mpnn_method']}: "
                    f"{int(row['total_hits'])}/{int(row['total_designs'])} designs "
                    f"({row['hit_rate']:.1%}), "
                    f"{int(row['bb_with_hits'])}/{int(row['n_backbones'])} backbones"
                )

            # Top 5 most productive backbones
            bb_totals = grouped.groupby("backbone_id").agg(
                total=("total", "sum"),
                hits=("hits", "sum"),
            ).reset_index()
            bb_totals = bb_totals[bb_totals["hits"] > 0].nlargest(5, "hits")
            if not bb_totals.empty:
                print(f"    Top backbones:")
                for _, row in bb_totals.iterrows():
                    methods = grouped[
                        (grouped["backbone_id"] == row["backbone_id"]) & (grouped["hits"] > 0)
                    ]
                    method_str = ", ".join(
                        f"{r['mpnn_method']}={int(r['hits'])}/{int(r['total'])}"
                        for _, r in methods.iterrows()
                    )
                    print(f"      {row['backbone_id']}: {int(row['hits'])}/{int(row['total'])} ({method_str})")


if __name__ == "__main__":
    main()
