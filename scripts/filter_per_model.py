"""Filter designs where ALL diffusion samples pass structural thresholds.

Reads raw CIF files per model (not medians) and filters on:
  - complex_rmsd < threshold (all models)
  - internal_rmsd < threshold (all models)
  - nc_distance < threshold (all models)

Usage:
    python filter_per_model.py \
        --predictions-dir <path> \
        --scaffolds-dir <path> \
        --output <output.csv> \
        [--scaffold-prefix <prefix>] \
        [--max-complex-rmsd 3] [--max-internal-rmsd 1.5] [--max-nc-distance 6] \
        [--bb-binder-chain A] [--bb-target-chain B] \
        [--ref-binder-chain B] [--ref-target-chain A] \
        [--n-models 3] [--design-id-parts 2]
"""

import argparse
import sys
from pathlib import Path

# Import functions from extract_all_metrics.py
sys.path.insert(0, str(Path(__file__).resolve().parent))
from extract_all_metrics import (
    parse_cif_atoms, parse_nc_distance,
    compute_complex_rmsd, compute_internal_rmsd,
    parse_design_id, build_scaffold_map,
)


def main():
    parser = argparse.ArgumentParser(description="Filter designs by per-model structural thresholds")
    parser.add_argument("--predictions-dir", type=Path, required=True)
    parser.add_argument("--scaffolds-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--scaffold-prefix", type=str, default="")
    parser.add_argument("--max-complex-rmsd", type=float, default=3.0)
    parser.add_argument("--max-internal-rmsd", type=float, default=1.5)
    parser.add_argument("--max-nc-distance", type=float, default=6.0)
    parser.add_argument("--bb-binder-chain", default="A")
    parser.add_argument("--bb-target-chain", default="B")
    parser.add_argument("--ref-binder-chain", default="B")
    parser.add_argument("--ref-target-chain", default="A")
    parser.add_argument("--n-models", type=int, default=3)
    parser.add_argument("--design-id-parts", type=int, default=2)
    args = parser.parse_args()

    design_dirs = sorted([d for d in args.predictions_dir.iterdir() if d.is_dir()])
    print(f"Found {len(design_dirs)} design directories")

    # Load scaffold CIFs
    scaffold_map = build_scaffold_map(
        args.scaffolds_dir, args.scaffold_prefix,
        design_dirs, args.design_id_parts)
    print(f"Loaded {len(scaffold_map)} scaffold mappings")

    backbone_cache = {}
    for bb_id, cif_path in scaffold_map.items():
        try:
            backbone_cache[bb_id] = parse_cif_atoms(str(cif_path))
        except Exception:
            backbone_cache[bb_id] = None
    print(f"Parsed {sum(1 for v in backbone_cache.values() if v is not None)} backbone CIFs")

    passing = []
    n_no_scaffold = 0
    n_missing_model = 0
    n_fail_crmsd = 0
    n_fail_irmsd = 0
    n_fail_nc = 0

    for i, ddir in enumerate(design_dirs):
        if (i + 1) % 500 == 0:
            print(f"  {i+1}/{len(design_dirs)} checked, {len(passing)} passing so far")

        design_id = ddir.name
        parsed = parse_design_id(design_id, args.design_id_parts)
        bb_atoms = backbone_cache.get(parsed["backbone_id"])

        if bb_atoms is None:
            n_no_scaffold += 1
            continue

        all_pass = True
        model_metrics = []

        for model_idx in range(args.n_models):
            cif_path = ddir / f"{design_id}_model_{model_idx}.cif"
            if not cif_path.exists():
                all_pass = False
                n_missing_model += 1
                break

            ref_atoms = parse_cif_atoms(str(cif_path))

            nc = parse_nc_distance(ref_atoms, args.ref_binder_chain)
            crmsd = compute_complex_rmsd(
                bb_atoms, ref_atoms,
                args.bb_target_chain, args.bb_binder_chain,
                args.ref_target_chain, args.ref_binder_chain)
            irmsd = compute_internal_rmsd(
                bb_atoms, ref_atoms,
                args.bb_binder_chain, args.ref_binder_chain)

            model_metrics.append({
                "complex_rmsd": crmsd, "internal_rmsd": irmsd, "nc_distance": nc
            })

            if crmsd >= args.max_complex_rmsd:
                all_pass = False
                n_fail_crmsd += 1
                break
            if irmsd >= args.max_internal_rmsd:
                all_pass = False
                n_fail_irmsd += 1
                break
            if nc >= args.max_nc_distance:
                all_pass = False
                n_fail_nc += 1
                break

        if all_pass and len(model_metrics) == args.n_models:
            row = {
                "design_id": design_id,
                "backbone_id": parsed["backbone_id"],
                "mpnn_method": parsed["mpnn_method"],
                "seq_idx": parsed["seq_idx"],
            }
            for metric in ["complex_rmsd", "internal_rmsd", "nc_distance"]:
                vals = [m[metric] for m in model_metrics]
                row[f"{metric}_max"] = max(vals)
                row[f"{metric}_min"] = min(vals)
                row[f"{metric}_mean"] = sum(vals) / len(vals)
            passing.append(row)

    print(f"\n=== Results ===")
    print(f"Total designs: {len(design_dirs)}")
    print(f"No scaffold: {n_no_scaffold}")
    print(f"Failed complex_rmsd >= {args.max_complex_rmsd}: {n_fail_crmsd}")
    print(f"Failed internal_rmsd >= {args.max_internal_rmsd}: {n_fail_irmsd}")
    print(f"Failed nc_distance >= {args.max_nc_distance}: {n_fail_nc}")
    print(f"PASSING (all models): {len(passing)}")

    if passing:
        import pandas as pd
        df = pd.DataFrame(passing)
        df.to_csv(args.output, index=False)
        print(f"\nSaved to {args.output}")
        print(f"\nBy backbone:")
        for bb, g in df.groupby("backbone_id"):
            print(f"  {bb}: {len(g)} designs")
    else:
        print("\nNo designs passed all filters.")


if __name__ == "__main__":
    main()
