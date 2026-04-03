"""Select top 1000 sequences per backbone by NLL and generate Boltz-2 YAMLs.

Usage:
    python scripts/select_and_generate_yamls.py \
        --scores-dir Length_55/refinement_scores/scores \
        --output-dir Length_55/refinement_refolding \
        --top-k 1000 \
        --loop-prefix loop55
"""

import argparse
import csv
import os
from pathlib import Path

IL13_SEQUENCE = (
    "TALRELIEELVNITQPLCNGSMVWSINLTAGMYCAALESLINVSGCSAIEKTQRMLSGFCPHK"
    "VSAGQFSSLHVRDTKIEVAQFVKDLLLHLKKLFR"
)

YAML_TEMPLATE = """\
sequences:
- protein:
    id: A
    sequence: {target_seq}
    msa: empty
- protein:
    id: B
    sequence: {binder_seq}
    msa: empty
templates:
- cif: /root/4i77.cif
  chain_id: A
  template_id: C
"""

BACKBONES = [
    "design_00812", "design_22226", "design_24046", "design_28175",
    "design_29144", "design_41036", "design_42959", "design_46335",
    "design_69598", "design_99927",
]

METHODS = ["proteinmpnn", "solublempnn", "enhanced"]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--scores-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--top-k", type=int, default=1000)
    parser.add_argument("--loop-prefix", default="loop55")
    args = parser.parse_args()

    scores_dir = Path(args.scores_dir)
    output_dir = Path(args.output_dir)
    yamls_dir = output_dir / "boltz_inputs"
    yamls_dir.mkdir(parents=True, exist_ok=True)

    all_selected = []
    total_yamls = 0

    for backbone in BACKBONES:
        backbone_num = backbone.replace("design_", "")
        rows = []

        for method in METHODS:
            score_file = scores_dir / method / f"{backbone}_scores.csv"
            if not score_file.exists():
                print(f"  WARNING: missing {score_file}")
                continue

            with open(score_file) as f:
                reader = csv.DictReader(f)
                for row in reader:
                    row["mpnn_method"] = method
                    row["backbone_id"] = f"{args.loop_prefix}_{backbone_num}"
                    row["nll_score"] = float(row["nll_score"])
                    rows.append(row)

        rows.sort(key=lambda x: x["nll_score"])
        selected = rows[:args.top_k]

        print(f"{backbone}: {len(rows)} total -> {len(selected)} selected "
              f"(NLL range: {selected[0]['nll_score']:.4f} - {selected[-1]['nll_score']:.4f})")

        # Method distribution
        method_counts = {}
        for r in selected:
            m = r["mpnn_method"]
            method_counts[m] = method_counts.get(m, 0) + 1
        print(f"  Methods: {method_counts}")

        for row in selected:
            method = row["mpnn_method"]
            design_id = row["design_id"]
            # Extract batch/design suffix from design_id (e.g., design_00812_b68_d38 -> b68_d38)
            parts = design_id.split("_")
            suffix = "_".join(parts[2:])  # b68_d38

            yaml_name = f"{args.loop_prefix}_{backbone_num}_{method}_{suffix}"
            yaml_path = yamls_dir / f"{yaml_name}.yaml"

            with open(yaml_path, "w") as yf:
                yf.write(YAML_TEMPLATE.format(
                    target_seq=IL13_SEQUENCE,
                    binder_seq=row["sequence"],
                ))

            row["yaml_name"] = yaml_name
            all_selected.append(row)
            total_yamls += 1

    # Write combined selected CSV
    mpnn_scores_path = output_dir / "mpnn_scores.csv"
    fieldnames = ["yaml_name", "backbone_id", "mpnn_method", "design_id",
                  "nll_score", "sequence_recovery", "sequence"]
    with open(mpnn_scores_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        w.writerows(all_selected)

    print(f"\nTotal: {total_yamls} YAMLs generated in {yamls_dir}")
    print(f"MPNN scores saved to {mpnn_scores_path}")


if __name__ == "__main__":
    main()
