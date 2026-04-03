"""Select top 1,000 sequences per backbone by NLL and generate Boltz-2 YAMLs.

Batch 2: 16 remaining backbones.
"""

import csv
import os
import re
from pathlib import Path

# IL-13 target sequence (97 residues, from 4I77 chain C)
TARGET_SEQ = "TALRELIEELVNITQPLCNGSMVWSINLTAGMYCAALESLINVSGCSAIEKTQRMLSGFCPHKVSAGQFSSLHVRDTKIEVAQFVKDLLLHLKKLFR"

BACKBONES = [
    "design_05223", "design_06996", "design_14673", "design_16834",
    "design_20797", "design_23687", "design_29878", "design_37316",
    "design_46387", "design_78354", "design_81555", "design_84112",
    "design_84549", "design_85156", "design_86017", "design_95711",
]

METHODS = {
    "proteinmpnn": "protmpnn",
    "solublempnn": "solmpnn",
    "enhanced": "enhmpnn",
}

BASE_DIR = Path("Length_55/refinement_batch2")
SCORES_DIR = BASE_DIR / "scores"
FASTAS_DIR = BASE_DIR / "mpnn_outputs"
YAML_DIR = BASE_DIR / "boltz_inputs"
TOP_K = 1000

YAML_TEMPLATE = """sequences:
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


def load_scores(backbone_id):
    """Load and merge scores from all 3 methods for a backbone."""
    all_rows = []
    for method_dir, method_short in METHODS.items():
        score_file = SCORES_DIR / method_dir / f"{backbone_id}_scores.csv"
        if not score_file.exists():
            print(f"  WARNING: {score_file} not found")
            continue

        fasta_file = FASTAS_DIR / method_dir / f"{backbone_id}.fa"
        # Build sequence lookup from FASTA (includes both chains separated by :)
        seq_lookup = {}
        if fasta_file.exists():
            with open(fasta_file) as f:
                name = None
                seq_parts = []
                for line in f:
                    line = line.strip()
                    if line.startswith(">"):
                        if name is not None:
                            full_seq = "".join(seq_parts)
                            # Extract binder (before :) if multi-chain
                            binder = full_seq.split(":")[0] if ":" in full_seq else full_seq
                            seq_lookup[name] = binder
                        header = line[1:]
                        name = header.split(",")[0].strip()
                        seq_parts = []
                    else:
                        seq_parts.append(line)
                if name is not None:
                    full_seq = "".join(seq_parts)
                    binder = full_seq.split(":")[0] if ":" in full_seq else full_seq
                    seq_lookup[name] = binder

        with open(score_file) as f:
            reader = csv.DictReader(f)
            for i, row in enumerate(reader):
                design_id = row["design_id"]
                nll = float(row["nll_score"])
                # Get sequence from score CSV or FASTA
                seq = row.get("sequence", "")
                if not seq and design_id in seq_lookup:
                    seq = seq_lookup[design_id]

                all_rows.append({
                    "backbone_id": backbone_id,
                    "mpnn_method": method_short,
                    "design_idx": i,
                    "nll_score": nll,
                    "sequence": seq,
                    "original_id": design_id,
                })

    return all_rows


def main():
    os.makedirs(YAML_DIR, exist_ok=True)

    all_selected = []
    total_yamls = 0

    for backbone_id in BACKBONES:
        print(f"Processing {backbone_id}...")
        rows = load_scores(backbone_id)
        print(f"  Total sequences: {len(rows)}")

        # Sort by NLL (lower = better) and take top K
        rows.sort(key=lambda x: x["nll_score"])
        selected = rows[:TOP_K]

        # Count methods in selection
        method_counts = {}
        for r in selected:
            method_counts[r["mpnn_method"]] = method_counts.get(r["mpnn_method"], 0) + 1
        print(f"  Selected top {len(selected)} by NLL")
        print(f"  Method breakdown: {method_counts}")
        print(f"  NLL range: {selected[0]['nll_score']:.4f} - {selected[-1]['nll_score']:.4f}")

        # Extract backbone number for naming
        bb_num = backbone_id.replace("design_", "")

        # Generate YAMLs
        for r in selected:
            method = r["mpnn_method"]
            idx = r["design_idx"]
            binder_seq = r["sequence"]

            if not binder_seq or len(binder_seq) < 30:
                continue

            yaml_name = f"loop55_{bb_num}_{method}_b{idx // 100}_d{idx % 100}"
            yaml_path = YAML_DIR / f"{yaml_name}.yaml"

            with open(yaml_path, "w") as f:
                f.write(YAML_TEMPLATE.format(
                    target_seq=TARGET_SEQ,
                    binder_seq=binder_seq,
                ))

            all_selected.append({
                "design_id": yaml_name,
                "backbone_id": f"loop55_{bb_num}",
                "mpnn_method": method,
                "nll_score": r["nll_score"],
                "sequence": binder_seq,
            })
            total_yamls += 1

    # Write combined scores CSV
    scores_csv = BASE_DIR / "mpnn_scores.csv"
    with open(scores_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["design_id", "backbone_id", "mpnn_method", "nll_score", "sequence"])
        w.writeheader()
        w.writerows(all_selected)

    print(f"\n{'='*50}")
    print(f"Generated {total_yamls} YAML files in {YAML_DIR}")
    print(f"Wrote {len(all_selected)} rows to {scores_csv}")


if __name__ == "__main__":
    main()
