"""Select top 1000 sequences per backbone by NLL and generate Boltz-2 YAMLs.

Auto-discovers backbones from the scores directory structure.
Score files are expected at: <scores-dir>/<method>/<backbone_stem>_scores.csv

The binder sequence is extracted from MPNN concatenated output by finding
the IL-13 target start marker and taking everything before it.

Usage:
    python scripts/select_and_generate_yamls.py \
        --scores-dir Length_80/refinement_scores/scores \
        --output-dir Length_80/refinement_refolding \
        --top-k 1000 \
        --loop-prefix loop80
"""

import argparse
import csv
import re
from pathlib import Path

IL13_SEQUENCE = (
    "TALRELIEELVNITQPLCNGSMVWSINLTAGMYCAALESLINVSGCSAIEKTQRMLSGFCPHK"
    "VSAGQFSSLHVRDTKIEVAQFVKDLLLHLKKLFR"
)

TARGET_START = "TALRELIEELV"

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

METHODS = ["proteinmpnn", "solublempnn", "enhanced"]

METHOD_SHORT = {
    "proteinmpnn": "protmpnn",
    "solublempnn": "solmpnn",
    "enhanced": "enhmpnn",
}


def extract_binder_sequence(full_seq):
    """Extract binder portion from concatenated MPNN output (binder+target)."""
    if "/" in full_seq:
        return full_seq.split("/")[0]
    idx = full_seq.find(TARGET_START)
    if idx > 0:
        return full_seq[:idx]
    target_len = len(IL13_SEQUENCE)
    if len(full_seq) > target_len:
        return full_seq[:len(full_seq) - target_len]
    return full_seq


def discover_backbones(scores_dir):
    """Auto-discover backbone stems from score CSV filenames."""
    stems = set()
    for method in METHODS:
        method_dir = scores_dir / method
        if not method_dir.exists():
            continue
        for f in method_dir.glob("*_scores.csv"):
            stem = f.name.replace("_scores.csv", "")
            stems.add(stem)
    return sorted(stems)


def backbone_id_from_stem(stem, loop_prefix):
    """Convert score file stem to a backbone_id.

    backbone_loop80_b1_17434 -> loop80_b1_17434
    """
    if stem.startswith("backbone_"):
        return stem[len("backbone_"):]
    return f"{loop_prefix}_{stem}"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--scores-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--top-k", type=int, default=1000)
    parser.add_argument("--loop-prefix", default="loop80")
    args = parser.parse_args()

    scores_dir = Path(args.scores_dir)
    output_dir = Path(args.output_dir)
    yamls_dir = output_dir / "boltz_inputs"
    yamls_dir.mkdir(parents=True, exist_ok=True)

    backbones = discover_backbones(scores_dir)
    if not backbones:
        print(f"ERROR: No score files found in {scores_dir}")
        return

    print(f"Discovered {len(backbones)} backbones: {backbones}")

    all_selected = []
    total_yamls = 0

    for backbone_stem in backbones:
        bb_id = backbone_id_from_stem(backbone_stem, args.loop_prefix)
        rows = []

        for method in METHODS:
            score_file = scores_dir / method / f"{backbone_stem}_scores.csv"
            if not score_file.exists():
                print(f"  WARNING: missing {score_file}")
                continue

            with open(score_file) as f:
                reader = csv.DictReader(f)
                for row in reader:
                    row["mpnn_method"] = method
                    row["backbone_id"] = bb_id
                    row["nll_score"] = float(row["nll_score"])
                    # Extract binder-only sequence
                    row["binder_seq"] = extract_binder_sequence(row["sequence"])
                    rows.append(row)

        if not rows:
            print(f"  WARNING: no scores for {backbone_stem}")
            continue

        rows.sort(key=lambda x: x["nll_score"])
        selected = rows[:args.top_k]

        print(f"{backbone_stem}: {len(rows)} total -> {len(selected)} selected "
              f"(NLL range: {selected[0]['nll_score']:.4f} - {selected[-1]['nll_score']:.4f})")

        method_counts = {}
        for r in selected:
            m = r["mpnn_method"]
            method_counts[m] = method_counts.get(m, 0) + 1
        print(f"  Methods: {method_counts}")

        for row in selected:
            method = row["mpnn_method"]
            method_short = METHOD_SHORT.get(method, method)
            design_id = row["design_id"]
            # Extract batch/design suffix (e.g., backbone_loop80_b1_17434_b68_d38 -> b68_d38)
            # Find the _bNN_dNN part
            m = re.search(r"(_b\d+_d\d+)$", design_id)
            suffix = m.group(1).lstrip("_") if m else design_id.split("_")[-1]

            yaml_name = f"{bb_id}_{method_short}_{suffix}"
            yaml_path = yamls_dir / f"{yaml_name}.yaml"

            binder_seq = row["binder_seq"]
            if binder_seq and binder_seq[0] != "C":
                binder_seq = "C" + binder_seq[1:]

            with open(yaml_path, "w") as yf:
                yf.write(YAML_TEMPLATE.format(
                    target_seq=IL13_SEQUENCE,
                    binder_seq=binder_seq,
                ))

            row["yaml_name"] = yaml_name
            row["sequence"] = binder_seq
            all_selected.append(row)
            total_yamls += 1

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
