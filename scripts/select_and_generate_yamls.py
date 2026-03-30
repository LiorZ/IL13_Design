"""Select top 1000 sequences per backbone by NLL and generate Boltz-2 YAMLs.

Usage:
    python scripts/select_and_generate_yamls.py \
        --scores-dir Length_55/refinement_scores/scores \
        --output-dir Length_55/refinement_refolding \
        --top-k 1000 \
        --loop-prefix loop55 \
        --target-cif targets/IL13_AF3.cif
"""

import argparse
import csv
import os
from pathlib import Path

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def parse_sequence_from_cif(cif_path, chain_id=None):
    """Extract protein sequence from _entity_poly_seq records in a CIF file."""
    chain_to_entity = {}
    entity_residues = {}

    with open(cif_path) as f:
        lines = f.readlines()

    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if line == "_entity_poly.entity_id":
            entity_id = None
            strand_id = None
            while i < len(lines):
                line = lines[i].strip()
                if line.startswith("_entity_poly.entity_id"):
                    entity_id = lines[i].split()[-1].strip()
                elif line.startswith("_entity_poly.pdbx_strand_id"):
                    strand_id = lines[i].split()[-1].strip()
                elif line.startswith("#") or (not line.startswith("_entity_poly.")):
                    break
                i += 1
            if entity_id and strand_id:
                for ch in strand_id.split(","):
                    chain_to_entity[ch.strip()] = entity_id
            continue
        i += 1

    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if line == "loop_" and i + 1 < len(lines) and "_entity_poly_seq." in lines[i + 1]:
            i += 1
            col_names = []
            while i < len(lines) and lines[i].strip().startswith("_entity_poly_seq."):
                col_names.append(lines[i].strip().split(".")[-1])
                i += 1
            eid_idx = col_names.index("entity_id")
            mon_idx = col_names.index("mon_id")
            num_idx = col_names.index("num")
            while i < len(lines) and not lines[i].strip().startswith("#"):
                parts = lines[i].split()
                if len(parts) >= len(col_names):
                    eid = parts[eid_idx]
                    mon = parts[mon_idx]
                    num = int(parts[num_idx])
                    one = THREE_TO_ONE.get(mon, "X")
                    entity_residues.setdefault(eid, []).append((num, one))
                i += 1
            break
        i += 1

    if not entity_residues:
        raise ValueError(f"No _entity_poly_seq records found in {cif_path}")

    if chain_id and chain_to_entity:
        target_entity = chain_to_entity.get(chain_id)
        if target_entity and target_entity in entity_residues:
            residues = entity_residues[target_entity]
        else:
            raise ValueError(f"Chain {chain_id} not found in {cif_path}")
    else:
        residues = next(iter(entity_residues.values()))

    residues.sort(key=lambda x: x[0])
    return "".join(r[1] for r in residues)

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
- cif: /root/IL13_AF3.cif
  chain_id: A
  template_id: A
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
    parser.add_argument("--target-cif", type=Path, default=Path("targets/IL13_AF3.cif"),
                        help="Path to target CIF file to parse the target sequence from.")
    args = parser.parse_args()

    target_cif = args.target_cif.resolve()
    il13_sequence = parse_sequence_from_cif(target_cif)
    print(f"Parsed target sequence ({len(il13_sequence)} residues) from {target_cif}")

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
                    target_seq=il13_sequence,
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
