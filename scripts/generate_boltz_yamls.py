"""Generate Boltz-2 refolding YAMLs from MPNN-designed sequences.

Uses 4i77 chain Z (IL-13, 97 residues) as target.
MPNN output: Chain A = binder (cyclic), Chain B = target (97 res).
MPNN concatenates chains A+B without separator.
Target chain always starts with 'TALRELIEELV'.

Also compiles mpnn_scores.csv from FASTA headers.

Usage:
    python generate_boltz_yamls.py \
        --length-dir Length_50 \
        --loop-prefix loop50
"""

import argparse
import csv
import re
from pathlib import Path

# IL-13 sequence from 4i77 chain Z (97 residues)
IL13_SEQUENCE = (
    "TALRELIEELVNITQPLCNGSMVWSINLTAGMYCAALESLINVSGCSAIEKTQRMLSGFC"
    "PHKVSAGQFSSLHVRDTKIEVAQFVKDLLLHLKKLFR"
)

# Map directory names to short method IDs
METHOD_MAP = {
    "proteinmpnn": "protmpnn",
    "solublempnn": "solmpnn",
    "enhanced": "enhmpnn",
}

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
- cif: {template_cif}
  chain_id: A
  template_id: C
"""

# Target chain start marker for splitting concatenated FASTA
TARGET_START = "TALRELIEELV"


def parse_mpnn_fasta(fasta_path):
    """Parse an MPNN FASTA file into a list of {header, sequence} dicts."""
    sequences = []
    current_header = None
    current_seq_lines = []

    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_header is not None:
                    sequences.append({
                        "header": current_header,
                        "sequence": "".join(current_seq_lines),
                    })
                current_header = line[1:]
                current_seq_lines = []
            else:
                current_seq_lines.append(line)
    if current_header is not None:
        sequences.append({
            "header": current_header,
            "sequence": "".join(current_seq_lines),
        })
    return sequences


def extract_binder_sequence(entry):
    """Extract the binder (chain A) sequence from Foundry MPNN output."""
    seq = entry["sequence"]

    if "/" in seq:
        chains = seq.split("/")
        return chains[0]

    idx = seq.find(TARGET_START)
    if idx > 0:
        return seq[:idx]

    target_len = len(IL13_SEQUENCE)
    if len(seq) > target_len:
        return seq[:len(seq) - target_len]

    return seq


def extract_mpnn_score(header):
    """Extract MPNN score from FASTA header line."""
    for pattern in [
        r"sequence_recovery=([\d.]+)",
        r"score=([\d.]+)",
        r"global_score=([\d.]+)",
        r"overall_confidence=([\d.]+)",
    ]:
        match = re.search(pattern, header)
        if match:
            return float(match.group(1))
    return float("nan")


def backbone_num_from_name(name):
    """Extract a unique backbone identifier from filename.

    Handles batch-prefixed names like 'batch1_design_00115' → 'b1_00115'
    and plain names like 'design_00115' → '00115'.
    """
    # Match batch-prefixed: batch1_design_00115
    match = re.match(r"batch(\d+)_design_(\d{5})", name)
    if match:
        return f"b{match.group(1)}_{match.group(2)}"
    # Fallback: extract any 5-digit number
    match = re.search(r"(\d{5})", name)
    return match.group(1) if match else name


def batch_num_from_header(header):
    """Extract batch number from FASTA header."""
    match = re.search(r"_b(\d+)_d\d+", header)
    if match:
        return f"{int(match.group(1)):02d}"
    return "00"


def main():
    parser = argparse.ArgumentParser(
        description="Generate Boltz-2 refolding YAMLs from MPNN sequences.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--length-dir", type=Path, required=True,
        help="Length directory (e.g. Length_50, Length_55) containing mpnn_outputs/.",
    )
    parser.add_argument(
        "--loop-prefix", type=str, required=True,
        help="Prefix for design IDs (e.g. loop50, loop55).",
    )
    parser.add_argument(
        "--template-cif", type=str, default="/root/4i77.cif",
        help="Path to target template CIF on the compute instance.",
    )
    parser.add_argument(
        "--mpnn-dir", type=str, default="mpnn_outputs",
        help="Name of MPNN outputs subdirectory within length-dir.",
    )
    parser.add_argument(
        "--out-dir", type=str, default="boltz_inputs",
        help="Name of Boltz YAML output subdirectory within length-dir.",
    )
    args = parser.parse_args()

    length_dir = args.length_dir.resolve()
    seq_dir = length_dir / args.mpnn_dir
    out_dir = length_dir / args.out_dir
    loop_prefix = args.loop_prefix
    template_cif = args.template_cif

    out_dir.mkdir(parents=True, exist_ok=True)
    total_yamls = 0
    all_scores = []

    for method_dir_name, method_short in METHOD_MAP.items():
        method_dir = seq_dir / method_dir_name
        if not method_dir.exists():
            print(f"WARNING: {method_dir} not found, skipping")
            continue

        fasta_files = sorted(
            list(method_dir.glob("**/*.fa"))
            + list(method_dir.glob("**/*.fasta"))
        )
        print(f"{method_dir_name} ({method_short}): found {len(fasta_files)} FASTA files")

        for fasta_path in fasta_files:
            bb_num = backbone_num_from_name(fasta_path.stem)
            entries = parse_mpnn_fasta(fasta_path)

            for entry in entries[:10]:
                binder_seq = extract_binder_sequence(entry)
                if binder_seq[0] != "C":
                    print(f"WARNING: {fasta_path.stem} batch {entry['header']} "
                          f"starts with {binder_seq[0]}, not C — forcing Cys")
                    binder_seq = "C" + binder_seq[1:]
                mpnn_score = extract_mpnn_score(entry["header"])
                batch_num = batch_num_from_header(entry["header"])
                design_id = f"{loop_prefix}_{bb_num}_{method_short}_{batch_num}"

                yaml_content = YAML_TEMPLATE.format(
                    target_seq=IL13_SEQUENCE,
                    binder_seq=binder_seq,
                    template_cif=template_cif,
                )
                (out_dir / f"{design_id}.yaml").write_text(yaml_content)
                total_yamls += 1

                all_scores.append({
                    "design_id": design_id,
                    "backbone_id": f"{loop_prefix}_{bb_num}",
                    "mpnn_method": method_short,
                    "batch_num": batch_num,
                    "mpnn_score": mpnn_score,
                    "sequence": binder_seq,
                    "seq_length": len(binder_seq),
                })

    scores_path = length_dir / "mpnn_scores.csv"
    if all_scores:
        fieldnames = ["design_id", "backbone_id", "mpnn_method", "batch_num",
                       "mpnn_score", "sequence", "seq_length"]
        with open(scores_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(all_scores)

    print(f"\nGenerated {total_yamls} Boltz YAML files in {out_dir}")
    print(f"MPNN scores saved to {scores_path} ({len(all_scores)} entries)")


if __name__ == "__main__":
    main()
