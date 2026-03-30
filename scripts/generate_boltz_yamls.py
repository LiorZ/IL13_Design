"""Generate Boltz-2 refolding YAMLs from MPNN-designed sequences.

Parses the target sequence from the target CIF structure file.
MPNN output: Chain A = binder (cyclic), Chain B = target.
MPNN concatenates chains A+B without separator.

Also compiles mpnn_scores.csv from FASTA headers.

Usage:
    python generate_boltz_yamls.py \
        --length-dir Length_50 \
        --loop-prefix loop50 \
        --target-cif targets/IL13_AF3.cif
"""

import argparse
import csv
import re
from pathlib import Path

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def parse_sequence_from_cif(cif_path, chain_id=None):
    """Extract protein sequence from _entity_poly_seq records in a CIF file.

    If chain_id is given, only that chain's entity is returned.
    Otherwise returns the first (or only) polymer entity.
    """
    # First, map chain -> entity_id from _entity_poly if available
    chain_to_entity = {}
    entity_residues = {}  # entity_id -> [(num, one_letter)]

    with open(cif_path) as f:
        lines = f.readlines()

    # Parse _entity_poly for chain mapping
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if line == "_entity_poly.entity_id":
            # Single-value style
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

    # Parse _entity_poly_seq loop
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if line == "loop_" and i + 1 < len(lines) and "_entity_poly_seq." in lines[i + 1]:
            # Read column names
            i += 1
            col_names = []
            while i < len(lines) and lines[i].strip().startswith("_entity_poly_seq."):
                col_names.append(lines[i].strip().split(".")[-1])
                i += 1
            eid_idx = col_names.index("entity_id")
            mon_idx = col_names.index("mon_id")
            num_idx = col_names.index("num")
            # Read data rows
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

    # Pick the right entity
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
  template_id: A
"""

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


def extract_binder_sequence(entry, target_sequence):
    """Extract the binder (chain A) sequence from Foundry MPNN output."""
    seq = entry["sequence"]

    if "/" in seq:
        chains = seq.split("/")
        return chains[0]

    # Use the first 11 residues of the target as a start marker
    target_start = target_sequence[:11]
    idx = seq.find(target_start)
    if idx > 0:
        return seq[:idx]

    target_len = len(target_sequence)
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
    """Extract the 5-digit backbone number from filename."""
    match = re.search(r"(\d{5})", name)
    return match.group(1) if match else name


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
        "--target-cif", type=Path, default=Path("targets/IL13_AF3.cif"),
        help="Path to target CIF file to parse the target sequence from.",
    )
    parser.add_argument(
        "--template-cif", type=str, default="/root/IL13_AF3.cif",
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
    parser.add_argument(
        "--max-per-file", type=int, default=None,
        help="Max sequences to process per FASTA file. Default: all.",
    )
    args = parser.parse_args()

    target_cif = args.target_cif.resolve()
    il13_sequence = parse_sequence_from_cif(target_cif)
    print(f"Parsed target sequence ({len(il13_sequence)} residues) from {target_cif}")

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
            if args.max_per_file is not None:
                entries = entries[:args.max_per_file]

            for seq_idx, entry in enumerate(entries):
                binder_seq = extract_binder_sequence(entry, il13_sequence)
                if binder_seq[0] != "C":
                    print(f"WARNING: {fasta_path.stem} entry {seq_idx} "
                          f"starts with {binder_seq[0]}, not C — forcing Cys")
                    binder_seq = "C" + binder_seq[1:]
                mpnn_score = extract_mpnn_score(entry["header"])
                design_id = f"{loop_prefix}_{bb_num}_{method_short}_{seq_idx:04d}"

                yaml_content = YAML_TEMPLATE.format(
                    target_seq=il13_sequence,
                    binder_seq=binder_seq,
                    template_cif=template_cif,
                )
                (out_dir / f"{design_id}.yaml").write_text(yaml_content)
                total_yamls += 1

                all_scores.append({
                    "design_id": design_id,
                    "backbone_id": f"{loop_prefix}_{bb_num}",
                    "mpnn_method": method_short,
                    "seq_idx": seq_idx,
                    "mpnn_score": mpnn_score,
                    "sequence": binder_seq,
                    "seq_length": len(binder_seq),
                })

    scores_path = length_dir / "mpnn_scores.csv"
    if all_scores:
        fieldnames = ["design_id", "backbone_id", "mpnn_method", "seq_idx",
                       "mpnn_score", "sequence", "seq_length"]
        with open(scores_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(all_scores)

    print(f"\nGenerated {total_yamls} Boltz YAML files in {out_dir}")
    print(f"MPNN scores saved to {scores_path} ({len(all_scores)} entries)")


if __name__ == "__main__":
    main()
