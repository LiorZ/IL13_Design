"""Select N diverse representative sequences using Hamming MaxMin greedy selection.

Iteratively picks the sequence most distant from the already-selected set,
maximizing sequence diversity in the output. Works on equal-length sequences
(e.g., MPNN designs for the same backbone).

Supports two modes:
  Single file:  --input FILE --output FILE --n N
  Batch dir:    --input-dir DIR --output-dir DIR --n N
                Processes all .fa/.fasta files in {proteinmpnn,solublempnn,enhanced}/ subdirs.

Usage:
    # Single file
    python scripts/cluster_sequences.py -i candidates.fa -o selected.fa --n 334

    # Batch: process all MPNN method subdirectories
    python scripts/cluster_sequences.py \
        --input-dir refinement/mpnn_outputs \
        --output-dir refinement/mpnn_selected \
        --n 334
"""

import argparse
from pathlib import Path

import numpy as np

METHOD_DIRS = ["proteinmpnn", "solublempnn", "enhanced"]


def parse_fasta(fasta_path):
    """Parse FASTA file, return list of (header, sequence) tuples."""
    entries = []
    header = None
    seq_lines = []

    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if header is not None:
                    entries.append((header, "".join(seq_lines)))
                header = line[1:]
                seq_lines = []
            else:
                seq_lines.append(line)
    if header is not None:
        entries.append((header, "".join(seq_lines)))

    return entries


def write_fasta(entries, output_path):
    """Write list of (header, sequence) to FASTA file."""
    with open(output_path, "w") as f:
        for header, seq in entries:
            f.write(f">{header}\n{seq}\n")


def sequences_to_matrix(sequences):
    """Convert list of equal-length sequences to numpy uint8 matrix."""
    return np.array([[ord(c) for c in seq] for seq in sequences], dtype=np.uint8)


def maxmin_select(seq_matrix, n):
    """MaxMin greedy diversity selection.

    Starts from the first sequence, then iteratively picks the sequence
    with the largest minimum Hamming distance to any already-selected sequence.

    Returns list of selected indices.
    """
    n_seqs = seq_matrix.shape[0]
    if n >= n_seqs:
        return list(range(n_seqs))

    selected = [0]

    # min_dist[i] = min Hamming distance from seq i to any selected seq
    min_dist = np.sum(seq_matrix != seq_matrix[0], axis=1).astype(np.float64)
    min_dist[0] = -1  # mark selected

    for _ in range(n - 1):
        next_idx = int(np.argmax(min_dist))
        selected.append(next_idx)

        new_dist = np.sum(seq_matrix != seq_matrix[next_idx], axis=1).astype(np.float64)
        min_dist = np.minimum(min_dist, new_dist)
        min_dist[next_idx] = -1

    return selected


def cluster_single_file(input_path, output_path, n, verbose=True):
    """Cluster a single FASTA file and write N diverse representatives."""
    entries = parse_fasta(input_path)
    if not entries:
        if verbose:
            print(f"  SKIP (empty): {input_path}")
        return 0

    # Check for consistent lengths
    seq_lengths = {len(seq) for _, seq in entries}
    if len(seq_lengths) > 1:
        most_common_len = max(seq_lengths, key=lambda l: sum(1 for _, s in entries if len(s) == l))
        entries = [(h, s) for h, s in entries if len(s) == most_common_len]

    actual_n = min(n, len(entries))
    if actual_n == len(entries):
        write_fasta(entries, output_path)
        if verbose:
            print(f"  {input_path.name}: {len(entries)} seqs, all kept (< {n} requested)")
        return actual_n

    seq_matrix = sequences_to_matrix([seq for _, seq in entries])
    selected_indices = maxmin_select(seq_matrix, actual_n)
    selected_entries = [entries[i] for i in selected_indices]
    write_fasta(selected_entries, output_path)

    if verbose:
        print(f"  {input_path.name}: {len(entries)} -> {actual_n} selected")

    return actual_n


def run_batch(input_dir, output_dir, n):
    """Process all FASTA files in MPNN method subdirectories."""
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    total_in = 0
    total_out = 0
    files_processed = 0

    for method in METHOD_DIRS:
        method_in = input_dir / method
        method_out = output_dir / method
        if not method_in.exists():
            print(f"  WARNING: {method_in} not found, skipping")
            continue

        method_out.mkdir(parents=True, exist_ok=True)
        fasta_files = sorted(
            list(method_in.glob("*.fa")) + list(method_in.glob("*.fasta"))
        )
        print(f"\n{method}: {len(fasta_files)} FASTA files")

        for fasta_path in fasta_files:
            out_path = method_out / fasta_path.name
            n_in = len(parse_fasta(fasta_path))
            n_out = cluster_single_file(fasta_path, out_path, n)
            total_in += n_in
            total_out += n_out
            files_processed += 1

    print(f"\nBatch complete: {files_processed} files, {total_in} -> {total_out} sequences")


def main():
    parser = argparse.ArgumentParser(
        description="Select N diverse representative sequences using Hamming MaxMin.",
    )
    # Single file mode
    parser.add_argument("--input", "-i", type=Path, default=None,
                        help="Input FASTA file (single-file mode).")
    parser.add_argument("--output", "-o", type=Path, default=None,
                        help="Output FASTA file (single-file mode).")
    # Batch directory mode
    parser.add_argument("--input-dir", type=Path, default=None,
                        help="Input directory with method subdirs (batch mode).")
    parser.add_argument("--output-dir", type=Path, default=None,
                        help="Output directory for selected FASTAs (batch mode).")
    # Common
    parser.add_argument("--n", type=int, required=True,
                        help="Number of representative sequences to select per file.")
    args = parser.parse_args()

    # Validate mode
    single_mode = args.input is not None and args.output is not None
    batch_mode = args.input_dir is not None and args.output_dir is not None

    if not single_mode and not batch_mode:
        parser.error("Provide either --input/--output (single) or --input-dir/--output-dir (batch).")
    if single_mode and batch_mode:
        parser.error("Cannot use both single-file and batch modes.")

    if batch_mode:
        print(f"Batch mode: {args.input_dir} -> {args.output_dir}, N={args.n}")
        run_batch(args.input_dir, args.output_dir, args.n)
    else:
        entries = parse_fasta(args.input)
        print(f"Loaded {len(entries)} sequences from {args.input}")

        if not entries:
            print("ERROR: No sequences found.")
            return

        # Check for consistent lengths
        seq_lengths = {len(seq) for _, seq in entries}
        if len(seq_lengths) > 1:
            most_common_len = max(seq_lengths, key=lambda l: sum(1 for _, s in entries if len(s) == l))
            print(f"WARNING: Mixed lengths {seq_lengths}, keeping {most_common_len}")
            entries = [(h, s) for h, s in entries if len(s) == most_common_len]

        n = min(args.n, len(entries))
        if n == len(entries):
            print(f"Requested {args.n} but only {len(entries)} available. Returning all.")
            write_fasta(entries, args.output)
            return

        seq_matrix = sequences_to_matrix([seq for _, seq in entries])
        print(f"Selecting {n} from {len(entries)} sequences (length {seq_matrix.shape[1]})")

        selected_indices = maxmin_select(seq_matrix, n)
        selected_entries = [entries[i] for i in selected_indices]

        write_fasta(selected_entries, args.output)

        # Diversity stats
        if n > 1:
            sel_matrix = seq_matrix[selected_indices]
            dists = []
            for i in range(n):
                for j in range(i + 1, n):
                    dists.append(np.sum(sel_matrix[i] != sel_matrix[j]))
            dists = np.array(dists)

            rng = np.random.default_rng(42)
            rand_indices = rng.choice(len(entries), size=n, replace=False)
            rand_matrix = seq_matrix[rand_indices]
            rand_dists = []
            for i in range(n):
                for j in range(i + 1, n):
                    rand_dists.append(np.sum(rand_matrix[i] != rand_matrix[j]))
            rand_dists = np.array(rand_dists)

            print(f"\nSelected {n} sequences -> {args.output}")
            print(f"Pairwise Hamming distance:")
            print(f"             MaxMin   Random")
            print(f"  Min:       {dists.min():>6}   {rand_dists.min():>6}")
            print(f"  Median:    {np.median(dists):>6.0f}   {np.median(rand_dists):>6.0f}")
            print(f"  Mean:      {dists.mean():>6.1f}   {rand_dists.mean():>6.1f}")
            print(f"  Max:       {dists.max():>6}   {rand_dists.max():>6}")


if __name__ == "__main__":
    main()
