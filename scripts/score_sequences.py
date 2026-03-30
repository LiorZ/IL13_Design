"""Score MPNN-designed sequences using teacher-forcing NLL.

Runs the Foundry `mpnn` CLI in score-only mode with the specified checkpoint.
The checkpoint MUST match the model that generated the sequences:

  - ProteinMPNN:   proteinmpnn_v_48_020.pt     (model_type: protein_mpnn)
  - SolubleMPNN:   solublempnn_v_48_020.pt      (model_type: protein_mpnn)
  - Enhanced MPNN: enhanced_mpnn_step_80000.pt   (model_type: ligand_mpnn)

Output: CSV with columns (design_id, nll_score, sequence_recovery, sequence),
sorted by nll_score ascending (lower = better).

Usage:
    python score_sequences.py \\
        --backbone /workspace/backbones/<backbone>.cif \\
        --fasta /workspace/mpnn_outputs/<method>/<backbone>.fa \\
        --output /workspace/scores/<backbone>_<method>_scores.csv \\
        --checkpoint /path/to/checkpoint.pt \\
        --model-type protein_mpnn \\
        --design-chain B \\
        --batch-size 100
"""

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np


def parse_args():
    p = argparse.ArgumentParser(
        description="Score MPNN sequences via teacher-forcing NLL"
    )
    p.add_argument("--backbone", required=True, help="Backbone CIF/PDB file")
    p.add_argument("--fasta", required=True, help="FASTA with sequences to score")
    p.add_argument("--output", required=True, help="Output CSV path")
    p.add_argument("--checkpoint", required=True, help="MPNN checkpoint (.pt)")
    p.add_argument(
        "--model-type",
        required=True,
        choices=["protein_mpnn", "ligand_mpnn"],
        help="protein_mpnn for ProteinMPNN/SolubleMPNN, ligand_mpnn for Enhanced MPNN",
    )
    p.add_argument(
        "--design-chain", default="B", help="Binder chain ID (default: B)"
    )
    p.add_argument(
        "--batch-size", type=int, default=100, help="Batch size (default: 100)"
    )
    return p.parse_args()


def parse_fasta(path):
    """Return list of (name, full_header, sequence)."""
    entries = []
    name = header = None
    parts = []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    entries.append((name, header, "".join(parts)))
                header = line[1:]
                name = header.split(",")[0].strip()
                parts = []
            elif line.strip():
                parts.append(line.strip())
    if name is not None:
        entries.append((name, header, "".join(parts)))
    return entries


def extract_recovery(header):
    """Extract sequence_recovery value from FASTA header."""
    m = re.search(r"sequence_recovery=([\d.]+)", header)
    return float(m.group(1)) if m else None


def parse_score_fasta(path):
    """Parse a score-only output FASTA with score= in headers."""
    entries = parse_fasta(path)
    results = []
    for name, header, seq in entries:
        m = re.search(r"(?:score|global_score|overall_score)=([-\d.]+)", header)
        score = float(m.group(1)) if m else None
        recovery = extract_recovery(header)
        results.append((name, score, recovery, seq))
    return results


def parse_score_npz(path, n_seqs):
    """Parse score-only NPZ output, returning list of NLL scores."""
    data = np.load(path, allow_pickle=True)
    keys = list(data.keys())

    # Try direct global scores
    for key in ["global_score", "score", "scores", "mean_score"]:
        if key in data:
            return np.atleast_1d(data[key]).tolist()

    # Compute from log_probs
    if "log_probs" in data and "S" in data:
        log_probs = data["log_probs"]  # [N, L, 21]
        S = data["S"].astype(int)  # [N, L]
        mask = data.get("mask", np.ones((1, S.shape[1])))
        chain_mask = data.get("chain_mask", np.ones((1, S.shape[1])))
        design_mask = (mask * chain_mask).flatten()

        scores = []
        for i in range(min(S.shape[0], n_seqs)):
            nll = -log_probs[i, np.arange(S.shape[1]), S[i]]
            denom = max(design_mask.sum(), 1.0)
            scores.append(float((nll * design_mask).sum() / denom))
        return scores

    raise ValueError(f"Cannot parse NPZ with keys: {keys}")


def main():
    args = parse_args()
    fasta_path = Path(args.fasta)
    backbone_path = Path(args.backbone)

    if not fasta_path.exists():
        sys.exit(f"FASTA not found: {fasta_path}")
    if not backbone_path.exists():
        sys.exit(f"Backbone not found: {backbone_path}")

    entries = parse_fasta(str(fasta_path))
    if not entries:
        sys.exit(f"No sequences in {fasta_path}")
    print(f"Scoring {len(entries)} sequences from {fasta_path.name}")
    print(f"Model: {args.model_type}, Checkpoint: {Path(args.checkpoint).name}")

    score_dir = tempfile.mkdtemp(prefix="mpnn_score_")

    try:
        cmd = [
            "mpnn",
            "--model_type", args.model_type,
            "--checkpoint_path", args.checkpoint,
            "--is_legacy_weights", "True",
            "--structure_path", str(backbone_path),
            "--out_directory", score_dir,
            "--score_only", "1",
            "--path_to_fasta", str(fasta_path),
            "--batch_size", str(args.batch_size),
        ]

        print(f"CMD: {' '.join(cmd)}")
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)

        if proc.returncode != 0:
            print(proc.stdout[-2000:] if len(proc.stdout) > 2000 else proc.stdout)
            print(proc.stderr[-2000:] if len(proc.stderr) > 2000 else proc.stderr)
            sys.exit(f"mpnn --score_only failed (exit {proc.returncode})")

        # --- Parse output ---
        results = []
        score_only_dir = Path(score_dir) / "score_only"

        # Strategy 1: FASTA output with scores in headers
        fa_files = (
            sorted(score_only_dir.glob("*.fa"))
            if score_only_dir.exists()
            else []
        )
        if fa_files:
            for fa in fa_files:
                scored = parse_score_fasta(str(fa))
                for name, score, recovery, seq in scored:
                    if score is not None:
                        results.append(
                            {
                                "design_id": name,
                                "nll_score": round(score, 4),
                                "sequence_recovery": (
                                    round(recovery, 4) if recovery else ""
                                ),
                                "sequence": seq,
                            }
                        )

        # Strategy 2: NPZ output
        if not results:
            npz_files = (
                sorted(score_only_dir.glob("*.npz"))
                if score_only_dir.exists()
                else []
            )
            if npz_files:
                for npz in npz_files:
                    scores = parse_score_npz(str(npz), len(entries))
                    for i, score in enumerate(scores):
                        if i < len(entries):
                            name, header, seq = entries[i]
                            recovery = extract_recovery(header)
                            results.append(
                                {
                                    "design_id": name,
                                    "nll_score": round(score, 4),
                                    "sequence_recovery": (
                                        round(recovery, 4) if recovery else ""
                                    ),
                                    "sequence": seq,
                                }
                            )

        if not results:
            for d in [score_dir, str(score_only_dir)]:
                if Path(d).exists():
                    print(f"Contents of {d}: {os.listdir(d)}")
            sys.exit("Could not find or parse score output")

        # Sort by NLL ascending (lower = better)
        results.sort(key=lambda x: x["nll_score"])

        # Write CSV
        Path(args.output).parent.mkdir(parents=True, exist_ok=True)
        with open(args.output, "w", newline="") as f:
            w = csv.DictWriter(
                f,
                fieldnames=[
                    "design_id",
                    "nll_score",
                    "sequence_recovery",
                    "sequence",
                ],
            )
            w.writeheader()
            w.writerows(results)

        print(f"Wrote {len(results)} scores to {args.output}")
        if results:
            print(
                f"  Best NLL:  {results[0]['nll_score']} ({results[0]['design_id']})"
            )
            print(
                f"  Worst NLL: {results[-1]['nll_score']} ({results[-1]['design_id']})"
            )

    finally:
        shutil.rmtree(score_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
