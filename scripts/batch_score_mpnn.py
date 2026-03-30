"""Batch NLL scoring of MPNN-designed sequences using LigandMPNN.

Encodes the backbone ONCE, then scores each sequence by swapping S and
running only the autoregressive decoder. Uses model.score() which does
a single forward pass (not the L-pass single_aa_score).

Usage:
    cd /workspace/LigandMPNN
    python /workspace/batch_score_mpnn.py \
        --pdb_path /workspace/backbones/design_00812.cif \
        --fasta /workspace/mpnn_outputs/proteinmpnn/design_00812.fa \
        --output /workspace/scores/proteinmpnn/design_00812_scores.csv \
        --model_type protein_mpnn \
        --checkpoint /root/.foundry/checkpoints/proteinmpnn_v_48_020.pt \
        --chains_to_design A
"""

import argparse
import csv
import itertools
import os
import re
import sys

import numpy as np
import torch

# Add LigandMPNN to path
LIGAND_MPNN_DIR = os.environ.get("LIGANDMPNN_DIR", "/workspace/LigandMPNN")
sys.path.insert(0, LIGAND_MPNN_DIR)

from data_utils import alphabet, featurize, parse_PDB
from model_utils import ProteinMPNN, cat_neighbors_nodes

AA_TO_IDX = {aa: i for i, aa in enumerate(alphabet)}


def parse_fasta(path):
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
    m = re.search(r"sequence_recovery=([\d.]+)", header)
    return float(m.group(1)) if m else None


def score_batch(model, h_V_enc, h_E_enc, E_idx_enc, mask_enc,
                chain_mask_enc, S_batch, randn_batch, device):
    """Score a batch of sequences using autoregressive decoding (single pass).

    S_batch: [B, L] tensor of sequences
    Returns: [B] tensor of mean NLL over chain_mask positions
    """
    B, L = S_batch.shape

    chain_mask = mask_enc.expand(B, -1) * chain_mask_enc.expand(B, -1)
    decoding_order = torch.argsort(
        (chain_mask + 0.0001) * torch.abs(randn_batch)
    )

    E_idx = E_idx_enc.expand(B, -1, -1)
    permutation_matrix_reverse = torch.nn.functional.one_hot(
        decoding_order, num_classes=L
    ).float()
    order_mask_backward = torch.einsum(
        "ij, biq, bjp->bqp",
        (1 - torch.triu(torch.ones(L, L, device=device))),
        permutation_matrix_reverse,
        permutation_matrix_reverse,
    )
    mask_attend = torch.gather(order_mask_backward, 2, E_idx).unsqueeze(-1)
    mask_1D = mask_enc.expand(B, -1).view(B, L, 1, 1)
    mask_bw = mask_1D * mask_attend
    mask_fw = mask_1D * (1.0 - mask_attend)

    h_V = h_V_enc.expand(B, -1, -1).clone()
    h_E = h_E_enc.expand(B, -1, -1, -1)
    mask = mask_enc.expand(B, -1)

    h_S = model.W_s(S_batch)
    h_ES = cat_neighbors_nodes(h_S, h_E, E_idx)
    h_EX_encoder = cat_neighbors_nodes(torch.zeros_like(h_S), h_E, E_idx)
    h_EXV_encoder = cat_neighbors_nodes(h_V, h_EX_encoder, E_idx)
    h_EXV_encoder_fw = mask_fw * h_EXV_encoder

    for layer in model.decoder_layers:
        h_ESV = cat_neighbors_nodes(h_V, h_ES, E_idx)
        h_ESV = mask_bw * h_ESV + h_EXV_encoder_fw
        h_V = layer(h_V, h_ESV, mask)

    logits = model.W_out(h_V)  # [B, L, 21]
    log_probs = torch.nn.functional.log_softmax(logits, dim=-1)  # [B, L, 21]

    # NLL per position: -log_probs at the true amino acid
    nll = -torch.gather(log_probs, 2, S_batch.unsqueeze(-1).long()).squeeze(-1)  # [B, L]

    # Mean NLL over designed positions only
    design_mask = chain_mask_enc.expand(B, -1).float()
    nll_designed = (nll * design_mask).sum(dim=1) / design_mask.sum(dim=1).clamp(min=1)

    return nll_designed  # [B]


def main():
    parser = argparse.ArgumentParser(description="Batch MPNN NLL scoring")
    parser.add_argument("--pdb_path", required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--checkpoint", required=True)
    parser.add_argument("--model_type", default="protein_mpnn",
                        choices=["protein_mpnn", "ligand_mpnn", "soluble_mpnn"])
    parser.add_argument("--chains_to_design", default="A")
    parser.add_argument("--parse_these_chains_only", default="")
    parser.add_argument("--batch_size", type=int, default=64,
                        help="Sequences per GPU batch")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)

    # ── Load model ──────────────────────────────────────────────────
    checkpoint = torch.load(args.checkpoint, map_location=device, weights_only=False)
    if args.model_type == "ligand_mpnn":
        atom_context_num = checkpoint.get("atom_context_num", 16)
    else:
        atom_context_num = 1
    k_neighbors = checkpoint["num_edges"]

    model = ProteinMPNN(
        node_features=128, edge_features=128, hidden_dim=128,
        num_encoder_layers=3, num_decoder_layers=3,
        k_neighbors=k_neighbors, device=device,
        atom_context_num=atom_context_num,
        model_type=args.model_type,
        ligand_mpnn_use_side_chain_context=0,
    )
    model.load_state_dict(checkpoint["model_state_dict"])
    model.to(device)
    model.eval()

    # ── Parse backbone ──────────────────────────────────────────────
    print(f"Parsing backbone: {args.pdb_path}")
    protein_dict, backbone, other_atoms, icodes, _ = parse_PDB(
        args.pdb_path, device=device,
        chains=args.parse_these_chains_only,
        parse_all_atoms=False, parse_atoms_with_zero_occupancy=0,
    )

    chain_letters_list = list(protein_dict["chain_letters"])
    chains_to_design_list = args.chains_to_design.split(",")
    chain_mask = torch.tensor(
        np.array([c in chains_to_design_list for c in chain_letters_list], dtype=np.int32),
        device=device,
    )
    protein_dict["chain_mask"] = chain_mask

    binder_positions = [i for i, c in enumerate(chain_letters_list) if c in chains_to_design_list]
    binder_len = len(binder_positions)
    print(f"Binder: {binder_len} positions, Total: {len(chain_letters_list)} positions")

    if other_atoms:
        other_atoms.setBetas(other_atoms.getBetas() * 0.0)

    # Featurize once
    feature_dict = featurize(
        protein_dict, cutoff_for_score=8.0,
        use_atom_context=(1 if args.model_type == "ligand_mpnn" else 0),
        number_of_ligand_atoms=atom_context_num,
        model_type=args.model_type,
    )
    feature_dict["batch_size"] = 1
    feature_dict["symmetry_residues"] = [[]]

    L = feature_dict["S"].shape[1]

    # ── Encode backbone ONCE ────────────────────────────────────────
    print("Encoding backbone...")
    with torch.no_grad():
        h_V_enc, h_E_enc, E_idx_enc = model.encode(feature_dict)
    mask_enc = feature_dict["mask"]          # [1, L]
    chain_mask_enc = feature_dict["chain_mask"]  # [1, L] from protein_dict
    # Re-read the chain_mask from the feature dict (featurize may modify it)
    chain_mask_enc = (mask_enc * chain_mask.unsqueeze(0)).to(device)

    S_orig = feature_dict["S"].clone()  # [1, L]

    # ── Parse FASTA ─────────────────────────────────────────────────
    entries = parse_fasta(args.fasta)
    if not entries:
        sys.exit(f"No sequences in {args.fasta}")
    print(f"Scoring {len(entries)} sequences in batches of {args.batch_size}...")

    # Pre-convert all sequences to index tensors
    all_S = []
    valid_indices = []
    for idx, (name, header, full_seq) in enumerate(entries):
        binder_seq = full_seq[:binder_len]
        if len(binder_seq) != binder_len:
            continue
        S_new = S_orig.clone().squeeze(0)  # [L]
        for j, pos in enumerate(binder_positions):
            aa = binder_seq[j]
            if aa in AA_TO_IDX:
                S_new[pos] = AA_TO_IDX[aa]
        all_S.append(S_new)
        valid_indices.append(idx)

    all_S = torch.stack(all_S, dim=0).to(device)  # [N, L]
    N = all_S.shape[0]
    print(f"  {N} valid sequences to score")

    # ── Score in batches ────────────────────────────────────────────
    all_nll = []
    BS = args.batch_size
    with torch.no_grad():
        for start in range(0, N, BS):
            end = min(start + BS, N)
            if start % 2000 == 0:
                print(f"  [{start}/{N}]")
            S_batch = all_S[start:end]  # [bs, L]
            bs = S_batch.shape[0]
            randn_batch = torch.randn([bs, L], device=device)

            nll_batch = score_batch(
                model, h_V_enc, h_E_enc, E_idx_enc, mask_enc,
                chain_mask_enc, S_batch, randn_batch, device,
            )
            all_nll.append(nll_batch.cpu())

    all_nll = torch.cat(all_nll, dim=0).numpy()  # [N]

    # ── Build results ───────────────────────────────────────────────
    results = []
    for i, orig_idx in enumerate(valid_indices):
        name, header, full_seq = entries[orig_idx]
        binder_seq = full_seq[:binder_len]
        recovery = extract_recovery(header)
        results.append({
            "design_id": name,
            "nll_score": round(float(all_nll[i]), 4),
            "sequence_recovery": round(recovery, 4) if recovery else "",
            "sequence": binder_seq,
        })

    results.sort(key=lambda x: x["nll_score"])

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["design_id", "nll_score", "sequence_recovery", "sequence"])
        w.writeheader()
        w.writerows(results)

    print(f"\nWrote {len(results)} scores to {args.output}")
    if results:
        print(f"  Best NLL:  {results[0]['nll_score']} ({results[0]['design_id']})")
        print(f"  Worst NLL: {results[-1]['nll_score']} ({results[-1]['design_id']})")
        print(f"  Median NLL: {results[len(results)//2]['nll_score']}")


if __name__ == "__main__":
    main()
