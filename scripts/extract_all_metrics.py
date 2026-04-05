"""Extract Boltz-2 confidence metrics, N-C distances, and RMSD for refolded designs.

Generic script — all paths and chain mappings are configurable via CLI arguments.
Processes N designs x M models each -> all_confidence_metrics.csv with median
values across diffusion samples.

Usage:
    python extract_all_metrics.py \\
        --predictions-dir <path_to_boltz_predictions> \\
        --output <output.csv> \\
        [--scaffolds-dir <path_to_backbone_cifs>] \\
        [--scaffold-prefix <prefix>] \\
        [--bb-binder-chain A] [--bb-target-chain B] \\
        [--ref-binder-chain B] [--ref-target-chain A] \\
        [--n-models 3] [--design-id-parts 4]
"""

import argparse
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.SVDSuperimposer import SVDSuperimposer

BACKBONE_ATOMS = ["N", "CA", "C", "O"]

CONFIDENCE_KEYS = [
    "confidence_score",
    "ptm",
    "iptm",
    "protein_iptm",
    "complex_plddt",
    "complex_iplddt",
    "complex_pde",
    "complex_ipde",
]


# ---------------------------------------------------------------------------
# CIF parsing (generic — reads column definitions from header)
# ---------------------------------------------------------------------------

def parse_cif_atoms(cif_path: str) -> list[dict]:
    """Parse CIF file, returning atom records with chain/atom/coords.

    Reads _atom_site. column definitions from the header to handle different
    CIF column orderings (BoltzGen backbone vs Boltz-2 output).
    """
    col_names = []
    in_atom_site_loop = False
    atoms = []

    with open(cif_path) as f:
        for line in f:
            stripped = line.strip()
            if stripped == "loop_":
                in_atom_site_loop = False
                col_names = []
                continue
            if stripped.startswith("_atom_site."):
                in_atom_site_loop = True
                col_names.append(stripped)
                continue
            if in_atom_site_loop and col_names and stripped.startswith("ATOM"):
                parts = stripped.split()
                if len(parts) < len(col_names):
                    continue
                rec = {}
                for i, col in enumerate(col_names):
                    rec[col] = parts[i]
                atoms.append({
                    "chain": rec.get("_atom_site.label_asym_id", ""),
                    "atom_name": rec.get("_atom_site.label_atom_id", ""),
                    "seq_id": int(rec.get("_atom_site.label_seq_id",
                                          rec.get("_atom_site.auth_seq_id", 0))),
                    "x": float(rec.get("_atom_site.Cartn_x", 0)),
                    "y": float(rec.get("_atom_site.Cartn_y", 0)),
                    "z": float(rec.get("_atom_site.Cartn_z", 0)),
                })
            elif (in_atom_site_loop and col_names
                  and not stripped.startswith("ATOM")
                  and not stripped.startswith("HETATM")):
                if stripped.startswith("#") or stripped.startswith("_") or stripped == "loop_":
                    in_atom_site_loop = False

    return atoms


def get_chain_coords(atoms: list[dict], chain: str,
                     atom_names: list[str]) -> np.ndarray | None:
    """Extract coordinates for specified atoms from a chain, ordered by residue.

    Returns array of shape (n_residues, len(atom_names), 3) or None if missing.
    """
    by_residue = defaultdict(dict)
    for a in atoms:
        if a["chain"] == chain and a["atom_name"] in atom_names:
            by_residue[a["seq_id"]][a["atom_name"]] = [a["x"], a["y"], a["z"]]

    if not by_residue:
        return None

    coords = []
    for seq_id in sorted(by_residue):
        res_coords = []
        for aname in atom_names:
            if aname not in by_residue[seq_id]:
                return None  # missing atom
            res_coords.append(by_residue[seq_id][aname])
        coords.append(res_coords)

    return np.array(coords, dtype=np.float64)


def parse_nc_distance(atoms: list[dict], chain: str) -> float:
    """Compute Euclidean distance between first and last CA atoms of a chain."""
    ca_coords = get_chain_coords(atoms, chain, ["CA"])
    if ca_coords is None or len(ca_coords) < 2:
        return float("nan")
    first = ca_coords[0, 0]
    last = ca_coords[-1, 0]
    return float(np.sqrt(((first - last) ** 2).sum()))


# ---------------------------------------------------------------------------
# Kabsch superimposition and RMSD
# ---------------------------------------------------------------------------

def superimpose_coords(moving: np.ndarray, reference: np.ndarray) -> SVDSuperimposer:
    """Superimpose moving onto reference using BioPython SVDSuperimposer.

    Both arrays are (N, 3). Returns the fitted SVDSuperimposer instance
    (call .get_rotran() for rotation/translation, .get_rms() for RMSD).
    """
    sup = SVDSuperimposer()
    sup.set(reference, moving)
    sup.run()
    return sup


def apply_transform(coords: np.ndarray, sup: SVDSuperimposer) -> np.ndarray:
    """Apply rotation/translation from a fitted SVDSuperimposer to coords (N,3)."""
    rot, tran = sup.get_rotran()
    return np.dot(coords, rot) + tran


def compute_complex_rmsd(bb_atoms: list[dict], ref_atoms: list[dict],
                         bb_target_chain: str, bb_binder_chain: str,
                         ref_target_chain: str, ref_binder_chain: str) -> float:
    """Superimpose on target chains (CA), then compute CA RMSD on binder."""
    bb_target = get_chain_coords(bb_atoms, bb_target_chain, ["CA"])
    ref_target = get_chain_coords(ref_atoms, ref_target_chain, ["CA"])
    bb_binder = get_chain_coords(bb_atoms, bb_binder_chain, ["CA"])
    ref_binder = get_chain_coords(ref_atoms, ref_binder_chain, ["CA"])

    if any(c is None for c in [bb_target, ref_target, bb_binder, ref_binder]):
        return float("nan")

    bb_t = bb_target.reshape(-1, 3)
    ref_t = ref_target.reshape(-1, 3)
    if bb_t.shape[0] != ref_t.shape[0]:
        return float("nan")

    sup = superimpose_coords(bb_t, ref_t)

    bb_b = bb_binder.reshape(-1, 3)
    ref_b = ref_binder.reshape(-1, 3)
    if bb_b.shape[0] != ref_b.shape[0]:
        return float("nan")

    aligned_binder = apply_transform(bb_b, sup)
    diff = aligned_binder - ref_b
    return float(np.sqrt((diff ** 2).sum(axis=1).mean()))


def compute_internal_rmsd(bb_atoms: list[dict], ref_atoms: list[dict],
                          bb_binder_chain: str,
                          ref_binder_chain: str) -> float:
    """Superimpose binder chains (CA), then compute backbone (N,CA,C,O) RMSD."""
    bb_binder_ca = get_chain_coords(bb_atoms, bb_binder_chain, ["CA"])
    ref_binder_ca = get_chain_coords(ref_atoms, ref_binder_chain, ["CA"])

    if bb_binder_ca is None or ref_binder_ca is None:
        return float("nan")

    bb_ca = bb_binder_ca.reshape(-1, 3)
    ref_ca = ref_binder_ca.reshape(-1, 3)
    if bb_ca.shape[0] != ref_ca.shape[0]:
        return float("nan")

    sup = superimpose_coords(bb_ca, ref_ca)

    bb_bb = get_chain_coords(bb_atoms, bb_binder_chain, BACKBONE_ATOMS)
    ref_bb = get_chain_coords(ref_atoms, ref_binder_chain, BACKBONE_ATOMS)

    if bb_bb is None or ref_bb is None:
        return float("nan")

    bb_flat = bb_bb.reshape(-1, 3)
    ref_flat = ref_bb.reshape(-1, 3)
    if bb_flat.shape[0] != ref_flat.shape[0]:
        return float("nan")

    aligned = apply_transform(bb_flat, sup)
    diff = aligned - ref_flat
    return float(np.sqrt((diff ** 2).sum(axis=1).mean()))


# ---------------------------------------------------------------------------
# Confidence metric extraction
# ---------------------------------------------------------------------------

def extract_chain_ptms(data: dict) -> dict:
    """Extract per-chain pTM and binder->target ipTM from chains_ptm/pair_chains_iptm."""
    result = {}
    chains_ptm = data.get("chains_ptm", {})
    pair_iptm = data.get("pair_chains_iptm", {})

    # In Boltz-2 output: chain 0 = target (A), chain 1 = binder (B)
    result["target_ptm"] = chains_ptm.get("0", float("nan"))
    result["binder_ptm"] = chains_ptm.get("1", float("nan"))

    if "1" in pair_iptm and "0" in pair_iptm["1"]:
        result["binder_to_target_iptm"] = pair_iptm["1"]["0"]
    else:
        result["binder_to_target_iptm"] = float("nan")

    return result


def parse_design_id(design_id: str, n_backbone_parts: int) -> dict:
    """Parse design_id into backbone_id, mpnn_method, seq_idx.

    n_backbone_parts controls how many underscore-separated parts form the
    backbone_id:
      - 1: cyc0000_enhmpnn_00 -> backbone_id=cyc0000
      - 2: loop55_00562_enhmpnn_00 -> backbone_id=loop55_00562
    """
    parts = design_id.split("_")
    if len(parts) >= n_backbone_parts + 2:
        backbone_id = "_".join(parts[:n_backbone_parts])
        mpnn_method = parts[n_backbone_parts]
        seq_idx = parts[n_backbone_parts + 1]
    else:
        backbone_id = design_id
        mpnn_method = "unknown"
        seq_idx = "00"

    return {"backbone_id": backbone_id, "mpnn_method": mpnn_method, "seq_idx": seq_idx}


# ---------------------------------------------------------------------------
# Scaffold file discovery
# ---------------------------------------------------------------------------

def build_scaffold_map(scaffolds_dir: Path, prefix: str,
                       design_dirs: list[Path],
                       n_backbone_parts: int) -> dict[str, Path]:
    """Build mapping from backbone_id to scaffold CIF path.

    If prefix is provided, uses: <prefix><number>.cif
    Otherwise, scans the scaffold directory and tries to match by backbone number.
    """
    backbone_ids = set()
    for ddir in design_dirs:
        parsed = parse_design_id(ddir.name, n_backbone_parts)
        backbone_ids.add(parsed["backbone_id"])

    scaffold_map = {}

    if prefix:
        # Map backbone_id -> scaffold file using prefix + number
        for bb_id in backbone_ids:
            parts = bb_id.split("_")
            number = parts[-1]  # last part is always the numeric ID
            cif_path = scaffolds_dir / f"{prefix}{number}.cif"
            if cif_path.exists():
                scaffold_map[bb_id] = cif_path
    else:
        # Auto-discover: scan all CIF files and match by number suffix
        all_cifs = {p.stem: p for p in scaffolds_dir.glob("*.cif")}
        for bb_id in backbone_ids:
            parts = bb_id.split("_")
            number = parts[-1]
            # Try exact name match first
            if bb_id in all_cifs:
                scaffold_map[bb_id] = all_cifs[bb_id]
                continue
            # Try batch-prefixed match: loop80_b1_00115 -> batch1_design_00115
            batch_match = re.search(r"_b(\d+)_(\d{5})$", bb_id)
            if batch_match:
                batch_num = batch_match.group(1)
                design_num = batch_match.group(2)
                batch_stem = f"batch{batch_num}_design_{design_num}"
                if batch_stem in all_cifs:
                    scaffold_map[bb_id] = all_cifs[batch_stem]
                    continue
            # Try matching by trailing number (fallback)
            for stem, path in all_cifs.items():
                if stem.endswith(number):
                    scaffold_map[bb_id] = path
                    break

    return scaffold_map


# ---------------------------------------------------------------------------
# Per-design processing
# ---------------------------------------------------------------------------

def process_design(design_dir: Path, n_models: int, n_backbone_parts: int,
                   ref_binder_chain: str,
                   bb_atoms: list[dict] | None = None,
                   bb_target_chain: str = "B", bb_binder_chain: str = "A",
                   ref_target_chain: str = "A") -> dict | None:
    """Process one design directory: extract metrics from N models, return median."""
    design_id = design_dir.name
    parsed = parse_design_id(design_id, n_backbone_parts)

    model_metrics = []
    for model_idx in range(n_models):
        json_path = design_dir / f"confidence_{design_id}_model_{model_idx}.json"
        cif_path = design_dir / f"{design_id}_model_{model_idx}.cif"

        if not json_path.exists():
            continue

        try:
            with open(json_path) as f:
                data = json.load(f)
        except (json.JSONDecodeError, OSError):
            continue

        row = {k: data.get(k, float("nan")) for k in CONFIDENCE_KEYS}
        row.update(extract_chain_ptms(data))

        if cif_path.exists():
            ref_atoms = parse_cif_atoms(str(cif_path))
            row["nc_distance"] = parse_nc_distance(ref_atoms, ref_binder_chain)
            if bb_atoms is not None:
                try:
                    row["complex_rmsd"] = compute_complex_rmsd(
                        bb_atoms, ref_atoms,
                        bb_target_chain, bb_binder_chain,
                        ref_target_chain, ref_binder_chain)
                    row["internal_rmsd"] = compute_internal_rmsd(
                        bb_atoms, ref_atoms,
                        bb_binder_chain, ref_binder_chain)
                except Exception:
                    row["complex_rmsd"] = float("nan")
                    row["internal_rmsd"] = float("nan")
            else:
                row["complex_rmsd"] = float("nan")
                row["internal_rmsd"] = float("nan")
        else:
            row["nc_distance"] = float("nan")
            row["complex_rmsd"] = float("nan")
            row["internal_rmsd"] = float("nan")

        model_metrics.append(row)

    if not model_metrics:
        return None

    # Compute median across models
    median_row = {
        "design_id": design_id,
        "backbone_id": parsed["backbone_id"],
        "mpnn_method": parsed["mpnn_method"],
        "seq_idx": parsed["seq_idx"],
        "n_models": len(model_metrics),
    }

    # Metrics that need max-across-samples (structural robustness)
    max_keys = {"complex_rmsd", "internal_rmsd", "nc_distance"}

    for key in model_metrics[0]:
        vals = [m[key] for m in model_metrics
                if not (isinstance(m[key], float) and math.isnan(m[key]))]
        if vals:
            vals.sort()
            n = len(vals)
            median_val = vals[n // 2] if n % 2 == 1 else (vals[n // 2 - 1] + vals[n // 2]) / 2
            median_row[key] = median_val
            # Also store max for structural metrics
            if key in max_keys:
                median_row[f"{key}_max"] = max(vals)
        else:
            median_row[key] = float("nan")
            if key in max_keys:
                median_row[f"{key}_max"] = float("nan")

    return median_row


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Extract Boltz-2 confidence metrics, N-C distances, and RMSD")
    parser.add_argument("--predictions-dir", type=Path, required=True,
                        help="Directory containing per-design prediction subdirectories")
    parser.add_argument("--output", type=Path, required=True,
                        help="Output CSV path")
    parser.add_argument("--scaffolds-dir", type=Path, default=None,
                        help="Directory containing source backbone CIF files (for RMSD)")
    parser.add_argument("--scaffold-prefix", type=str, default="",
                        help="Filename prefix for scaffold CIFs (e.g. 'design_def_loop_defined_55aa_')")
    parser.add_argument("--bb-binder-chain", default="A",
                        help="Binder chain ID in backbone CIF (default: A)")
    parser.add_argument("--bb-target-chain", default="B",
                        help="Target chain ID in backbone CIF (default: B)")
    parser.add_argument("--ref-binder-chain", default="B",
                        help="Binder chain ID in refolded CIF (default: B)")
    parser.add_argument("--ref-target-chain", default="A",
                        help="Target chain ID in refolded CIF (default: A)")
    parser.add_argument("--n-models", type=int, default=3,
                        help="Number of diffusion samples per design (default: 3)")
    parser.add_argument("--design-id-parts", type=int, default=2,
                        help="Number of underscore-separated parts in backbone_id "
                             "(1 for cyc0000, 2 for loop55_00562; default: 2)")
    args = parser.parse_args()

    if not args.predictions_dir.exists():
        print(f"ERROR: {args.predictions_dir} not found")
        sys.exit(1)

    design_dirs = sorted([d for d in args.predictions_dir.iterdir() if d.is_dir()])
    print(f"Found {len(design_dirs)} design directories in {args.predictions_dir}")

    # Pre-parse backbone CIFs (one per backbone_id, shared across ~30 designs)
    backbone_cache: dict[str, list[dict] | None] = {}
    if args.scaffolds_dir and args.scaffolds_dir.exists():
        scaffold_map = build_scaffold_map(
            args.scaffolds_dir, args.scaffold_prefix,
            design_dirs, args.design_id_parts)
        print(f"Loading {len(scaffold_map)} backbone scaffolds from {args.scaffolds_dir}")
        for bb_id, cif_path in sorted(scaffold_map.items()):
            try:
                backbone_cache[bb_id] = parse_cif_atoms(str(cif_path))
            except Exception:
                backbone_cache[bb_id] = None
        n_loaded = sum(1 for v in backbone_cache.values() if v is not None)
        print(f"  Loaded {n_loaded}/{len(scaffold_map)} backbone CIFs")
    elif args.scaffolds_dir:
        print(f"WARNING: {args.scaffolds_dir} not found, skipping RMSD calculation")

    results = []
    n_errors = 0
    for i, ddir in enumerate(design_dirs):
        if (i + 1) % 1000 == 0 or i == 0:
            print(f"  Processing {i + 1}/{len(design_dirs)}: {ddir.name}")

        parsed = parse_design_id(ddir.name, args.design_id_parts)
        bb_atoms = backbone_cache.get(parsed["backbone_id"])
        row = process_design(
            ddir, args.n_models, args.design_id_parts,
            args.ref_binder_chain,
            bb_atoms=bb_atoms,
            bb_target_chain=args.bb_target_chain,
            bb_binder_chain=args.bb_binder_chain,
            ref_target_chain=args.ref_target_chain)
        if row is not None:
            results.append(row)
        else:
            n_errors += 1

    df = pd.DataFrame(results)
    df.to_csv(args.output, index=False)

    print(f"\nDone! {len(df)} designs extracted ({n_errors} errors)")
    print(f"Saved to {args.output}")
    print(f"\nMetric summary:")
    for col in ["iptm", "confidence_score", "complex_plddt", "nc_distance",
                 "complex_rmsd", "internal_rmsd"]:
        if col in df.columns:
            valid = df[col].dropna()
            if len(valid) > 0:
                print(f"  {col}: mean={valid.mean():.3f}, median={valid.median():.3f}, "
                      f"min={valid.min():.3f}, max={valid.max():.3f}")


if __name__ == "__main__":
    main()
