"""Run ipSAE on top Campaign 5 designs by median ipTM.

Adapted from Campaign4_Cyclic/scripts/run_ipsae.py.
Selects top N designs, runs ipSAE on all 3 Boltz-2 models per design,
takes median, and saves results.

Usage:
    python run_ipsae.py --length-dir Length_50 [--top N]
"""

import argparse
import csv
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

CAMPAIGN_DIR = Path(__file__).resolve().parent.parent
IPSAE_SCRIPT = str(Path.home() / "Repos" / "IPSAE" / "ipsae.py")

TOP_N = 1000
NUM_MODELS = 3
PAE_CUTOFF = 10
DIST_CUTOFF = 10

IPSAE_METRICS = ["ipSAE", "ipSAE_d0chn", "ipSAE_d0dom", "ipTM_af", "ipTM_d0chn",
                 "pDockQ", "pDockQ2", "LIS"]


def parse_ipsae_output(txt_path: Path) -> dict | None:
    """Parse ipSAE output file and return the 'max' row as a dict."""
    with open(txt_path) as f:
        lines = f.readlines()
    if len(lines) < 3:
        return None
    header = None
    header_idx = None
    for i, line in enumerate(lines):
        stripped = line.strip()
        if stripped.startswith("Chn1"):
            header = stripped.split()
            header_idx = i
            break
    if header is None:
        return None
    for line in lines[header_idx + 1:]:
        parts = line.strip().split()
        if len(parts) != len(header):
            continue
        row = dict(zip(header, parts))
        if row.get("Type") == "max":
            return {k: float(row[k]) for k in IPSAE_METRICS if k in row}
    return None


def run_ipsae_single(design_id: str, model_idx: int,
                     refolding_dir: Path) -> dict | None:
    """Run ipSAE on a single model, return metrics dict or None."""
    ddir = refolding_dir / design_id
    pae_file = ddir / f"pae_{design_id}_model_{model_idx}.npz"
    cif_file = ddir / f"{design_id}_model_{model_idx}.cif"

    if not pae_file.exists() or not cif_file.exists():
        return None

    try:
        subprocess.run(
            [sys.executable, IPSAE_SCRIPT, str(pae_file), str(cif_file),
             str(PAE_CUTOFF), str(DIST_CUTOFF)],
            capture_output=True, text=True, timeout=60,
        )
    except subprocess.TimeoutExpired:
        return None

    output_file = ddir / f"{design_id}_model_{model_idx}_{PAE_CUTOFF}_{DIST_CUTOFF}.txt"
    if not output_file.exists():
        return None

    return parse_ipsae_output(output_file)


def run_ipsae_all_models(design_id: str,
                         refolding_dir: Path) -> tuple[dict, list[dict]]:
    """Run ipSAE on all 3 models for a design, return median metrics and per-model results."""
    per_model = []
    for model_idx in range(NUM_MODELS):
        result = run_ipsae_single(design_id, model_idx, refolding_dir)
        per_model.append(result)

    valid = [r for r in per_model if r is not None]
    if not valid:
        return {k: float("nan") for k in IPSAE_METRICS}, per_model

    median_metrics = {}
    for key in IPSAE_METRICS:
        vals = [r[key] for r in valid if key in r and not np.isnan(r[key])]
        median_metrics[key] = float(np.median(vals)) if vals else float("nan")

    return median_metrics, per_model


def main():
    parser = argparse.ArgumentParser(description="Run ipSAE on top Campaign 5 designs")
    parser.add_argument("--length-dir", type=Path, required=True,
                        help="Length directory (e.g. Length_50, Length_55)")
    parser.add_argument("--top", type=int, default=TOP_N, help=f"Number of top designs (default {TOP_N})")
    args = parser.parse_args()
    top_n = args.top

    length_dir = args.length_dir.resolve()
    refolding_dir = length_dir / "boltz_outputs" / "boltz_results_boltz_inputs" / "predictions"
    conf_metrics_csv = length_dir / "all_confidence_metrics.csv"

    if not Path(IPSAE_SCRIPT).exists():
        print(f"ERROR: ipSAE script not found at {IPSAE_SCRIPT}")
        sys.exit(1)

    if not conf_metrics_csv.exists():
        print(f"ERROR: {conf_metrics_csv} not found. Run extract_all_metrics.py first.")
        sys.exit(1)

    df = pd.read_csv(conf_metrics_csv)
    df["iptm"] = pd.to_numeric(df["iptm"], errors="coerce")
    df = df.sort_values("iptm", ascending=False).head(top_n)
    design_ids = df["design_id"].tolist()

    print(f"Running ipSAE on top {len(design_ids)} designs x {NUM_MODELS} models")
    print(f"ipTM range: {df['iptm'].min():.3f} - {df['iptm'].max():.3f}")
    print(f"ipSAE script: {IPSAE_SCRIPT}")

    results = []
    scored = 0
    failed = 0
    t0 = time.time()

    for i, design_id in enumerate(design_ids):
        median_metrics, per_model = run_ipsae_all_models(design_id, refolding_dir)

        row = {"design_id": design_id}
        design_row = df[df["design_id"] == design_id].iloc[0]
        row["backbone_id"] = design_row.get("backbone_id", "")
        row["mpnn_method"] = design_row.get("mpnn_method", "")
        row["seq_idx"] = design_row.get("seq_idx", "")

        row.update(median_metrics)

        for mi in range(NUM_MODELS):
            if per_model[mi] is not None and "ipSAE" in per_model[mi]:
                row[f"ipSAE_model_{mi}"] = per_model[mi]["ipSAE"]
            else:
                row[f"ipSAE_model_{mi}"] = ""

        results.append(row)

        if not np.isnan(median_metrics.get("ipSAE", float("nan"))):
            scored += 1
        else:
            failed += 1

        if (i + 1) % 100 == 0:
            elapsed = time.time() - t0
            rate = (i + 1) / elapsed
            eta = (len(design_ids) - i - 1) / rate
            print(f"  {i+1}/{len(design_ids)} ({elapsed:.0f}s, {rate:.1f}/s, "
                  f"ETA {eta:.0f}s, scored={scored}, failed={failed})")

    elapsed = time.time() - t0
    print(f"\nDone: {scored} scored, {failed} failed in {elapsed:.0f}s")

    # Save top_candidates_ipsae.csv
    results_sorted = sorted(results, key=lambda r: r.get("ipSAE", 0)
                            if not np.isnan(r.get("ipSAE", float("nan"))) else 0,
                            reverse=True)
    top_path = length_dir / "top_candidates_ipsae.csv"
    if results_sorted:
        fieldnames = list(results_sorted[0].keys())
        with open(top_path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames)
            w.writeheader()
            w.writerows(results_sorted)
    print(f"Saved {len(results_sorted)} rows to {top_path}")

    # Save ipsae_results.csv (for merge into all_metrics)
    ipsae_path = length_dir / "ipsae_results.csv"
    clean_fields = ["design_id", "backbone_id", "mpnn_method", "seq_idx"] + IPSAE_METRICS
    with open(ipsae_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=clean_fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(results)
    print(f"Saved {len(results)} rows to {ipsae_path}")

    # Summary
    ipsae_vals = [r["ipSAE"] for r in results if not np.isnan(r.get("ipSAE", float("nan")))]
    if ipsae_vals:
        arr = np.array(ipsae_vals)
        print(f"\nipSAE summary (n={len(arr)}):")
        print(f"  Mean:   {np.mean(arr):.3f}")
        print(f"  Median: {np.median(arr):.3f}")
        print(f"  >= 0.7: {int(np.sum(arr >= 0.7))}")
        print(f"  < 0.1:  {int(np.sum(arr < 0.1))}")


if __name__ == "__main__":
    main()
