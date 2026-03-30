"""FilterPipeline — run all filters on a directory of CIFs and aggregate results."""

import csv
import multiprocessing as mp
import os
import sys
import time
from functools import partial
from pathlib import Path

import pandas as pd

from .base import BaseFilter, FilterResult


def _worker_init(scripts_dir: str, filter_configs: list[tuple[str, dict]]):
    """Initialize filters in each worker process."""
    import sys
    import importlib
    # Ensure the scripts directory is on the path so 'filters' package resolves
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    global _worker_filters
    _worker_filters = []
    class_map = {
        "TerminalLoopFilter": "filters.terminal_ss",
        "OrientationFilter": "filters.orientation",
        "SolventExposureFilter": "filters.sasa",
    }
    for class_name, kwargs in filter_configs:
        mod = importlib.import_module(class_map[class_name])
        cls = getattr(mod, class_name)
        _worker_filters.append(cls(**kwargs))


def _worker_run(cif_path: Path) -> dict:
    """Run all filters on one CIF (executed in worker process)."""
    row: dict = {"file": cif_path.name}
    all_passed = True
    for filt in _worker_filters:
        result = filt.run(cif_path)
        prefix = filt.name
        row[f"{prefix}_pass"] = result.passed
        row[f"{prefix}_details"] = result.details
        for k, v in result.metrics.items():
            row[f"{prefix}_{k}"] = v
        if not result.passed:
            all_passed = False
    row["all_pass"] = all_passed
    return row


class FilterPipeline:
    """Run a list of filters on all CIF files in a directory.

    Args:
        filters: List of BaseFilter instances to apply.
        n_workers: Number of parallel workers (default: CPU count).
    """

    def __init__(self, filters: list[BaseFilter], n_workers: int | None = None):
        self.filters = filters
        self.n_workers = n_workers or os.cpu_count() or 1

    def _get_filter_configs(self) -> list[tuple[str, dict]]:
        """Serialize filter configs so they can be sent to worker processes."""
        from .terminal_ss import TerminalLoopFilter
        from .orientation import OrientationFilter
        from .sasa import SolventExposureFilter

        configs = []
        for filt in self.filters:
            if isinstance(filt, TerminalLoopFilter):
                configs.append(("TerminalLoopFilter", {
                    "binder_chain": filt.binder_chain,
                    "n_terminal": filt.n_terminal,
                    "min_coil_count": filt.min_coil_count,
                }))
            elif isinstance(filt, OrientationFilter):
                configs.append(("OrientationFilter", {
                    "binder_chain": filt.binder_chain,
                    "target_chain": filt.target_chain,
                    "binding_residues": filt.binding_residues,
                    "n_terminal": filt.n_terminal,
                    "ray_radius": filt.ray_radius,
                    "min_distance": filt.min_distance,
                }))
            elif isinstance(filt, SolventExposureFilter):
                configs.append(("SolventExposureFilter", {
                    "binder_chain": filt.binder_chain,
                    "n_terminal_loop": filt.n_terminal_loop,
                    "rsasa_threshold": filt.rsasa_threshold,
                    "min_exposed_count": filt.min_exposed_count,
                }))
        return configs

    def run_single(self, cif_path: Path) -> dict:
        """Run all filters on one CIF and return a flat dict of results."""
        row: dict = {"file": cif_path.name}

        all_passed = True
        for filt in self.filters:
            result = filt.run(cif_path)
            prefix = filt.name
            row[f"{prefix}_pass"] = result.passed
            row[f"{prefix}_details"] = result.details
            for k, v in result.metrics.items():
                row[f"{prefix}_{k}"] = v
            if not result.passed:
                all_passed = False

        row["all_pass"] = all_passed
        return row

    def run_directory(
        self,
        input_dir: Path,
        output_csv: Path | None = None,
        glob_pattern: str = "*.cif",
    ) -> pd.DataFrame:
        """Run all filters on every CIF in a directory using multiprocessing.

        Writes results incrementally to CSV so progress is not lost on
        interruption. Prints progress every 100 structures.

        Args:
            input_dir: Directory containing CIF files.
            output_csv: If provided, write results to this CSV path.
            glob_pattern: Glob pattern to match CIF files.

        Returns:
            DataFrame with one row per CIF and columns for each filter's
            pass/fail, metrics, and details.
        """
        cif_files = sorted(input_dir.glob(glob_pattern))
        if not cif_files:
            print(f"No CIF files found in {input_dir} matching '{glob_pattern}'")
            return pd.DataFrame()

        total = len(cif_files)
        print(f"Processing {total} structures with {self.n_workers} workers", flush=True)

        filter_configs = self._get_filter_configs()
        scripts_dir = str(Path(__file__).resolve().parent.parent)
        rows = []
        csv_writer = None
        csv_file = None
        header_written = False
        t0 = time.time()

        try:
            with mp.Pool(
                processes=self.n_workers,
                initializer=_worker_init,
                initargs=(scripts_dir, filter_configs),
            ) as pool:
                for i, row in enumerate(
                    pool.imap_unordered(_worker_run, cif_files, chunksize=64)
                ):
                    rows.append(row)

                    # Incremental CSV write
                    if output_csv is not None:
                        if not header_written:
                            output_csv.parent.mkdir(parents=True, exist_ok=True)
                            csv_file = open(output_csv, "w", newline="")
                            csv_writer = csv.DictWriter(csv_file, fieldnames=row.keys())
                            csv_writer.writeheader()
                            header_written = True
                        csv_writer.writerow(row)
                        csv_file.flush()

                    # Progress
                    count = i + 1
                    if count % 500 == 0 or count == total:
                        elapsed = time.time() - t0
                        rate = count / elapsed
                        eta = (total - count) / rate if rate > 0 else 0
                        n_pass = sum(1 for r in rows if r["all_pass"])
                        print(
                            f"  [{count:>6d}/{total}] "
                            f"{elapsed:.0f}s elapsed, {eta:.0f}s remaining, "
                            f"{rate:.1f} struct/s | "
                            f"{n_pass} passing all filters",
                            flush=True,
                        )
        finally:
            if csv_file is not None:
                csv_file.close()

        if output_csv is not None:
            print(f"\nResults written to {output_csv}")

        df = pd.DataFrame(rows)
        self._print_summary(df)
        return df

    def _print_summary(self, df: pd.DataFrame) -> None:
        """Print filter pass rates and overall statistics."""
        n = len(df)
        print(f"\n{'=' * 60}")
        print(f"Filter Summary — {n} structures")
        print(f"{'=' * 60}")

        for filt in self.filters:
            col = f"{filt.name}_pass"
            if col in df.columns:
                n_pass = df[col].sum()
                print(f"  {filt.name:20s}: {int(n_pass):4d} / {n} pass ({100 * n_pass / n:.1f}%)")

        if "all_pass" in df.columns:
            n_all = df["all_pass"].sum()
            print(f"  {'ALL FILTERS':20s}: {int(n_all):4d} / {n} pass ({100 * n_all / n:.1f}%)")

        print(f"{'=' * 60}")
