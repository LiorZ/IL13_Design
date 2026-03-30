#!/usr/bin/env python3
"""CLI entry point for backbone filtering pipeline.

Usage:
    python scripts/filter_backbones.py \
        --input-dir test_run_loop_defined/intermediate_designs \
        --output-csv test_filter_results.csv

All filter thresholds are configurable via command-line arguments.
"""

import argparse
import sys
from pathlib import Path

# Allow running from Campaign5_Cyclic_looped/ directory
sys.path.insert(0, str(Path(__file__).resolve().parent))

from filters import (
    FilterPipeline,
    OrientationFilter,
    SolventExposureFilter,
    TerminalLoopFilter,
)


def main():
    parser = argparse.ArgumentParser(
        description="Filter BoltzGen cyclic backbone designs.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--input-dir", type=Path, required=True,
        help="Directory containing CIF files to filter.",
    )
    parser.add_argument(
        "--output-csv", type=Path, required=True,
        help="Path for output CSV with filter results.",
    )
    parser.add_argument(
        "--glob-pattern", default="*.cif",
        help="Glob pattern to match CIF files.",
    )

    # Chain IDs
    parser.add_argument("--binder-chain", default="A", help="Binder chain ID in CIF.")
    parser.add_argument("--target-chain", default="B", help="Target chain ID in CIF.")

    # Filter 1: Terminal SS
    parser.add_argument(
        "--ss-n-terminal", type=int, default=4,
        help="Number of terminal residues to check for secondary structure.",
    )
    parser.add_argument(
        "--ss-min-coil", type=int, default=3,
        help="Minimum coil residues required at each terminus.",
    )

    # Filter 2: Orientation
    parser.add_argument(
        "--binding-residues", default="14,104,107",
        help="Comma-separated target binding hotspot residue numbers.",
    )
    parser.add_argument(
        "--ray-radius", type=float, default=8.0,
        help="CA→CB ray proximity threshold (A).",
    )
    parser.add_argument(
        "--min-distance", type=float, default=10.0,
        help="Minimum terminal-to-hotspot CA distance (A).",
    )
    parser.add_argument(
        "--orient-n-terminal", type=int, default=4,
        help="Number of terminal residues for distance check.",
    )

    # Filter 3: SASA
    parser.add_argument(
        "--rsasa-threshold", type=float, default=0.5,
        help="Minimum rSASA for a loop residue to count as exposed.",
    )
    parser.add_argument(
        "--sasa-n-loop", type=int, default=3,
        help="Number of loop residues to check at each terminus.",
    )
    parser.add_argument(
        "--sasa-min-exposed", type=int, default=2,
        help="Minimum exposed residues required at each terminus.",
    )

    # Parallelism
    parser.add_argument(
        "--workers", type=int, default=None,
        help="Number of parallel workers (default: auto-detect CPU count).",
    )

    args = parser.parse_args()
    binding_residues = [int(r.strip()) for r in args.binding_residues.split(",")]

    filters = [
        TerminalLoopFilter(
            binder_chain=args.binder_chain,
            n_terminal=args.ss_n_terminal,
            min_coil_count=args.ss_min_coil,
        ),
        OrientationFilter(
            binder_chain=args.binder_chain,
            target_chain=args.target_chain,
            binding_residues=binding_residues,
            n_terminal=args.orient_n_terminal,
            ray_radius=args.ray_radius,
            min_distance=args.min_distance,
        ),
        SolventExposureFilter(
            binder_chain=args.binder_chain,
            n_terminal_loop=args.sasa_n_loop,
            rsasa_threshold=args.rsasa_threshold,
            min_exposed_count=args.sasa_min_exposed,
        ),
    ]

    pipeline = FilterPipeline(filters, n_workers=args.workers)
    pipeline.run_directory(
        input_dir=args.input_dir,
        output_csv=args.output_csv,
        glob_pattern=args.glob_pattern,
    )


if __name__ == "__main__":
    main()
