"""Windows command-line entry point for Module 6 single-cell processing."""
from __future__ import annotations

import argparse
from pathlib import Path

from .single_cell import build_single_cell, load_single_cell_config, with_single_cell_overrides


def main() -> int:
    parser = argparse.ArgumentParser(description="Build a tissue-level AnnData object")
    parser.add_argument("config", type=Path)
    parser.add_argument("--stitched-file", type=Path)
    parser.add_argument("--assignment-folder", type=Path)
    parser.add_argument("--output-file", type=Path)
    parser.add_argument("--fov", action="append")
    parser.add_argument("--fov-manifest", type=Path)
    parser.add_argument("--check-config", action="store_true")
    args = parser.parse_args()
    fovs = args.fov
    if args.fov_manifest:
        if fovs:
            parser.error("use --fov or --fov-manifest, not both")
        fovs = [
            line.strip()
            for line in args.fov_manifest.read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]
    config = with_single_cell_overrides(
        load_single_cell_config(args.config),
        stitched_file=args.stitched_file,
        assignment_folder=args.assignment_folder,
        output_file=args.output_file,
        fovs=fovs,
    )
    print(f"FOVs: {len(config.fovs)}; panels: {[panel.name for panel in config.panels]}")
    print(f"stitched segmentation: {config.stitched_file}")
    print(f"output: {config.output_file}")
    if not args.check_config:
        build_single_cell(config)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
