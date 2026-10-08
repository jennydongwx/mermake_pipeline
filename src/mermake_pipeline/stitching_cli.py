"""Windows command-line entry point for Module 4 stitching."""
from __future__ import annotations

import argparse
from pathlib import Path

from .stitching_run import (
    load_stitching_config,
    run_stitching,
    with_stitching_overrides,
)


def main() -> int:
    parser = argparse.ArgumentParser(description="Stitch per-FOV segmentation masks")
    parser.add_argument("config", type=Path)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--segmentation-file", action="append", type=Path)
    inputs.add_argument("--segmentation-manifest", type=Path)
    parser.add_argument("--segmentation-folder", type=Path)
    parser.add_argument("--fitting-folder", type=Path)
    parser.add_argument("--output-file", type=Path)
    parser.add_argument("--check-config", action="store_true")
    args = parser.parse_args()
    config = with_stitching_overrides(
        load_stitching_config(args.config),
        segmentation_folder=args.segmentation_folder,
        fitting_folder=args.fitting_folder,
        output_file=args.output_file,
    )
    segmentation_files = args.segmentation_file or [
        Path(line.strip())
        for line in args.segmentation_manifest.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    print(f"set: {config.set_name}")
    print(f"segmentation files: {len(segmentation_files)}")
    print(f"output: {config.output_file}")
    if args.check_config:
        return 0
    result = run_stitching(config, segmentation_files)
    print(result["save_file"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
