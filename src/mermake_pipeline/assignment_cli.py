"""Windows command-line entry point for Module 5 assignment."""
from __future__ import annotations

import argparse
from pathlib import Path

from .assignment_run import load_assignment_config, run_assignment, with_assignment_overrides


def main() -> int:
    parser = argparse.ArgumentParser(description="Assign decoded molecules to stitched cells")
    parser.add_argument("config", type=Path)
    parser.add_argument("--stitched-file", type=Path)
    parser.add_argument("--decoded-folder", type=Path)
    parser.add_argument("--output-folder", type=Path)
    parser.add_argument("--fov", action="append")
    parser.add_argument("--fov-manifest", type=Path)
    parser.add_argument("--library-suffix")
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
    config = with_assignment_overrides(
        load_assignment_config(args.config),
        stitched_file=args.stitched_file,
        decoded_folder=args.decoded_folder,
        output_folder=args.output_folder,
        fovs=fovs,
        library_suffix=args.library_suffix,
    )
    print(f"FOVs: {len(config.fovs)}")
    print(f"stitched segmentation: {config.stitched_file}")
    print(f"decoded folder: {config.decoded_folder}")
    print(f"output folder: {config.output_folder}")
    if args.check_config:
        return 0
    for result in run_assignment(config):
        print(result["csv"])
        print(result["parquet"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
