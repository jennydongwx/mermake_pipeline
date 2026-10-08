"""Windows command-line entry point for Module 3 segmentation and calibration."""
from __future__ import annotations

import argparse
from pathlib import Path

from .segmentation_run import (
    calibration_is_current,
    load_segmentation_config,
    review_in_napari,
    run_segmentation,
    run_segmentations,
    with_overrides,
    write_approval,
)


def main() -> int:
    parser = argparse.ArgumentParser(description="Calibrate or run Cellpose segmentation")
    parser.add_argument("config", type=Path)
    parser.add_argument("command", choices=("calibrate", "segment"))
    parser.add_argument(
        "--fov",
        action="append",
        help="FOV to segment; repeat this option to reuse one Cellpose model",
    )
    parser.add_argument("--segmentation-folder", type=Path)
    parser.add_argument("--approval-file", type=Path)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--check-config", action="store_true")
    args = parser.parse_args()

    config = with_overrides(
        load_segmentation_config(args.config),
        segmentation_folder=args.segmentation_folder,
        approval_file=args.approval_file,
    )
    print(f"reference round: {config.reference_round}")
    print(f"calibration FOV: {config.calibration.fov}")
    print(f"segmentation folder: {config.paths.segmentation_folder}")
    if args.check_config:
        return 0

    if args.command == "segment":
        if not args.fov:
            parser.error("--fov is required for the segment command")
        if not calibration_is_current(config, respect_force=False):
            parser.error("segmentation calibration is missing, stale, or forced")
        outputs = run_segmentations(config, args.fov, redo=args.force)
        for output in outputs:
            print(output)
        return 0

    if calibration_is_current(config) and not args.force:
        print(f"calibration already approved: {config.calibration.approval_file}")
        config.calibration.approval_file.touch()
        return 0
    output = run_segmentation(config, config.calibration.fov, redo=True)
    review_in_napari(config, output)
    answer = input("Accept this segmentation for the run? [y/N]: ").strip().lower()
    if answer not in {"y", "yes"}:
        print("Segmentation was not approved. Adjust the TOML parameters and rerun calibration.")
        return 2
    print(f"approved: {write_approval(config, output)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

