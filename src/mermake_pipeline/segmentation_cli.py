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
    select_fovs,
    with_overrides,
    write_approval,
)
from .spatial_helpers import fov_set_number


def main() -> int:
    parser = argparse.ArgumentParser(description="Calibrate or run Cellpose segmentation")
    parser.add_argument("config", type=Path)
    parser.add_argument("command", choices=("calibrate", "segment"))
    parser.add_argument(
        "--fov",
        action="append",
        help="FOV to segment by full name; repeat for several. Without --fov, "
             "segment runs the FOVs selected in the TOML [run] section (default: all)",
    )
    parser.add_argument(
        "--iset", type=int, nargs="+",
        help="Tissue set(s) to segment, e.g. --iset 1 2 (overrides run.isets)",
    )
    parser.add_argument(
        "--fovs",
        help='FOVs to segment in each set: "all", or ranges/numbers like "64:120,130" '
             "(overrides run.fovs)",
    )
    parser.add_argument(
        "--list", action="store_true",
        help="Print the FOVs that segment would run, then exit",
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
        if args.fov and (args.iset or args.fovs):
            parser.error("use either --fov names or --iset/--fovs, not both")
        if args.fov:
            fovs = list(args.fov)
        else:
            fovs = select_fovs(config, isets=args.iset, fovs=args.fovs)
        per_set: dict = {}
        for fov in fovs:
            per_set[fov_set_number(fov)] = per_set.get(fov_set_number(fov), 0) + 1
        print(f"FOVs selected: {len(fovs)} ("
              + ", ".join(f"set{iset}: {n}" for iset, n in sorted(per_set.items())) + ")")
        if args.list:
            for fov in fovs:
                print(fov)
            return 0
        if not calibration_is_current(config, respect_force=False):
            parser.error("segmentation calibration is missing, stale, or forced")
        outputs = run_segmentations(config, fovs, redo=args.force)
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

