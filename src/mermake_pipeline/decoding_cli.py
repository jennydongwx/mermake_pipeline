"""Command-line entry point for configured drift computation and decoding."""
from __future__ import annotations

import argparse
from dataclasses import replace
from pathlib import Path

from .decoding_run import load_run_config, run_decoding


def main() -> int:
    parser = argparse.ArgumentParser(description="Compute drift and decode MERFISH FOVs")
    parser.add_argument("config", help="Path to a decoding TOML configuration")
    parser.add_argument("--gene-set", help="Run only the named gene-set block")
    parser.add_argument("--fov", help="Run only this FOV")
    parser.add_argument("--iset", type=int, help="Tissue-set number for --fov")
    parser.add_argument("--fitting-folder", type=Path, help="Override the fitted-input folder")
    parser.add_argument("--output-folder", type=Path, help="Override the decoding-output folder")
    parser.add_argument(
        "--check-config",
        action="store_true",
        help="Validate and summarize configuration without reading fitted data",
    )
    args = parser.parse_args()
    config = load_run_config(args.config)
    if args.gene_set:
        selected = tuple(item for item in config.gene_sets if item.name == args.gene_set)
        if not selected:
            parser.error(f"gene set {args.gene_set!r} is not present in {args.config}")
        config = replace(config, gene_sets=selected)
    if args.fitting_folder or args.output_folder:
        config = replace(config, gene_sets=tuple(
            replace(
                item,
                fitting_folder=args.fitting_folder or item.fitting_folder,
                output_folder=args.output_folder or item.output_folder,
            )
            for item in config.gene_sets
        ))
    if args.fov:
        if args.iset is None:
            parser.error("--iset is required with --fov")
        config = replace(
            config,
            isets=(args.iset,),
            fovs_by_iset={args.iset: (args.fov,)},
            fov_source_template=None,
            execution=replace(
                config.execution,
                calibration_iset=args.iset,
                calibration_fov=args.fov,
                n_jobs=1,
            ),
        )
    task_count = sum(len(fovs) for fovs in config.fovs_by_iset.values())
    print(f"gene sets: {', '.join(item.name for item in config.gene_sets)}")
    print(f"tissue sets: {', '.join('set' + str(value) for value in config.isets)}")
    if config.fov_source_template:
        print(f"FOV discovery at execution: {config.fov_source_template}")
    else:
        print(f"FOV tasks per gene set: {task_count}")
    print(f"parallel jobs: {config.execution.n_jobs} ({config.execution.backend})")
    print(f"recompute medH: {config.execution.recompute_medh}")
    if args.check_config:
        return 0
    for result in run_decoding(config):
        print(result)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
