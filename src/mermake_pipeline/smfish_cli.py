"""Command-line entry point for Module 2 in smFISH mode.

Same interface as ``decoding_cli`` (``--gene-set``, ``--fov``/``--iset``,
``--fitting-folder``, ``--output-folder``), plus explicit medH control so a
Snakemake run can calibrate once and then call FOVs in parallel jobs.
"""
from __future__ import annotations

import argparse
from dataclasses import replace
from pathlib import Path

from .smfish_run import calibrate_gene_set, load_smfish_config, run_smfish


def main() -> int:
    parser = argparse.ArgumentParser(description="smFISH spot calling (Module 2, smFISH mode)")
    parser.add_argument("config", help="Path to an smFISH TOML configuration")
    parser.add_argument("--gene-set", help="Run only the named gene-set block")
    parser.add_argument("--fov", help="Run only this FOV")
    parser.add_argument("--iset", type=int, help="Tissue-set number for --fov")
    parser.add_argument("--fitting-folder", type=Path, help="Override the fitted-input folder")
    parser.add_argument("--output-folder", type=Path, help="Override the output folder")
    parser.add_argument("--medh-file", type=Path, help="Override the gene set's medH file")
    medh = parser.add_mutually_exclusive_group()
    medh.add_argument("--calibrate-only", action="store_true",
                      help="Compute and save medH, then exit (forces recompute_medh)")
    medh.add_argument("--reuse-medh", action="store_true",
                      help="Require an existing medH file (forces recompute_medh = false)")
    parser.add_argument("--calibration-fov", action="append",
                        help="FOV pooled for medH (repeat; needs --iset); overrides the TOML")
    parser.add_argument("--check-config", action="store_true",
                        help="Validate configuration and codebooks without reading fits")
    args = parser.parse_args()

    config = load_smfish_config(args.config)
    if args.gene_set:
        selected = tuple(item for item in config.gene_sets if item.name == args.gene_set)
        if not selected:
            parser.error(f"gene set {args.gene_set!r} is not present in {args.config}")
        config = replace(config, gene_sets=selected)
    if args.fitting_folder or args.output_folder or args.medh_file:
        if args.medh_file and len(config.gene_sets) != 1:
            parser.error("--medh-file needs exactly one gene set (use --gene-set)")
        config = replace(config, gene_sets=tuple(
            replace(
                item,
                fitting_folder=args.fitting_folder or item.fitting_folder,
                output_folder=args.output_folder or item.output_folder,
                medh_file=args.medh_file or item.medh_file,
            )
            for item in config.gene_sets
        ))
    if args.fov:
        if args.iset is None:
            parser.error("--iset is required with --fov")
        config = replace(config, isets=(args.iset,), fovs_by_iset={args.iset: (args.fov,)},
                         fov_source_template=None,
                         execution=replace(config.execution, n_jobs=1))
    if args.calibration_fov:
        if args.iset is None:
            parser.error("--iset is required with --calibration-fov")
        config = replace(config, execution=replace(
            config.execution, calibration_iset=args.iset,
            calibration_fovs=tuple(args.calibration_fov)))
    if args.calibrate_only:
        config = replace(config, execution=replace(config.execution, recompute_medh=True))
    if args.reuse_medh:
        config = replace(config, execution=replace(config.execution, recompute_medh=False))

    print("mode: smFISH")
    print(f"gene sets: {', '.join(item.name for item in config.gene_sets)}")
    print(f"tissue sets: {', '.join('set' + str(v) for v in config.isets)}")
    if config.fov_source_template:
        print(f"FOV discovery at execution: {config.fov_source_template}")
    else:
        print(f"FOV tasks per gene set: {sum(len(f) for f in config.fovs_by_iset.values())}")
    print(f"recompute medH: {config.execution.recompute_medh}")
    if args.check_config:
        return 0
    if args.calibrate_only:
        for gene_set in config.gene_sets:
            calibrate_gene_set(config, gene_set)
            print(f"{gene_set.name}: medH -> {gene_set.medh_file}")
        return 0
    for result in run_smfish(config):
        print(result)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
