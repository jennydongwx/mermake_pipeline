"""Command-line entry point for configured drift computation and decoding."""
from __future__ import annotations

import argparse
from dataclasses import replace
from pathlib import Path

from .decoding_run import (FAILED_FOVS_CSV, failed_results, gene_set_fovs, load_run_config,
                           resolve_hybe_rounds, run_decoding)


def main() -> int:
    parser = argparse.ArgumentParser(description="Compute drift and decode MERFISH FOVs")
    parser.add_argument("config", help="Path to a decoding TOML configuration")
    parser.add_argument("--gene-set", help="Run only the named gene-set block")
    parser.add_argument("--fov", help="Run only this FOV (with --iset)")
    parser.add_argument("--iset", type=int, nargs="+",
                        help="Tissue set(s) to decode, e.g. --iset 1 2 (one set with --fov)")
    parser.add_argument("--fovs",
                        help='FOVs to decode in each set: "all", or ranges/numbers like '
                             '"47:48,96" (found in each gene set\'s fitting folder)')
    parser.add_argument("--list", action="store_true",
                        help="Print each gene set's rounds and FOVs, then exit")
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
        if args.fovs:
            parser.error("use either --fov or --fovs, not both")
        if not args.iset or len(args.iset) != 1:
            parser.error("--fov needs exactly one --iset")
        iset = args.iset[0]
        config = replace(
            config,
            isets=(iset,),
            fovs_by_iset={iset: (args.fov,)},
            fov_source_template=None,
            fovs=None,
            execution=replace(
                config.execution,
                calibration_iset=iset,
                calibration_fov=args.fov,
                n_jobs=1,
            ),
        )
    elif args.fovs or args.iset:
        isets = tuple(args.iset) if args.iset else config.isets
        if args.fovs or config.fovs is not None:
            config = replace(config, isets=isets, fovs=args.fovs or config.fovs,
                             fov_source_template=None, fovs_by_iset={})
        else:  # [tissues] or XML template: keep its FOVs, restrict the sets
            missing = [i for i in isets if i not in config.isets]
            if missing:
                parser.error(f"set(s) {missing} are not in run.isets {list(config.isets)}")
            config = replace(config, isets=isets, fovs_by_iset={
                i: f for i, f in config.fovs_by_iset.items() if i in isets})
    print(f"gene sets: {', '.join(item.name for item in config.gene_sets)}")
    print(f"tissue sets: {', '.join('set' + str(value) for value in config.isets)}")
    if config.fov_source_template:
        print(f"FOV discovery at execution: {config.fov_source_template}")
    elif config.fovs is not None:
        print(f"FOVs: {config.fovs!r} of each gene set's fitted FOVs")
    else:
        task_count = sum(len(fovs) for fovs in config.fovs_by_iset.values())
        print(f"FOV tasks per gene set: {task_count}")
    if args.list:
        config = resolve_hybe_rounds(config)
        for gene_set in config.gene_sets:
            fovs = gene_set_fovs(config, gene_set)
            params = gene_set.decode or config.decode
            print(f"\n[{gene_set.name}] {len(gene_set.hybe_rounds)} rounds, "
                  f"intensity_threshold={params.intensity_threshold}, reference {gene_set.reference_round}")
            for tag in gene_set.hybe_rounds:
                print(f"  {tag}")
            for iset, names in fovs.items():
                print(f"  set{iset}: {len(names)} FOVs: {', '.join(names)}")
        return 0
    print(f"parallel jobs: {config.execution.n_jobs} ({config.execution.backend})")
    print(f"recompute medH: {config.execution.recompute_medh}")
    print(f"on error: {config.execution.on_error}")
    if args.check_config:
        return 0
    results = run_decoding(config)
    for result in results:
        print(result)
    failed = failed_results(results)
    if failed:
        folders = sorted({str(gene_set.output_folder / FAILED_FOVS_CSV) for gene_set in config.gene_sets})
        print(f"\n{len(failed)} of {len(results)} FOV tasks failed and were skipped; see "
              + ", ".join(folders))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
