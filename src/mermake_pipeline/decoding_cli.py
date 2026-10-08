"""Command-line entry point for configured drift computation and decoding."""
from __future__ import annotations

import argparse

from .decoding_run import load_run_config, run_decoding


def main() -> int:
    parser = argparse.ArgumentParser(description="Compute drift and decode MERFISH FOVs")
    parser.add_argument("config", help="Path to a decoding TOML configuration")
    parser.add_argument(
        "--check-config",
        action="store_true",
        help="Validate and summarize configuration without reading fitted data",
    )
    args = parser.parse_args()
    config = load_run_config(args.config)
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
