"""Configuration and batch orchestration for Module 5 assignment."""
from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path
from typing import Optional

import numpy as np
from joblib import Parallel, delayed

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

from .assignment import process_single_fov


@dataclass(frozen=True)
class AssignmentConfig:
    source: Path
    stitched_file: Path
    decoded_folder: Path
    output_folder: Path
    fovs: tuple[str, ...]
    set_name: str
    library_suffix: str
    score_threshold: float
    minimum_cell_volume: int
    expansion: int
    redo: bool
    n_jobs: int
    backend: str
    verbose: int


def load_assignment_config(path: Path) -> AssignmentConfig:
    source = Path(path)
    raw = tomllib.loads(source.read_text(encoding="utf-8-sig"))
    paths = raw["paths"]
    run = raw["run"]
    parameters = raw.get("assignment", {})
    execution = raw.get("execution", {})
    fovs = tuple(str(value) for value in run["fovs"])
    if not fovs or len(set(fovs)) != len(fovs):
        raise ValueError("run.fovs must be a nonempty list without duplicates")
    set_name = str(run["set_name"])
    if not set_name.startswith("_set"):
        raise ValueError("run.set_name must look like _set1")
    return AssignmentConfig(
        source=source,
        stitched_file=Path(paths["stitched_file"]),
        decoded_folder=Path(paths["decoded_folder"]),
        output_folder=Path(paths["output_folder"]),
        fovs=fovs,
        set_name=set_name,
        library_suffix=str(run.get("library_suffix", "")),
        score_threshold=float(parameters.get("score_threshold", -1.5)),
        minimum_cell_volume=int(parameters.get("minimum_cell_volume", 2000)),
        expansion=int(parameters.get("expansion", 9)),
        redo=bool(parameters.get("redo", False)),
        n_jobs=int(execution.get("n_jobs", 1)),
        backend=str(execution.get("backend", "threading")),
        verbose=int(execution.get("verbose", 10)),
    )


def with_assignment_overrides(
    config: AssignmentConfig,
    *,
    stitched_file: Optional[Path] = None,
    decoded_folder: Optional[Path] = None,
    output_folder: Optional[Path] = None,
    fovs: Optional[list[str]] = None,
    library_suffix: Optional[str] = None,
) -> AssignmentConfig:
    return replace(
        config,
        stitched_file=stitched_file or config.stitched_file,
        decoded_folder=decoded_folder or config.decoded_folder,
        output_folder=output_folder or config.output_folder,
        fovs=tuple(fovs) if fovs else config.fovs,
        library_suffix=library_suffix if library_suffix is not None else config.library_suffix,
    )


def run_assignment(config: AssignmentConfig) -> list[dict]:
    existing = {}
    pending = []
    for fov in config.fovs:
        csv_file = config.output_folder / f"{fov}{config.library_suffix}.csv"
        parquet_file = (
            config.output_folder / "parquet" / f"{fov}{config.library_suffix}.parquet"
        )
        if not config.redo and csv_file.exists() and parquet_file.exists():
            existing[fov] = {
                "fov": fov,
                "csv": str(csv_file),
                "parquet": str(parquet_file),
            }
        else:
            pending.append(fov)
    if not pending:
        print("All assignment outputs already exist; skipping mosaic and decoded-data loading.")
        return [existing[fov] for fov in config.fovs]

    with np.load(config.stitched_file, allow_pickle=True) as archive:
        segm_fls = archive["segm_fls"].copy()
        coordsf = archive["coordsf"].copy()
        imfsegm = archive["imfsegm"].copy()
    computed = Parallel(
        n_jobs=config.n_jobs,
        backend=config.backend,
        verbose=config.verbose,
    )(
        delayed(process_single_fov)(
            fov,
            segm_fls=segm_fls,
            coordsf=coordsf,
            imfsegm=imfsegm,
            set_name=config.set_name,
            decoded_folder=config.decoded_folder,
            save_folder=config.output_folder,
            library_suffix=config.library_suffix,
            score_th=config.score_threshold,
            th_volume=config.minimum_cell_volume,
            expansion=config.expansion,
            redo=config.redo,
        )
        for fov in pending
    )
    by_fov = {result["fov"]: result for result in computed}
    by_fov.update(existing)
    return [by_fov[fov] for fov in config.fovs]
