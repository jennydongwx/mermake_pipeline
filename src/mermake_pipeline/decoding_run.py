"""Configured, parallel orchestration for the legacy MERFISH decoder.

The scientific calculations remain in :mod:`mermake_pipeline.decoding`. This
module owns run configuration, cache policy, FOV discovery, and concurrency.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
import gc
from pathlib import Path
import glob
from typing import Iterable

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.8-3.10
    import tomli as tomllib

@dataclass(frozen=True)
class DecodeParameters:
    ncols: int = 2
    intensity_threshold: float = 2000
    drift_rescale: float = 5
    drift_threshold: float = 0
    min_bits: int = 3
    cluster_distance: float = 3
    score_threshold: float = -2
    spatial_workers: int = 1
    use_zarr: bool = False
    save_xh_pruned: bool = False
    force_decode: bool = False
    verbose: bool = False


@dataclass(frozen=True)
class ExecutionParameters:
    n_jobs: int = 1
    backend: str = "threading"
    joblib_verbose: int = 10
    recompute_medh: bool = False
    recompute_drift: bool = False
    calibration_fov: str | None = None
    calibration_iset: int | None = None


@dataclass(frozen=True)
class GeneSetConfig:
    name: str
    hybe_rounds: tuple[str, ...]
    codebook: Path
    fitting_folder: Path
    output_folder: Path
    helper_folder: Path
    medh_file: Path
    reference_round: str
    reference_folder: Path

    def hybes_for_tissue(self, iset: int) -> tuple[str, ...]:
        return tuple(f"{hybe}_set{iset}" for hybe in self.hybe_rounds)

    def reference_for_tissue(self, iset: int) -> str:
        return f"{self.reference_round}_set{iset}"


@dataclass(frozen=True)
class DecodeTask:
    gene_set: GeneSetConfig
    iset: int
    fov: str


@dataclass(frozen=True)
class DecodeRunConfig:
    gene_sets: tuple[GeneSetConfig, ...]
    isets: tuple[int, ...]
    fovs_by_iset: dict[int, tuple[str, ...]]
    fov_source_template: str | None
    decode: DecodeParameters
    execution: ExecutionParameters


def _path(value: str) -> Path:
    return Path(value).expanduser()


def _fovs_from_xml_template(template: str, isets: Iterable[int]) -> dict[int, tuple[str, ...]]:
    result = {}
    for iset in isets:
        folder = Path(template.format(iset=iset))
        result[iset] = tuple(sorted(Path(path).stem for path in glob.glob(str(folder / "Conv*.xml"))))
        if not result[iset]:
            raise FileNotFoundError(f"No Conv*.xml FOV files found for set{iset} in {folder}")
    return result


def load_run_config(path: str | Path) -> DecodeRunConfig:
    """Load and validate a decoding TOML without executing scientific work."""
    source = Path(path)
    raw = tomllib.loads(source.read_text(encoding="utf-8-sig"))
    run = raw.get("run", {})
    scientific = raw.get("decode", {})
    execution = raw.get("execution", {})
    isets = tuple(int(value) for value in run["isets"])
    if not isets or len(isets) != len(set(isets)):
        raise ValueError("run.isets must contain unique tissue-set numbers")

    fov_source_template = run.get("fov_source_template")
    if fov_source_template:
        fovs = {}
    else:
        tissue_table = raw.get("tissues", {})
        fovs = {iset: tuple(tissue_table.get(f"set{iset}", ())) for iset in isets}
        missing = [iset for iset, values in fovs.items() if not values]
        if missing:
            raise ValueError(f"No FOVs configured for tissue sets: {missing}")

    gene_sets = []
    for item in raw.get("gene_sets", []):
        gene_sets.append(GeneSetConfig(
            name=item["name"],
            hybe_rounds=tuple(item["hybe_rounds"]),
            codebook=_path(item["codebook"]),
            fitting_folder=_path(item["fitting_folder"]),
            output_folder=_path(item["output_folder"]),
            helper_folder=_path(item["helper_folder"]),
            medh_file=_path(item["medh_file"]),
            reference_round=item["reference_round"],
            reference_folder=_path(item["reference_folder"]),
        ))
    if not gene_sets:
        raise ValueError("At least one [[gene_sets]] entry is required")
    if len({item.name for item in gene_sets}) != len(gene_sets):
        raise ValueError("gene_sets names must be unique")

    decode_params = DecodeParameters(**scientific)
    execution_params = ExecutionParameters(**execution)
    if decode_params.ncols < 1 or decode_params.min_bits < 1:
        raise ValueError("decode.ncols and decode.min_bits must be at least 1")
    if decode_params.spatial_workers == 0 or decode_params.spatial_workers < -1:
        raise ValueError("decode.spatial_workers must be -1 or a positive integer")
    if execution_params.n_jobs < 1:
        raise ValueError("execution.n_jobs must be at least 1")
    if execution_params.backend not in {"threading", "loky", "multiprocessing"}:
        raise ValueError("execution.backend must be threading, loky, or multiprocessing")
    return DecodeRunConfig(tuple(gene_sets), isets, fovs, fov_source_template,
                           decode_params, execution_params)


def _validate_fov_tissue(fov: str, iset: int) -> None:
    parsed = int(fov.split("_zscan", 1)[1].split("_", 1)[0])
    if parsed != iset:
        raise ValueError(f"FOV {fov!r} encodes set{parsed}, but was assigned to set{iset}")


def _decode_task(task: DecodeTask, params: DecodeParameters, recompute_drift: bool) -> str:
    from . import decoding

    _validate_fov_tissue(task.fov, task.iset)
    gene_set = task.gene_set
    gene_set.output_folder.mkdir(parents=True, exist_ok=True)
    dec = decoding.main(
        fov=task.fov,
        htags=gene_set.hybes_for_tissue(task.iset),
        fov_folder=gene_set.fitting_folder,
        save_folder=gene_set.output_folder,
        helper_folder=gene_set.helper_folder,
        ncols=params.ncols,
        th_h=params.intensity_threshold,
        verbose=params.verbose,
        use_zarr=params.use_zarr,
        save=True,
        save_XH_pruned=params.save_xh_pruned,
        force=params.force_decode,
        lib_fl=gene_set.codebook,
        htagref=gene_set.reference_for_tissue(task.iset),
        htagref_folder=gene_set.reference_folder,
        medH_fl=gene_set.medh_file,
        recompute_medh=False,
        recompute_drift=recompute_drift,
        drift_rescale=params.drift_rescale,
        drift_threshold=params.drift_threshold,
        min_bits=params.min_bits,
        cluster_distance=params.cluster_distance,
        score_threshold=params.score_threshold,
        spatial_workers=params.spatial_workers,
    )
    del dec
    gc.collect()
    return f"{gene_set.name} set{task.iset} {task.fov}: success"


def _calibrate_medh(config: DecodeRunConfig, gene_set: GeneSetConfig) -> None:
    from . import decoding

    execution = config.execution
    if not execution.recompute_medh:
        if not gene_set.medh_file.exists():
            raise FileNotFoundError(
                f"Missing {gene_set.medh_file}. Set execution.recompute_medh=true "
                "and choose a calibration FOV for the first run."
            )
        score_reference = gene_set.output_folder / "scores_th3.npy"
        if execution.n_jobs > 1 and not score_reference.exists():
            raise FileNotFoundError(
                f"Missing shared score reference {score_reference}. Run serial "
                "calibration first or copy a validated score reference before "
                "starting parallel FOV workers."
            )
        return

    iset = execution.calibration_iset
    if iset is None:
        iset = next(iter(config.fovs_by_iset))
    fov = execution.calibration_fov
    if fov is None:
        fov = config.fovs_by_iset[iset][0]
    _validate_fov_tissue(fov, iset)
    gene_set.output_folder.mkdir(parents=True, exist_ok=True)
    dec = decoding.main(
        fov=fov,
        htags=gene_set.hybes_for_tissue(iset),
        fov_folder=gene_set.fitting_folder,
        save_folder=gene_set.output_folder,
        helper_folder=gene_set.helper_folder,
        ncols=config.decode.ncols,
        th_h=config.decode.intensity_threshold,
        verbose=True,
        use_zarr=config.decode.use_zarr,
        save=True,
        save_XH_pruned=config.decode.save_xh_pruned,
        force=True,
        lib_fl=gene_set.codebook,
        htagref=gene_set.reference_for_tissue(iset),
        htagref_folder=gene_set.reference_folder,
        medH_fl=gene_set.medh_file,
        recompute_medh=True,
        recompute_drift=execution.recompute_drift,
        drift_rescale=config.decode.drift_rescale,
        drift_threshold=config.decode.drift_threshold,
        min_bits=config.decode.min_bits,
        cluster_distance=config.decode.cluster_distance,
        score_threshold=config.decode.score_threshold,
        spatial_workers=config.decode.spatial_workers,
    )
    del dec
    gc.collect()
    if not gene_set.medh_file.exists():
        raise RuntimeError(f"Calibration did not create {gene_set.medh_file}")


def run_decoding(config: DecodeRunConfig) -> list[str]:
    """Calibrate shared normalization serially, then decode FOVs in parallel."""
    from joblib import Parallel, delayed

    if config.fov_source_template:
        config = replace(
            config,
            fovs_by_iset=_fovs_from_xml_template(config.fov_source_template, config.isets),
        )
    results = []
    for gene_set in config.gene_sets:
        _calibrate_medh(config, gene_set)
        tasks = [DecodeTask(gene_set, iset, fov)
                 for iset, fovs in config.fovs_by_iset.items() for fov in fovs]
        results.extend(Parallel(
            n_jobs=config.execution.n_jobs,
            backend=config.execution.backend,
            verbose=config.execution.joblib_verbose,
        )(delayed(_decode_task)(task, config.decode, config.execution.recompute_drift)
          for task in tasks))
    return results
