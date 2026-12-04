"""Configured, parallel orchestration for the legacy MERFISH decoder.

The scientific calculations remain in :mod:`mermake_pipeline.decoding`. This
module owns run configuration, cache policy, FOV discovery, and concurrency.
"""
from __future__ import annotations

from dataclasses import dataclass, fields, replace
import csv
from datetime import datetime
import fnmatch
import gc
from pathlib import Path
import glob
import re
import threading
import traceback
from typing import Any, Iterable, Optional

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.8-3.10
    import tomli as tomllib

from .spatial_helpers import choose_fovs, fitted_fovs, parse_fov_spec, resolve_set_specs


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
    # A FOV whose decoding raises (e.g. a speckle FOV asking for 80 GB): "skip" records it
    # in <output_folder>/failed_fovs.csv (+ traceback in failed_fovs.log) and continues;
    # "raise" stops the run as before. Calibration errors always stop the run.
    on_error: str = "skip"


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
    # hybe_rounds = "R*_s0__*" in the TOML: rounds are found in fitting_folder
    # at run time (see resolve_hybe_rounds) instead of being listed.
    hybe_pattern: Optional[str] = None
    # [decode] settings with this gene set's overrides applied.
    decode: Optional[DecodeParameters] = None

    def hybes_for_tissue(self, iset: int) -> tuple[str, ...]:
        if self.hybe_pattern and not self.hybe_rounds:
            raise RuntimeError(f"{self.name}: hybe rounds not resolved; call resolve_hybe_rounds")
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
    # run.fovs selection ("all", "47:48,96", list, or {setN = ...}); when set,
    # each gene set's FOVs are those with fits in its fitting_folder.
    fovs: Any = None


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
    fov_spec = run.get("fovs")
    if "isets" in run:
        isets = tuple(int(value) for value in run["isets"])
    elif isinstance(fov_spec, dict):
        isets = tuple(sorted(int(str(key)[3:]) for key in fov_spec))
    else:
        raise ValueError("run.isets is required (or give run.fovs as a {setN = ...} table)")
    if not isets or len(isets) != len(set(isets)):
        raise ValueError("run.isets must contain unique tissue-set numbers")

    fov_source_template = run.get("fov_source_template")
    if fov_spec is not None and (fov_source_template or "tissues" in raw):
        raise ValueError("use run.fovs, run.fov_source_template or [tissues], not several")
    if fov_spec is None and not fov_source_template and "tissues" not in raw:
        fov_spec = "all"  # default: every FOV with fits, per gene set
    if fov_spec is not None or fov_source_template:
        fovs = {}
        if fov_spec is not None:
            for value in (fov_spec.values() if isinstance(fov_spec, dict) else [fov_spec]):
                parse_fov_spec(value)
            resolve_set_specs(fov_spec, configured_isets=isets)
    else:
        tissue_table = raw.get("tissues", {})
        fovs = {iset: tuple(tissue_table.get(f"set{iset}", ())) for iset in isets}
        missing = [iset for iset, values in fovs.items() if not values]
        if missing:
            raise ValueError(f"No FOVs configured for tissue sets: {missing}")

    decode_params = DecodeParameters(**scientific)
    decode_keys = {f.name for f in fields(DecodeParameters)}
    gene_set_keys = {"name", "hybe_rounds", "codebook", "fitting_folder", "output_folder",
                     "helper_folder", "medh_file", "reference_round", "reference_folder"}
    gene_sets = []
    for item in raw.get("gene_sets", []):
        unknown = set(item) - gene_set_keys - decode_keys
        if unknown:
            raise ValueError(f"gene set {item.get('name')!r}: unknown keys {sorted(unknown)}")
        rounds = item["hybe_rounds"]
        pattern = rounds if isinstance(rounds, str) else None
        overrides = {key: value for key, value in item.items() if key in decode_keys}
        gene_sets.append(GeneSetConfig(
            name=item["name"],
            hybe_rounds=() if pattern else tuple(rounds),
            codebook=_path(item["codebook"]),
            fitting_folder=_path(item["fitting_folder"]),
            output_folder=_path(item["output_folder"]),
            helper_folder=_path(item["helper_folder"]),
            medh_file=_path(item["medh_file"]),
            reference_round=item["reference_round"],
            reference_folder=_path(item["reference_folder"]),
            hybe_pattern=pattern,
            decode=replace(decode_params, **overrides) if overrides else None,
        ))
    if not gene_sets:
        raise ValueError("At least one [[gene_sets]] entry is required")
    if len({item.name for item in gene_sets}) != len(gene_sets):
        raise ValueError("gene_sets names must be unique")

    execution_params = ExecutionParameters(**execution)
    for params in [decode_params] + [g.decode for g in gene_sets if g.decode]:
        if params.ncols < 1 or params.min_bits < 1:
            raise ValueError("decode.ncols and decode.min_bits must be at least 1")
        if params.spatial_workers == 0 or params.spatial_workers < -1:
            raise ValueError("decode.spatial_workers must be -1 or a positive integer")
    if execution_params.n_jobs < 1:
        raise ValueError("execution.n_jobs must be at least 1")
    if execution_params.backend not in {"threading", "loky", "multiprocessing"}:
        raise ValueError("execution.backend must be threading, loky, or multiprocessing")
    if execution_params.on_error not in {"skip", "raise"}:
        raise ValueError('execution.on_error must be "skip" or "raise"')
    return DecodeRunConfig(tuple(gene_sets), isets, fovs, fov_source_template,
                           decode_params, execution_params, fov_spec)


def params_for(config: DecodeRunConfig, gene_set: GeneSetConfig) -> DecodeParameters:
    return gene_set.decode or config.decode


_ROUND_NUMBER = re.compile(r"^[A-Za-z]*(\d+)")


def _round_sort_key(tag: str):
    match = _ROUND_NUMBER.match(tag)
    return (0, int(match.group(1)), tag) if match else (1, 0, tag)


def discover_hybe_rounds(fitting_folder: Path, pattern: str, iset: int) -> tuple[str, ...]:
    """Rounds in ``fitting_folder`` whose name (without _setN) matches ``pattern``.

    Sorted by the number after the leading letters (R2 before R10), as in the
    decoding notebooks' ``int(x.split('_')[0][1:])``.
    """
    suffix = f"_set{iset}"
    tags = set()
    for path in glob.glob(str(Path(fitting_folder) / f"Conv_zscan{iset}_*--*{suffix}--dapiFeatures.npz")):
        tag = Path(path).name.split("--")[1]
        if tag.endswith(suffix):
            tags.add(tag[: -len(suffix)])
    rounds = tuple(sorted((tag for tag in tags if fnmatch.fnmatchcase(tag, pattern)), key=_round_sort_key))
    if not rounds:
        raise FileNotFoundError(
            f"No rounds matching {pattern!r} with set{iset} DAPI fits in {fitting_folder}"
        )
    return rounds


def resolve_hybe_rounds(config: DecodeRunConfig) -> DecodeRunConfig:
    """Replace hybe_rounds patterns with the rounds found in each fitting folder."""
    resolved = []
    for gene_set in config.gene_sets:
        if gene_set.hybe_pattern and not gene_set.hybe_rounds:
            per_set = {iset: discover_hybe_rounds(gene_set.fitting_folder, gene_set.hybe_pattern, iset)
                       for iset in config.isets}
            first = per_set[config.isets[0]]
            differing = [iset for iset, rounds in per_set.items() if rounds != first]
            if differing:
                raise ValueError(f"{gene_set.name}: sets {differing} have different rounds than "
                                 f"set{config.isets[0]}: {per_set}")
            gene_set = replace(gene_set, hybe_rounds=first)
        resolved.append(gene_set)
    return replace(config, gene_sets=tuple(resolved))


def gene_set_fovs(config: DecodeRunConfig, gene_set: GeneSetConfig,
                  isets: Optional[Iterable[int]] = None, fovs: Any = None) -> dict[int, tuple[str, ...]]:
    """FOVs to decode for one gene set, per tissue set."""
    spec = fovs if fovs is not None else config.fovs
    if spec is None:
        chosen = tuple(isets) if isets else config.isets
        return {iset: config.fovs_by_iset[iset] for iset in chosen}
    specs = resolve_set_specs(spec, isets=isets, configured_isets=config.isets)
    return {
        iset: tuple(choose_fovs(fitted_fovs(gene_set.fitting_folder, iset), sel, iset,
                                where=f"{gene_set.name}'s fitting folder"))
        for iset, sel in sorted(specs.items())
    }


def _validate_fov_tissue(fov: str, iset: int) -> None:
    parsed = int(fov.split("_zscan", 1)[1].split("_", 1)[0])
    if parsed != iset:
        raise ValueError(f"FOV {fov!r} encodes set{parsed}, but was assigned to set{iset}")


FAILED_FOVS_CSV = "failed_fovs.csv"
FAILED_FOVS_LOG = "failed_fovs.log"
FAILURE_PREFIX = "FAILED"
_failure_lock = threading.Lock()


def record_failure(output_folder: Path, gene_set: str, iset: int, fov: str, error: BaseException) -> Path:
    """Append one failed FOV to failed_fovs.csv and its traceback to failed_fovs.log."""
    output_folder = Path(output_folder)
    output_folder.mkdir(parents=True, exist_ok=True)
    when = datetime.now().isoformat(timespec="seconds")
    message = " ".join(str(error).split())[:500]
    table = output_folder / FAILED_FOVS_CSV
    with _failure_lock:
        new = not table.exists()
        with table.open("a", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            if new:
                writer.writerow(["time", "gene_set", "iset", "fov", "error_type", "message"])
            writer.writerow([when, gene_set, iset, fov, type(error).__name__, message])
        with (output_folder / FAILED_FOVS_LOG).open("a", encoding="utf-8") as handle:
            handle.write(f"===== {when} {gene_set} set{iset} {fov}\n")
            handle.write("".join(traceback.format_exception(type(error), error, error.__traceback__)))
            handle.write("\n")
    return table


def _decode_task(task: DecodeTask, params: DecodeParameters, recompute_drift: bool,
                 on_error: str = "raise") -> str:
    """Decode one FOV; with on_error="skip", record a failure and return instead of raising."""
    try:
        return _decode_fov(task, params, recompute_drift)
    except Exception as error:   # noqa: BLE001 - recorded, and re-raised unless skipping
        if on_error != "skip":
            raise
        table = record_failure(task.gene_set.output_folder, task.gene_set.name, task.iset, task.fov, error)
        summary = f"{type(error).__name__}: {' '.join(str(error).split())[:200]}"
    # Outside the except block the traceback (and the arrays its frames hold) is released.
    gc.collect()
    print(f"{FAILURE_PREFIX}: {task.gene_set.name} set{task.iset} {task.fov}: {summary} (recorded in {table})")
    return f"{FAILURE_PREFIX} {task.gene_set.name} set{task.iset} {task.fov}: {summary}"


def _decode_fov(task: DecodeTask, params: DecodeParameters, recompute_drift: bool) -> str:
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


def _calibrate_medh(config: DecodeRunConfig, gene_set: GeneSetConfig,
                    fovs_by_iset: Optional[dict] = None) -> None:
    from . import decoding

    fovs_by_iset = fovs_by_iset if fovs_by_iset is not None else config.fovs_by_iset
    params = params_for(config, gene_set)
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
        iset = next(iter(fovs_by_iset))
    fov = execution.calibration_fov
    if fov is None:
        fov = fovs_by_iset[iset][0]
    _validate_fov_tissue(fov, iset)
    gene_set.output_folder.mkdir(parents=True, exist_ok=True)
    dec = decoding.main(
        fov=fov,
        htags=gene_set.hybes_for_tissue(iset),
        fov_folder=gene_set.fitting_folder,
        save_folder=gene_set.output_folder,
        helper_folder=gene_set.helper_folder,
        ncols=params.ncols,
        th_h=params.intensity_threshold,
        verbose=True,
        use_zarr=params.use_zarr,
        save=True,
        save_XH_pruned=params.save_xh_pruned,
        force=True,
        lib_fl=gene_set.codebook,
        htagref=gene_set.reference_for_tissue(iset),
        htagref_folder=gene_set.reference_folder,
        medH_fl=gene_set.medh_file,
        recompute_medh=True,
        recompute_drift=execution.recompute_drift,
        drift_rescale=params.drift_rescale,
        drift_threshold=params.drift_threshold,
        min_bits=params.min_bits,
        cluster_distance=params.cluster_distance,
        score_threshold=params.score_threshold,
        spatial_workers=params.spatial_workers,
    )
    del dec
    gc.collect()
    if not gene_set.medh_file.exists():
        raise RuntimeError(f"Calibration did not create {gene_set.medh_file}")


def failed_results(results: Iterable[str]) -> list[str]:
    """The result lines of FOVs that failed and were skipped."""
    return [line for line in results if line.startswith(FAILURE_PREFIX)]


def run_decoding(config: DecodeRunConfig) -> list[str]:
    """Calibrate shared normalization serially, then decode FOVs in parallel.

    With execution.on_error = "skip" (default), a FOV that raises is recorded in
    <output_folder>/failed_fovs.csv and the others continue; its result line
    starts with "FAILED" (see failed_results).
    """
    from joblib import Parallel, delayed

    if config.fov_source_template:
        config = replace(
            config,
            fovs_by_iset=_fovs_from_xml_template(config.fov_source_template, config.isets),
        )
    config = resolve_hybe_rounds(config)
    results = []
    for gene_set in config.gene_sets:
        fovs_by_iset = gene_set_fovs(config, gene_set)
        _calibrate_medh(config, gene_set, fovs_by_iset)
        tasks = [DecodeTask(gene_set, iset, fov)
                 for iset, fovs in fovs_by_iset.items() for fov in fovs]
        results.extend(Parallel(
            n_jobs=config.execution.n_jobs,
            backend=config.execution.backend,
            verbose=config.execution.joblib_verbose,
        )(delayed(_decode_task)(task, params_for(config, gene_set), config.execution.recompute_drift,
                                config.execution.on_error)
          for task in tasks))
    return results
