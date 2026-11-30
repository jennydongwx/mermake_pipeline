"""Configuration and orchestration for Module 2 in smFISH mode.

Mirrors :mod:`mermake_pipeline.decoding_run`: medH is calibrated serially
(once per gene set, shared by every FOV), then FOVs are called in parallel.
Scientific work lives in :mod:`mermake_pipeline.smfish`.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
import gc
from pathlib import Path
from typing import Optional

import numpy as np

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.8-3.10
    import tomli as tomllib

from .decoding_run import _fovs_from_xml_template, _validate_fov_tissue
from . import smfish


@dataclass(frozen=True)
class SmfishParameters:
    ncols: int = 3
    # Raw brightness prefilter applied before anything else (same units as MERFISH th_h).
    intensity_threshold: float = 0
    # Fits with PSF correlation <= this are ignored when calling spots.
    min_correlation: float = 0
    # Storage floor on scoreA = log2(h / medH). The analysis cutoff is Module 5's
    # score_threshold, so keep this permissive (-2 keeps spots >= 1/4 of medH).
    min_score: float = -2
    drift_rescale: float = 5
    drift_threshold: float = 0
    force: bool = False


@dataclass(frozen=True)
class SmfishExecution:
    n_jobs: int = 1
    backend: str = "threading"
    joblib_verbose: int = 10
    recompute_medh: bool = False
    recompute_drift: bool = False
    calibration_iset: Optional[int] = None
    # FOVs pooled for medH; empty means the first FOV of calibration_iset.
    calibration_fovs: tuple[str, ...] = ()
    # medH uses spots with correlation > this (MERFISH decoder rule: 0).
    medh_min_correlation: float = 0


@dataclass(frozen=True)
class SmfishGeneSet:
    name: str
    hybe_rounds: tuple[str, ...]
    codebook: Path
    fitting_folder: Path
    output_folder: Path
    medh_file: Path
    reference_round: str
    reference_folder: Path
    color_correction_file: Optional[Path] = None

    def hybes_for_tissue(self, iset: int) -> tuple[str, ...]:
        return tuple(f"{hybe}_set{iset}" for hybe in self.hybe_rounds)

    def reference_for_tissue(self, iset: int) -> str:
        return f"{self.reference_round}_set{iset}"


@dataclass(frozen=True)
class SmfishRunConfig:
    gene_sets: tuple[SmfishGeneSet, ...]
    isets: tuple[int, ...]
    fovs_by_iset: dict[int, tuple[str, ...]]
    fov_source_template: Optional[str]
    smfish: SmfishParameters
    execution: SmfishExecution


def _path(value: str) -> Path:
    return Path(value).expanduser()


def load_smfish_config(path: str | Path) -> SmfishRunConfig:
    source = Path(path)
    raw = tomllib.loads(source.read_text(encoding="utf-8-sig"))
    run = raw.get("run", {})
    isets = tuple(int(value) for value in run["isets"])
    if not isets or len(isets) != len(set(isets)):
        raise ValueError("run.isets must contain unique tissue-set numbers")
    template = run.get("fov_source_template")
    if template:
        fovs = {}
    else:
        table = raw.get("tissues", {})
        fovs = {iset: tuple(table.get(f"set{iset}", ())) for iset in isets}
        missing = [iset for iset, values in fovs.items() if not values]
        if missing:
            raise ValueError(f"No FOVs configured for tissue sets: {missing}")

    gene_sets = []
    for item in raw.get("gene_sets", []):
        color = item.get("color_correction_file")
        gene_sets.append(SmfishGeneSet(
            name=item["name"],
            hybe_rounds=tuple(item["hybe_rounds"]),
            codebook=_path(item["codebook"]),
            fitting_folder=_path(item["fitting_folder"]),
            output_folder=_path(item["output_folder"]),
            medh_file=_path(item["medh_file"]),
            reference_round=item["reference_round"],
            reference_folder=_path(item["reference_folder"]),
            color_correction_file=_path(color) if color else None,
        ))
    if not gene_sets:
        raise ValueError("At least one [[gene_sets]] entry is required")
    if len({item.name for item in gene_sets}) != len(gene_sets):
        raise ValueError("gene_sets names must be unique")

    execution = dict(raw.get("execution", {}))
    execution["calibration_fovs"] = tuple(execution.get("calibration_fovs", ()))
    params = SmfishParameters(**raw.get("smfish", {}))
    exec_params = SmfishExecution(**execution)
    if params.ncols < 1:
        raise ValueError("smfish.ncols must be at least 1")
    if exec_params.n_jobs < 1:
        raise ValueError("execution.n_jobs must be at least 1")
    if exec_params.backend not in {"threading", "loky", "multiprocessing"}:
        raise ValueError("execution.backend must be threading, loky, or multiprocessing")
    config = SmfishRunConfig(tuple(gene_sets), isets, fovs, template, params, exec_params)
    for gene_set in config.gene_sets:   # fail early on codebook/round mismatches
        smfish.load_single_bit_codebook(gene_set.codebook,
                                        nbits=len(gene_set.hybe_rounds) * params.ncols)
    return config


def _codebook(config: SmfishRunConfig, gene_set: SmfishGeneSet) -> smfish.SmfishCodebook:
    return smfish.load_single_bit_codebook(
        gene_set.codebook, nbits=len(gene_set.hybe_rounds) * config.smfish.ncols)


def _calibration_fovs(config: SmfishRunConfig) -> tuple[int, tuple[str, ...]]:
    execution = config.execution
    iset = execution.calibration_iset if execution.calibration_iset is not None else config.isets[0]
    if not execution.calibration_fovs and not config.fovs_by_iset.get(iset):
        if not config.fov_source_template:
            raise ValueError(f"No FOVs for set{iset}; set execution.calibration_fovs")
        config = replace(config, fovs_by_iset=_fovs_from_xml_template(
            config.fov_source_template, (iset,)))
    fovs = execution.calibration_fovs or config.fovs_by_iset[iset][:1]
    for fov in fovs:
        _validate_fov_tissue(fov, iset)
    return iset, tuple(fovs)


def calibrate_gene_set(config: SmfishRunConfig, gene_set: SmfishGeneSet) -> np.ndarray:
    """Return medH for a gene set, computing and saving it if requested."""
    codebook = _codebook(config, gene_set)
    if not config.execution.recompute_medh:
        if not gene_set.medh_file.exists():
            raise FileNotFoundError(
                f"Missing {gene_set.medh_file}. Set execution.recompute_medh = true "
                "for the first run of this gene set."
            )
        return smfish.load_medh(gene_set.medh_file, codebook)

    iset, fovs = _calibration_fovs(config)
    htags = gene_set.hybes_for_tissue(iset)
    fits = [
        smfish.load_bit_fits(gene_set.fitting_folder, fov, htags, config.smfish.ncols, codebook.gene_bits)
        for fov in fovs
    ]
    medh = smfish.calibrate_medh(
        fits, codebook,
        intensity_threshold=config.smfish.intensity_threshold,
        min_correlation=config.execution.medh_min_correlation,
    )
    smfish.save_medh(
        gene_set.medh_file, medh, codebook,
        calibration_fovs=np.array(fovs),
        intensity_threshold=config.smfish.intensity_threshold,
        min_correlation=config.execution.medh_min_correlation,
    )
    _write_calibration_plot(gene_set, codebook, fits, medh, config)
    return medh


def _write_calibration_plot(gene_set, codebook, fits_per_fov, medh, config) -> Optional[Path]:
    """Per-gene histograms of log2(h / medH) for the calibration FOVs."""
    try:
        from matplotlib.figure import Figure
    except ImportError:
        return None
    n = len(codebook.genes)
    ncols = min(6, n)
    nrows = int(np.ceil(n / ncols))
    fig = Figure(figsize=(2.6 * ncols, 2.0 * nrows))
    for index, (gene, bit) in enumerate(zip(codebook.genes, codebook.gene_bits)):
        ax = fig.add_subplot(nrows, ncols, index + 1)
        h = np.concatenate([f[bit][:, smfish.XH_BRIGHTNESS_COLUMN] for f in fits_per_fov if len(f[bit])])
        cor = np.concatenate([f[bit][:, smfish.XH_CORRELATION_COLUMN] for f in fits_per_fov if len(f[bit])])
        keep = (h > config.smfish.intensity_threshold) & (cor > config.smfish.min_correlation)
        score = np.log2(h[keep] / medh[bit])
        ax.hist(score[np.isfinite(score)], bins=np.linspace(-4, 6, 81), color="0.3")
        ax.axvline(0, color="tab:red", lw=1)
        ax.set_title(f"{gene} (bit {bit})", fontsize=8)
        ax.tick_params(labelsize=6)
    fig.supxlabel("log2(h / medH)   [red: medH]")
    fig.tight_layout()
    out = gene_set.medh_file.with_suffix(".png")
    fig.savefig(out, dpi=110)
    return out


def _call_task(config: SmfishRunConfig, gene_set: SmfishGeneSet, codebook, medh, iset: int, fov: str) -> str:
    _validate_fov_tissue(fov, iset)
    params = config.smfish
    output = smfish.call_fov(
        fov,
        htags=gene_set.hybes_for_tissue(iset),
        reference_round=gene_set.reference_for_tissue(iset),
        fitting_folder=gene_set.fitting_folder,
        reference_folder=gene_set.reference_folder,
        output_folder=gene_set.output_folder,
        codebook=codebook,
        medh=medh,
        ncols=params.ncols,
        intensity_threshold=params.intensity_threshold,
        min_correlation=params.min_correlation,
        min_score=params.min_score,
        drift_rescale=params.drift_rescale,
        drift_threshold=params.drift_threshold,
        recompute_drift=config.execution.recompute_drift,
        force=params.force,
        color_correction_file=gene_set.color_correction_file,
    )
    gc.collect()
    return f"{gene_set.name} set{iset} {fov}: {output}"


def run_smfish(config: SmfishRunConfig) -> list[str]:
    from joblib import Parallel, delayed

    if config.fov_source_template:
        config = replace(config, fovs_by_iset=_fovs_from_xml_template(
            config.fov_source_template, config.isets))
    results = []
    for gene_set in config.gene_sets:
        codebook = _codebook(config, gene_set)
        medh = calibrate_gene_set(config, gene_set)
        tasks = [(iset, fov) for iset, fovs in config.fovs_by_iset.items() for fov in fovs]
        results.extend(Parallel(
            n_jobs=config.execution.n_jobs,
            backend=config.execution.backend,
            verbose=config.execution.joblib_verbose,
        )(delayed(_call_task)(config, gene_set, codebook, medh, iset, fov) for iset, fov in tasks))
    return results
