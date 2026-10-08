"""Configuration and execution adapter for Module 4 stitching."""
from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path
from typing import Optional

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

from .stitching import stitch_set


@dataclass(frozen=True)
class StitchingConfig:
    source: Path
    raw_folder: Path
    segmentation_folder: Path
    fitting_folder: Path
    output_file: Path
    set_name: str
    raw_pixel_size_zxy: tuple[float, float, float]
    refine: bool
    niter: int
    pad: int


def load_stitching_config(path: Path) -> StitchingConfig:
    source = Path(path)
    raw = tomllib.loads(source.read_text(encoding="utf-8-sig"))
    paths = raw["paths"]
    run = raw["run"]
    parameters = raw.get("stitching", {})
    pixel_size = tuple(float(value) for value in parameters.get(
        "raw_pixel_size_zxy", (0.4, 0.108333, 0.108333)
    ))
    if len(pixel_size) != 3 or any(value <= 0 for value in pixel_size):
        raise ValueError("raw_pixel_size_zxy must contain three positive values")
    set_name = str(run["set_name"])
    if not set_name.startswith("_set"):
        raise ValueError("run.set_name must look like _set1")
    return StitchingConfig(
        source=source,
        raw_folder=Path(paths["raw_folder"]),
        segmentation_folder=Path(paths["segmentation_folder"]),
        fitting_folder=Path(paths["fitting_folder"]),
        output_file=Path(paths["output_file"]),
        set_name=set_name,
        raw_pixel_size_zxy=pixel_size,
        refine=bool(parameters.get("refine", True)),
        niter=int(parameters.get("niter", 10)),
        pad=int(parameters.get("pad", 100)),
    )


def with_stitching_overrides(
    config: StitchingConfig,
    *,
    segmentation_folder: Optional[Path] = None,
    fitting_folder: Optional[Path] = None,
    output_file: Optional[Path] = None,
) -> StitchingConfig:
    return replace(
        config,
        segmentation_folder=segmentation_folder or config.segmentation_folder,
        fitting_folder=fitting_folder or config.fitting_folder,
        output_file=output_file or config.output_file,
    )


def run_stitching(config: StitchingConfig, segmentation_files: list[Path]):
    return stitch_set(
        set_name=config.set_name,
        segmentation_folder=config.segmentation_folder,
        fitting_folder=config.fitting_folder,
        raw_folder=config.raw_folder,
        raw_pixel_size_zxy=config.raw_pixel_size_zxy,
        refine=config.refine,
        niter=config.niter,
        pad=config.pad,
        output_file=config.output_file,
        segmentation_files=segmentation_files,
    )
