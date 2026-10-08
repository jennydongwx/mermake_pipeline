"""Configuration and calibration orchestration for Module 3 segmentation."""
from __future__ import annotations

from dataclasses import asdict, dataclass, replace
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
from typing import Any, Iterable, Optional

import numpy as np

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

from .helpers.ioMicroS6A import read_im
from .segmentation import reference_image_path, segment_fovs, segment_single_fov


@dataclass(frozen=True)
class SegmentationPaths:
    data_folder: Path
    segmentation_folder: Path
    flat_field_file: Path
    psf_file: Path


@dataclass(frozen=True)
class CalibrationParameters:
    fov: str
    approval_file: Path
    force: bool = False


@dataclass(frozen=True)
class DeconvolutionParameters:
    flat_blur_size: int = 20
    size: int = 300
    pad: int = 100
    method: str = "wiener"
    beta: float = 0.01
    niter: int = 50
    gpu: bool = True
    force: bool = True


@dataclass(frozen=True)
class CellposeParameters:
    model_type: str = "nuclei"
    gpu: bool = True
    resc: int = 3
    image_scale: float = 30000
    channels: tuple[int, int] = (0, 0)
    diameter: float = 30
    flow_threshold: float = -10
    cellprob_threshold: float = -10
    min_size: int = 5000
    do_3d: bool = True
    anisotropy: float = 1.0
    stitch_threshold: float = 0.05
    normalize: bool = True


@dataclass(frozen=True)
class SegmentationRunConfig:
    source: Path
    paths: SegmentationPaths
    calibration: CalibrationParameters
    reference_round: str
    update_existing_shape: bool
    deconvolution: DeconvolutionParameters
    cellpose: CellposeParameters


def load_segmentation_config(path: Path) -> SegmentationRunConfig:
    source = Path(path)
    raw = tomllib.loads(source.read_text(encoding="utf-8-sig"))
    paths = raw["paths"]
    calibration = raw["calibration"]
    cellpose = dict(raw.get("cellpose", {}))
    if "channels" in cellpose:
        cellpose["channels"] = tuple(int(value) for value in cellpose["channels"])
    config = SegmentationRunConfig(
        source=source,
        paths=SegmentationPaths(
            data_folder=Path(paths["data_folder"]),
            segmentation_folder=Path(paths["segmentation_folder"]),
            flat_field_file=Path(paths["flat_field_file"]),
            psf_file=Path(paths["psf_file"]),
        ),
        calibration=CalibrationParameters(
            fov=calibration["fov"],
            approval_file=Path(calibration["approval_file"]),
            force=bool(calibration.get("force", False)),
        ),
        reference_round=raw["reference"]["round"],
        update_existing_shape=bool(raw.get("run", {}).get("update_existing_shape", True)),
        deconvolution=DeconvolutionParameters(**raw.get("deconvolution", {})),
        cellpose=CellposeParameters(**cellpose),
    )
    if config.cellpose.resc < 1 or config.cellpose.min_size < 0:
        raise ValueError("cellpose.resc must be positive and min_size cannot be negative")
    if len(config.cellpose.channels) != 2:
        raise ValueError("cellpose.channels must contain exactly two channel indices")
    return config


def with_overrides(
    config: SegmentationRunConfig,
    *,
    segmentation_folder: Optional[Path] = None,
    approval_file: Optional[Path] = None,
) -> SegmentationRunConfig:
    paths = replace(
        config.paths,
        segmentation_folder=segmentation_folder or config.paths.segmentation_folder,
    )
    calibration = replace(
        config.calibration,
        approval_file=approval_file or config.calibration.approval_file,
    )
    return replace(config, paths=paths, calibration=calibration)


def configuration_fingerprint(config: SegmentationRunConfig) -> str:
    """Hash scientific inputs and parameters that affect the calibration mask."""
    payload = {
        "paths": {
            "data_folder": str(config.paths.data_folder),
            "flat_field_file": str(config.paths.flat_field_file),
            "psf_file": str(config.paths.psf_file),
        },
        "fov": config.calibration.fov,
        "reference_round": config.reference_round,
        "deconvolution": asdict(config.deconvolution),
        "cellpose": asdict(config.cellpose),
    }
    encoded = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def calibration_is_current(
    config: SegmentationRunConfig,
    *,
    respect_force: bool = True,
) -> bool:
    if (respect_force and config.calibration.force) or not config.calibration.approval_file.exists():
        return False
    try:
        approval = json.loads(config.calibration.approval_file.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    return (
        approval.get("approved") is True
        and approval.get("configuration_fingerprint") == configuration_fingerprint(config)
        and Path(approval.get("segmentation_file", "")).exists()
    )


def segmentation_kwargs(config: SegmentationRunConfig) -> dict[str, Any]:
    deconv = config.deconvolution
    cellpose = config.cellpose
    return {
        "data_folder": config.paths.data_folder,
        "segmentation_folder": config.paths.segmentation_folder,
        "flat_field_file": config.paths.flat_field_file,
        "psf_file": config.paths.psf_file,
        "reference_round": config.reference_round,
        "update_existing_shape": config.update_existing_shape,
        "resc": cellpose.resc,
        "flat_blur_size": deconv.flat_blur_size,
        "deconvolution_size": deconv.size,
        "deconvolution_pad": deconv.pad,
        "deconvolution_method": deconv.method,
        "deconvolution_beta": deconv.beta,
        "deconvolution_niter": deconv.niter,
        "deconvolution_gpu": deconv.gpu,
        "deconvolution_force": deconv.force,
        "cellpose_gpu": cellpose.gpu,
        "model_type": cellpose.model_type,
        "image_scale": cellpose.image_scale,
        "channels": cellpose.channels,
        "diameter": cellpose.diameter,
        "flow_threshold": cellpose.flow_threshold,
        "cellprob_threshold": cellpose.cellprob_threshold,
        "min_size": cellpose.min_size,
        "do_3d": cellpose.do_3d,
        "anisotropy": cellpose.anisotropy,
        "stitch_threshold": cellpose.stitch_threshold,
        "normalize": cellpose.normalize,
    }


def run_segmentation(config: SegmentationRunConfig, fov: str, redo: bool = False) -> Path:
    return Path(segment_single_fov(fov, redo=redo, **segmentation_kwargs(config)))


def run_segmentations(
    config: SegmentationRunConfig,
    fovs: Iterable[str],
    redo: bool = False,
) -> list[Path]:
    """Segment several FOVs while loading Cellpose only once."""
    ordered_fovs = list(fovs)
    if not ordered_fovs:
        raise ValueError("At least one FOV is required")
    return [
        Path(output)
        for output in segment_fovs(
            ordered_fovs,
            redo=redo,
            **segmentation_kwargs(config),
        )
    ]


def review_in_napari(config: SegmentationRunConfig, segmentation_file: Path) -> None:
    """Block on a Napari review of raw reference DAPI and segmentation labels."""
    import napari

    reference = reference_image_path(
        config.calibration.fov,
        config.paths.data_folder,
        config.reference_round,
    )
    raw = np.asarray(read_im(str(reference))[-1])
    with np.load(segmentation_file) as data:
        mask = data["segm"]
    scale = tuple(np.asarray(raw.shape, dtype=float) / np.asarray(mask.shape, dtype=float))
    viewer = napari.Viewer(title=f"Segmentation calibration: {config.calibration.fov}")
    viewer.add_image(raw, name="Reference DAPI", colormap="gray")
    viewer.add_labels(mask, name="Cellpose nuclei", scale=scale, opacity=0.5)
    viewer.dims.ndisplay = 2
    print("Inspect the raw DAPI and Cellpose labels in Napari, then close the window.")
    napari.run()


def write_approval(config: SegmentationRunConfig, segmentation_file: Path) -> Path:
    approval = config.calibration.approval_file
    approval.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "approved": True,
        "approved_at": datetime.now(timezone.utc).isoformat(),
        "calibration_fov": config.calibration.fov,
        "reference_round": config.reference_round,
        "segmentation_file": str(segmentation_file.resolve()),
        "configuration_fingerprint": configuration_fingerprint(config),
    }
    temporary = approval.with_suffix(approval.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    temporary.replace(approval)
    return approval

