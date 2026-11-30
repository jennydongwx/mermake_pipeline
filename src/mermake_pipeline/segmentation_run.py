"""Configuration and calibration orchestration for Module 3 segmentation."""
from __future__ import annotations

from dataclasses import asdict, dataclass, replace
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
from typing import Any, Iterable, Optional, Sequence, Union

import numpy as np

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

from .helpers.ioMicroS6A import read_im
from .segmentation import reference_image_path, segment_fovs, segment_single_fov
from .spatial_helpers import fov_set_number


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
    # Which FOVs `segment` runs when none are named on the command line.
    # isets: tissue sets; fovs: "all", a MERMAKE-style range string such as
    # "64:120,130", a list of FOV numbers/names, or a {"setN": spec} table.
    isets: tuple[int, ...] = ()
    fovs: Any = "all"


FovSpec = Union[str, int, Sequence[Union[int, str]]]
_RANGE = re.compile(r"^(\d+)\s*:\s*(\d+)$")


def parse_fov_spec(spec: FovSpec) -> Optional[tuple[frozenset[int], frozenset[str]]]:
    """Parse an FOV selection; ``None`` means all FOVs.

    Accepts "all", inclusive ranges and numbers like MERMAKE's ``fov_range``
    ("64:120", "10:40,55,60:62"), full FOV names ("Conv_zscan1_064"), or a
    list mixing those. Numbers are the FOV numbers in the file names (064 -> 64).
    """
    items = [spec] if isinstance(spec, (str, int)) else list(spec)
    tokens: list[str] = []
    for item in items:
        if isinstance(item, bool):
            raise ValueError(f"Invalid FOV selection item: {item!r}")
        tokens.extend(part.strip() for part in str(item).split(",") if part.strip())
    if not tokens:
        raise ValueError("FOV selection is empty")
    if any(token.lower() == "all" for token in tokens):
        if len(tokens) > 1:
            raise ValueError('"all" cannot be combined with other FOVs')
        return None
    numbers: set[int] = set()
    names: set[str] = set()
    for token in tokens:
        match = _RANGE.match(token)
        if match:
            start, end = int(match.group(1)), int(match.group(2))
            if end < start:
                raise ValueError(f"FOV range {token!r} ends before it starts")
            numbers.update(range(start, end + 1))
        elif token.isdigit():
            numbers.add(int(token))
        elif token.startswith("Conv_zscan"):
            fov_set_number(token)  # validates the name
            names.add(token)
        else:
            raise ValueError(
                f"Cannot read FOV selection {token!r}; use all, 64, 64:120 or Conv_zscan1_064"
            )
    return frozenset(numbers), frozenset(names)


def _set_specs(config: SegmentationRunConfig, isets: Optional[Iterable[int]],
               fovs: Optional[FovSpec]) -> dict[int, FovSpec]:
    """Resolve which FOV spec applies to which tissue set."""
    spec = config.fovs if fovs is None else fovs
    if isinstance(spec, dict):
        table = {}
        for key, value in spec.items():
            match = re.fullmatch(r"set(\d+)", str(key))
            if not match:
                raise ValueError(f"run.fovs keys must look like set1, set2; got {key!r}")
            table[int(match.group(1))] = value
        chosen = tuple(isets) if isets else (config.isets or tuple(sorted(table)))
        missing = [iset for iset in chosen if iset not in table]
        if missing:
            raise ValueError(f"run.fovs has no entry for set(s) {missing}")
        return {iset: table[iset] for iset in chosen}
    chosen = tuple(isets) if isets else (config.isets or (fov_set_number(config.calibration.fov),))
    return {iset: spec for iset in chosen}


def discover_reference_fovs(config: SegmentationRunConfig, iset: int) -> dict[int, str]:
    """All FOVs of one tissue set in the reference-round folder, keyed by FOV number."""
    base_round = config.reference_round.rsplit("_set", 1)[0]
    folder = config.paths.data_folder / f"{base_round}_set{iset}"
    if not folder.is_dir():
        raise FileNotFoundError(f"Reference-round folder for set{iset} not found: {folder}")
    pattern = re.compile(rf"^Conv_zscan{iset}_(\d+)$")
    found: dict[int, str] = {}
    for xml in folder.glob(f"Conv_zscan{iset}_*.xml"):
        match = pattern.match(xml.stem)
        if match:
            found[int(match.group(1))] = xml.stem
    if not found:
        raise FileNotFoundError(f"No Conv_zscan{iset}_*.xml files in {folder}")
    return found


def select_fovs(
    config: SegmentationRunConfig,
    *,
    isets: Optional[Iterable[int]] = None,
    fovs: Optional[FovSpec] = None,
) -> list[str]:
    """FOV names to segment: the config's [run] selection, optionally overridden."""
    selected: list[str] = []
    for iset, spec in sorted(_set_specs(config, isets, fovs).items()):
        available = discover_reference_fovs(config, iset)
        parsed = parse_fov_spec(spec)
        if parsed is None:
            chosen = [available[n] for n in sorted(available)]
        else:
            numbers, names = parsed
            wrong_set = sorted(name for name in names if fov_set_number(name) != iset)
            if wrong_set:
                raise ValueError(f"FOVs {wrong_set} are not in set{iset}")
            by_name = {name: number for number, name in available.items()}
            missing = sorted(numbers - set(available)) + sorted(names - set(by_name))
            if missing:
                raise ValueError(f"set{iset}: FOVs not found in the reference round: {missing}")
            wanted = numbers | {by_name[name] for name in names}
            chosen = [available[n] for n in sorted(wanted)]
        no_data = [fov for fov in chosen
                   if not (reference_image_path(fov, config.paths.data_folder, config.reference_round)
                           .parent / fov.rsplit("_", 1)[-1] / "data").exists()]
        if no_data:
            raise FileNotFoundError(f"set{iset}: image data missing for {no_data[:10]}")
        selected.extend(chosen)
    return selected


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
        isets=tuple(int(value) for value in raw.get("run", {}).get("isets", ())),
        fovs=raw.get("run", {}).get("fovs", "all"),
    )
    if config.cellpose.resc < 1 or config.cellpose.min_size < 0:
        raise ValueError("cellpose.resc must be positive and min_size cannot be negative")
    if len(config.cellpose.channels) != 2:
        raise ValueError("cellpose.channels must contain exactly two channel indices")
    for spec in (config.fovs.values() if isinstance(config.fovs, dict) else [config.fovs]):
        parse_fov_spec(spec)  # fail early on a malformed selection
    _set_specs(config, None, None)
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

