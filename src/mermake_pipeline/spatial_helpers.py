"""Shared FOV and NPZ helpers for segmentation, stitching, and assignment."""
from __future__ import annotations

import glob
import os
import re
from pathlib import Path
from typing import Any, Union

import numpy as np


def fov_name(path: Union[str, os.PathLike]) -> str:
    """Return the FOV prefix from a pipeline output filename."""
    return os.path.basename(os.fspath(path)).split("--", 1)[0]


def fov_set_number(fov: str) -> int:
    """Extract the tissue-set number from ``Conv_zscan{iset}_...``."""
    match = re.match(r"^Conv_zscan(\d+)_", fov)
    if not match:
        raise ValueError(f"Cannot determine tissue set from FOV {fov!r}")
    return int(match.group(1))


def discover_fovs(folder: Union[str, os.PathLike], iset: int) -> list[str]:
    """Discover fitted FOVs for one tissue set."""
    pattern = os.path.join(os.fspath(folder), f"Conv_zscan{iset}_*--dapiFeatures.npz")
    return sorted({fov_name(path) for path in glob.glob(pattern)})


def discover_xml_fovs(
    folder_template: str,
    iset: int,
    excluded: tuple[str, ...] = (),
) -> list[str]:
    """Discover raw FOV names from a set-specific folder of XML files."""
    folder = Path(folder_template.format(iset=iset))
    excluded_names = set(excluded)
    return sorted(path.stem for path in folder.glob("Conv*.xml") if path.stem not in excluded_names)


def orient_fov(array: np.ndarray) -> np.ndarray:
    """Transform a local ``z,x,y`` label volume into mosaic orientation."""
    return array.transpose(0, 2, 1)[:, ::-1, :]


def load_npz(path: Union[str, os.PathLike]) -> dict[str, Any]:
    """Load an NPZ into memory so the underlying archive can close safely."""
    with np.load(path, allow_pickle=True) as data:
        return {key: data[key] for key in data.files}

