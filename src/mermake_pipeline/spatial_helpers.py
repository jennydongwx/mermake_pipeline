"""Shared FOV and NPZ helpers for segmentation, stitching, and assignment."""
from __future__ import annotations

import glob
import os
import re
from pathlib import Path
from typing import Any, Iterable, Mapping, Optional, Sequence, Union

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



# FOV selections shared by segmentation and decoding (see parse_fov_spec).
FovSpec = Union[str, int, Sequence[Union[int, str]], Mapping[str, Any]]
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


def resolve_set_specs(
    spec: FovSpec,
    *,
    isets: Optional[Iterable[int]] = None,
    configured_isets: Sequence[int] = (),
    default_isets: Sequence[int] = (),
) -> dict[int, FovSpec]:
    """Map each tissue set to its FOV selection.

    ``spec`` is one selection for every set, or a ``{"setN": selection}``
    table. Sets come from ``isets`` (command line), else ``configured_isets``,
    else the table's sets, else ``default_isets``.
    """
    if isinstance(spec, Mapping):
        table = {}
        for key, value in spec.items():
            match = re.fullmatch(r"set(\d+)", str(key))
            if not match:
                raise ValueError(f"fovs table keys must look like set1, set2; got {key!r}")
            table[int(match.group(1))] = value
        chosen = tuple(isets) if isets else (tuple(configured_isets) or tuple(sorted(table)))
        missing = [iset for iset in chosen if iset not in table]
        if missing:
            raise ValueError(f"fovs has no entry for set(s) {missing}")
        return {iset: table[iset] for iset in chosen}
    chosen = tuple(isets) if isets else (tuple(configured_isets) or tuple(default_isets))
    if not chosen:
        raise ValueError("No tissue sets selected")
    return {iset: spec for iset in chosen}


def choose_fovs(available: Mapping[int, str], spec: FovSpec, iset: int, where: str = "the data") -> list[str]:
    """Apply one set's selection to its available FOVs ({FOV number: name})."""
    parsed = parse_fov_spec(spec)
    if parsed is None:
        return [available[n] for n in sorted(available)]
    numbers, names = parsed
    wrong_set = sorted(name for name in names if fov_set_number(name) != iset)
    if wrong_set:
        raise ValueError(f"FOVs {wrong_set} are not in set{iset}")
    by_name = {name: number for number, name in available.items()}
    missing = sorted(numbers - set(available)) + sorted(names - set(by_name))
    if missing:
        raise ValueError(f"set{iset}: FOVs not found in {where}: {missing}")
    wanted = numbers | {by_name[name] for name in names}
    return [available[n] for n in sorted(wanted)]


def fitted_fovs(folder: Union[str, os.PathLike], iset: int) -> dict[int, str]:
    """FOVs of one tissue set with fits in ``folder``, keyed by FOV number."""
    found = {}
    for name in discover_fovs(folder, iset):
        match = re.fullmatch(rf"Conv_zscan{iset}_(\d+)", name)
        if match:
            found[int(match.group(1))] = name
    return found
