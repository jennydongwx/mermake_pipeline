"""Module 4: stitch per-FOV segmentations into a tissue mosaic."""
from __future__ import annotations

import glob
import os
import pickle
import zipfile
from pathlib import Path
from typing import Any, Iterable, Optional, Union

import numpy as np
from scipy.spatial import KDTree
from tqdm.auto import tqdm

from .helpers.ioMicroS6A import (
    change_pos,
    choose_bigger_cell,
    find_neighbors,
    get_drift_edge,
    get_pos,
    get_tzxy_added,
)
from .spatial_helpers import fov_name, orient_fov


def validate_stitched_archive(
    path: Union[str, os.PathLike],
    *,
    expected_files: Optional[Iterable[Union[str, os.PathLike]]] = None,
) -> dict[str, Any]:
    """Validate the persisted Module 4 payload and return concise metrics."""
    required = {"coordsf", "resc", "pix_size", "segm_fls", "imfsegm"}
    with np.load(path, allow_pickle=True) as archive:
        missing = required.difference(archive.files)
        if missing:
            raise ValueError(f"Stitched archive is missing keys: {sorted(missing)}")
        coords = np.asarray(archive["coordsf"])
        files = np.asarray(archive["segm_fls"]).astype(str)
        mosaic = np.asarray(archive["imfsegm"])
        resc = np.asarray(archive["resc"])
        pixel_size = float(archive["pix_size"])
    if mosaic.ndim != 3 or not np.issubdtype(mosaic.dtype, np.integer):
        raise ValueError("imfsegm must be a 3D integer label volume")
    if coords.shape != (len(files), 4):
        raise ValueError("coordsf must have one [xmin, xmax, ymin, ymax] row per FOV")
    if resc.shape != (3,) or np.any(resc <= 0) or pixel_size <= 0:
        raise ValueError("resc and pix_size must be positive")
    if np.any(coords < 0) or np.any(coords[:, 0] >= coords[:, 1]) or np.any(coords[:, 2] >= coords[:, 3]):
        raise ValueError("coordsf contains invalid bounds")
    if np.any(coords[:, 1] > mosaic.shape[1]) or np.any(coords[:, 3] > mosaic.shape[2]):
        raise ValueError("coordsf extends beyond imfsegm")
    if np.any(mosaic < 0):
        raise ValueError("imfsegm contains negative labels")
    if expected_files is not None:
        expected = [str(Path(item)) for item in expected_files]
        if [str(Path(item)) for item in files] != expected:
            raise ValueError("segm_fls does not match the declared input order")
    return {
        "shape": tuple(int(value) for value in mosaic.shape),
        "fovs": len(files),
        "labels": int(np.count_nonzero(np.unique(mosaic))),
        "nonzero_voxels": int(np.count_nonzero(mosaic)),
    }


def stitch_set(
    *,
    set_name: str,
    segmentation_folder: Union[str, os.PathLike],
    raw_folder: Union[str, os.PathLike],
    raw_pixel_size_zxy: tuple[float, float, float] = (0.4, 0.108333, 0.108333),
    refine: bool = True,
    niter: int = 10,
    pad: int = 100,
    output_file: Optional[Union[str, os.PathLike]] = None,
    segmentation_files: Optional[Iterable[Union[str, os.PathLike]]] = None,
    fitting_folder: Optional[Union[str, os.PathLike]] = None,
) -> dict[str, Any]:
    """Stitch all valid segmentation archives belonging to one tissue set."""
    folder = Path(segmentation_folder)
    if segmentation_files is None:
        files = np.sort(glob.glob(str(folder / f"*{set_name}*_segm.npz")))
    else:
        files = np.asarray(sorted(str(Path(path)) for path in segmentation_files))
        wrong_set = [path for path in files if set_name not in Path(path).name]
        if wrong_set:
            raise ValueError(f"Segmentation files do not belong to {set_name}: {wrong_set}")
    files = files[np.array([zipfile.is_zipfile(path) for path in files])]
    if not len(files):
        raise FileNotFoundError(f"No segmentations for {set_name} in {folder}")

    positions = []
    for segmentation_file in tqdm(files, desc="Stage positions"):
        fov, tag, _ = os.path.basename(segmentation_file).split("--")
        positions.append(get_pos(os.path.join(raw_folder, tag, f"{fov}.zarr")))
    positions = np.asarray(positions)
    np.savez(folder / f"pos_um_fovs--{set_name}.npz", pos=positions, fls=files)

    with np.load(files[0]) as data:
        sample = data["segm"]
        original = np.asarray(data["shape"])
    resc = original / np.asarray(sample.shape)
    positions = np.rint(positions / (np.asarray(raw_pixel_size_zxy) * resc)[1:]).astype(int)
    positions -= positions.min(0)

    if refine:
        edges: dict[tuple[int, int], np.ndarray] = {}
        neighbor_pairs = list(find_neighbors(positions, sxy=sample.shape[1:], th=0.03))
        if neighbor_pairs and fitting_folder is None:
            raise ValueError("fitting_folder is required when positional refinement finds neighbors")
        for left, right in tqdm(neighbor_pairs, desc="Drift"):
            try:
                shift = get_drift_edge(
                    left,
                    right,
                    pos_pix=positions,
                    resc=resc,
                    segm_fls=files,
                    save_folder=str(fitting_folder),
                    pd=50,
                    plt_val=False,
                )
            except Exception as error:
                raise RuntimeError(
                    f"Failed to refine neighboring FOVs {fov_name(files[left])} and "
                    f"{fov_name(files[right])}: {error}"
                ) from error
            if not np.all(np.isfinite(shift)):
                raise RuntimeError(
                    f"Non-finite refinement shift for {fov_name(files[left])} and "
                    f"{fov_name(files[right])}: {shift}"
                )
            edges[left, right] = np.asarray(shift)
            edges[right, left] = -np.asarray(shift)

        if edges:
            refined = positions.astype(float)
            float_edges = {key: value.astype(float) for key, value in edges.items()}
            for _ in range(niter):
                for order in (np.arange(len(positions)), np.arange(len(positions))[::-1]):
                    added: list[int] = []
                    for index in order:
                        change_pos(
                            index,
                            get_tzxy_added(index, added, float_edges),
                            refined,
                            float_edges,
                        )
                        added.append(index)
            difference = refined - positions
            same = np.flatnonzero(np.all(difference == 0, 1))
            changed = ~np.all(difference == 0, 1)
            if np.any(changed) and len(same):
                count = min(5, int(changed.sum()))
                _, neighbors = KDTree(positions[changed]).query(positions[same], k=count)
                if count == 1:
                    neighbors = neighbors[:, None]
                refined[same] += np.mean(difference[changed][neighbors], 1)
            positions = np.rint(refined).astype(int)
            positions -= positions.min(0)
        else:
            print("No overlapping FOV neighbors found; retaining stage positions.")
        with (folder / f"dic_drift_edges_{set_name}.pkl").open("wb") as handle:
            pickle.dump(edges, handle)

    oriented_shape = np.asarray(sample.shape)[[0, 2, 1]]
    shape = (int(oriented_shape[0]),) + tuple(
        (positions.max(0) + oriented_shape[1:] + 1).astype(int)
    )
    mosaic = np.zeros(shape, np.int32)
    coordinates = []
    for index, segmentation_file in enumerate(tqdm(files, desc=f"Stitch {set_name}")):
        x_min, y_min = positions[index]
        with np.load(segmentation_file) as data:
            current = orient_fov(data["segm"].astype(np.int32))
        current[current > 0] += int(fov_name(segmentation_file).split("_")[-1]) * 100000
        _, x_size, y_size = current.shape
        x_max, y_max = x_min + x_size, y_min + y_size
        outer_x_min, outer_x_max = max(x_min - pad, 0), min(x_max + pad, mosaic.shape[1])
        outer_y_min, outer_y_max = max(y_min - pad, 0), min(y_max + pad, mosaic.shape[2])
        extended, center = choose_bigger_cell(
            mosaic[:, x_min:x_max, y_min:y_max].copy(),
            current,
            mosaic[:, outer_x_min:outer_x_max, outer_y_min:outer_y_max].copy(),
            resc__=3,
        )
        mosaic[:, outer_x_min:outer_x_max, outer_y_min:outer_y_max] = extended
        mosaic[:, x_min:x_max, y_min:y_max] = center
        coordinates.append([x_min, x_max, y_min, y_max])

    coordinates_array = np.asarray(coordinates)
    output = Path(output_file) if output_file else folder / f"imfsegmV1--{set_name}.npz"
    output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        output,
        coordsf=coordinates_array,
        resc=resc,
        pix_size=raw_pixel_size_zxy[-1] * resc[-1],
        segm_fls=files,
        imfsegm=mosaic,
    )
    validate_stitched_archive(output, expected_files=files)
    return {
        "imfsegm": mosaic,
        "coordsf": coordinates_array,
        "segm_fls": files,
        "resc": resc,
        "save_file": str(output),
    }

