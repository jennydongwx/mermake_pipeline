"""Module 5: assign decoded molecules to stitched cell segmentations."""
from __future__ import annotations

import os
from pathlib import Path
from typing import Any, Union

import numpy as np
import pandas as pd
from scipy.spatial import KDTree

from .helpers.ioMicroS6A import expand_segmentation
from .spatial_helpers import fov_name


def process_single_fov(
    fov: str,
    *,
    segm_fls: np.ndarray,
    coordsf: np.ndarray,
    imfsegm: np.ndarray,
    set_name: str,
    decoded_folder: Union[str, os.PathLike],
    save_folder: Union[str, os.PathLike],
    library_suffix: str = "_RNAs0",
    score_th: float = -1.5,
    th_volume: int = 2000,
    expansion: int = 9,
    redo: bool = False,
) -> dict[str, Any]:
    """Assign one FOV's decoded spots to cells in a stitched mosaic."""
    names = np.array([fov_name(path) for path in segm_fls])
    matches = np.flatnonzero(names == fov)
    if len(matches) != 1:
        raise ValueError(f"Expected one segmentation for {fov}, found {len(matches)}")
    index = int(matches[0])
    x_min, x_max, y_min, y_max = np.asarray(coordsf[index], int)

    decoded_file = Path(decoded_folder) / f"decodedNew_{fov}.npz"
    with np.load(decoded_file, allow_pickle=True) as data:
        keep = data["scoreA"] > score_th
        points = data["X3d"][keep]
        genes = data["icodesN"][keep]
        gene_names = data["gns_names"]

    unique_rows, unique_indices = np.unique(
        np.concatenate([points, genes[:, np.newaxis]], axis=-1),
        axis=0,
        return_index=True,
    )
    del unique_rows
    points = points[unique_indices]
    genes = genes[unique_indices]

    with np.load(segm_fls[index]) as data:
        segmentation_shape = np.asarray(data["segm"].shape)
        original_shape = np.asarray(data["shape"], float)
    resc = original_shape / segmentation_shape
    raw = np.rint(points[:, :3] / resc).astype(int)
    local = np.column_stack(
        [raw[:, 0], segmentation_shape[2] - 1 - raw[:, 2], raw[:, 1]]
    )
    global_pixels = local + [0, x_min, y_min]
    nuclei = np.array(imfsegm[:, x_min:x_max, y_min:y_max], copy=True)

    if th_volume:
        labels, volumes = np.unique(nuclei, return_counts=True)
        nuclei[np.isin(nuclei, labels[(labels != 0) & (volumes < th_volume)])] = 0
    valid = np.all((local >= 0) & (local < np.asarray(nuclei.shape)), 1)
    valid &= np.all((global_pixels >= 0) & (global_pixels < np.asarray(imfsegm.shape)), 1)
    local, global_pixels, points, genes = (
        local[valid], global_pixels[valid], points[valid], genes[valid]
    )

    coordinates = np.asarray(coordsf, dtype=float)
    centers = np.column_stack(
        [
            (coordinates[:, 0] + coordinates[:, 1]) / 2,
            (coordinates[:, 2] + coordinates[:, 3]) / 2,
        ]
    )
    _, nearest_fov = KDTree(centers).query(global_pixels[:, 1:3])
    owned = nearest_fov == index
    local, global_pixels, points, genes = (
        local[owned], global_pixels[owned], points[owned], genes[owned]
    )

    inside = (nuclei[tuple(local.T)] > 0).astype(float)
    assigned = (expand_segmentation(nuclei, expansion) if expansion else nuclei)[tuple(local.T)]
    microns = global_pixels * (np.array((0.4, 0.108333, 0.108333)) * resc)[[0, 2, 1]]
    features = np.column_stack(
        [
            points,
            genes,
            assigned,
            np.full(len(assigned), int(fov.split("_")[-1])),
            np.full(len(assigned), int(set_name.split("_set")[-1])),
            inside,
            microns,
        ]
    )
    header = np.array(
        [
            "z", "x", "y", "igene", "cell_id", "ifov", "iset", "in_nuc",
            "z_um_mosaic", "x_um_mosaic", "y_um_mosaic",
        ]
    )

    destination = Path(save_folder)
    parquet_folder = destination / "parquet"
    destination.mkdir(parents=True, exist_ok=True)
    parquet_folder.mkdir(parents=True, exist_ok=True)

    columns = {value: index for index, value in enumerate(header)}
    frame = pd.DataFrame(
        {
            "iGene": features[:, columns["igene"]].astype(int),
            "X": features[:, columns["x_um_mosaic"]],
            "Y": features[:, columns["y_um_mosaic"]],
            "Z": features[:, columns["z_um_mosaic"]],
            "Cell ID": features[:, columns["cell_id"]].astype(np.int64),
        }
    )
    frame["Gene"] = frame["iGene"].map(dict(enumerate(gene_names)))

    # The CSV is the cell-by-gene matrix used by downstream single-cell
    # processing. Cell ID 0 represents molecules outside an assigned cell and
    # remains available in the molecule-level Parquet only.
    assigned_frame = frame[frame["Cell ID"] > 0]
    counts = pd.crosstab(assigned_frame["Cell ID"], assigned_frame["Gene"])
    ordered_genes = [str(name) for name in gene_names]
    counts = counts.reindex(columns=ordered_genes, fill_value=0)
    counts.index.name = "Cell ID"
    csv_file = destination / f"{fov}{library_suffix}.csv"
    if redo or not csv_file.exists():
        counts.to_csv(csv_file)

    parquet_file = parquet_folder / f"{fov}{library_suffix}.parquet"
    if redo or not parquet_file.exists():
        frame.to_parquet(parquet_file, index=False)
    return {"fov": fov, "csv": str(csv_file), "parquet": str(parquet_file)}

