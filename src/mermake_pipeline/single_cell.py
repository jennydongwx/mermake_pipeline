"""Module 6: build tissue-level AnnData objects from Module 5 count tables."""
from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path
from typing import Optional

import anndata as ad
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.sparse import coo_matrix, hstack
from skimage.measure import regionprops_table

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib


@dataclass(frozen=True)
class PanelConfig:
    name: str
    assignment_folder: Path
    suffix: str


@dataclass(frozen=True)
class SingleCellConfig:
    source: Path
    stitched_file: Path
    output_file: Path
    sample: str
    tissue_iset: int
    fovs: tuple[str, ...]
    panels: tuple[PanelConfig, ...]
    raw_pixel_size_zxy: tuple[float, float, float]
    n_jobs: int
    backend: str
    verbose: int
    redo: bool


def load_single_cell_config(path: Path) -> SingleCellConfig:
    source = Path(path)
    raw = tomllib.loads(source.read_text(encoding="utf-8-sig"))
    paths = raw["paths"]
    run = raw["run"]
    spatial = raw.get("spatial", {})
    execution = raw.get("execution", {})
    fovs = tuple(str(value) for value in run["fovs"])
    panels = tuple(
        PanelConfig(
            name=str(panel["name"]),
            assignment_folder=Path(panel["assignment_folder"]),
            suffix=str(panel.get("suffix", "")),
        )
        for panel in raw["panels"]
    )
    if not fovs or len(set(fovs)) != len(fovs):
        raise ValueError("run.fovs must be a nonempty list without duplicates")
    if not panels or len({panel.name for panel in panels}) != len(panels):
        raise ValueError("panels must be nonempty and have unique names")
    pixel_size = tuple(float(value) for value in spatial.get(
        "raw_pixel_size_zxy", (0.4, 0.108333, 0.108333)
    ))
    if len(pixel_size) != 3 or any(value <= 0 for value in pixel_size):
        raise ValueError("spatial.raw_pixel_size_zxy must contain three positive values")
    return SingleCellConfig(
        source=source,
        stitched_file=Path(paths["stitched_file"]),
        output_file=Path(paths["output_file"]),
        sample=str(run["sample"]),
        tissue_iset=int(run["tissue_iset"]),
        fovs=fovs,
        panels=panels,
        raw_pixel_size_zxy=pixel_size,
        n_jobs=int(execution.get("n_jobs", 1)),
        backend=str(execution.get("backend", "threading")),
        verbose=int(execution.get("verbose", 10)),
        redo=bool(run.get("redo", False)),
    )


def with_single_cell_overrides(
    config: SingleCellConfig,
    *,
    stitched_file: Optional[Path] = None,
    output_file: Optional[Path] = None,
    fovs: Optional[list[str]] = None,
    assignment_folder: Optional[Path] = None,
) -> SingleCellConfig:
    panels = config.panels
    if assignment_folder is not None:
        if len(panels) != 1:
            raise ValueError("--assignment-folder requires a single configured panel")
        panels = (replace(panels[0], assignment_folder=assignment_folder),)
    return replace(
        config,
        stitched_file=stitched_file or config.stitched_file,
        output_file=output_file or config.output_file,
        fovs=tuple(fovs) if fovs else config.fovs,
        panels=panels,
    )


def segmentation_observations(config: SingleCellConfig) -> pd.DataFrame:
    """Compute the shared cell index and morphology from the stitched mosaic."""
    with np.load(config.stitched_file, allow_pickle=False) as archive:
        mosaic = np.asarray(archive["imfsegm"])
        resc = np.asarray(archive["resc"], dtype=float)
    if mosaic.ndim != 3 or resc.shape != (3,):
        raise ValueError("stitched segmentation must contain 3D imfsegm and length-3 resc")
    props = regionprops_table(mosaic, properties=("label", "area", "centroid"))
    cell_ids = np.asarray(props["label"], dtype=np.int64)
    centroids_px = np.column_stack([
        props["centroid-0"], props["centroid-1"], props["centroid-2"]
    ]).astype(np.float64)
    volumes = np.asarray(props["area"], dtype=np.int64)
    voxel_size = (np.asarray(config.raw_pixel_size_zxy) * resc)[[0, 2, 1]]
    centroids_um = centroids_px * voxel_size
    names = [f"Conv_zscan{config.tissue_iset}__{cell_id}" for cell_id in cell_ids]
    obs = pd.DataFrame(
        {
            "sample": config.sample,
            "iset": np.full(cell_ids.size, config.tissue_iset, dtype=np.int32),
            "cell_id": cell_ids,
            "ifovcell": (cell_ids // 100_000).astype(np.int32),
            "local_cell_id": (cell_ids % 100_000).astype(np.int32),
            "volume_voxels": volumes,
            "volume_um3": volumes.astype(float) * np.prod(voxel_size),
            "z_um_mosaic": centroids_um[:, 0],
            "x_um_mosaic": centroids_um[:, 1],
            "y_um_mosaic": centroids_um[:, 2],
        },
        index=pd.Index(names, name="cell_name"),
    )
    if obs.index.has_duplicates or obs["cell_id"].duplicated().any():
        raise ValueError("stitched segmentation contains duplicate cell IDs")
    return obs


def _read_count_table(path: Path, expected_genes: tuple[str, ...]):
    frame = pd.read_csv(path, index_col="Cell ID")
    genes = tuple(str(column) for column in frame.columns)
    if genes != expected_genes:
        raise ValueError(f"{path}: gene columns differ from the panel's first FOV")
    if frame.index.has_duplicates:
        frame = frame.groupby(level=0, sort=False).sum()
    values = frame.to_numpy()
    if not np.issubdtype(values.dtype, np.number) or np.any(values < 0):
        raise ValueError(f"{path}: counts must be nonnegative numbers")
    rows, columns = np.nonzero(values)
    return (
        frame.index.to_numpy(dtype=np.int64)[rows],
        columns.astype(np.int64),
        values[rows, columns].astype(np.int64),
    )


def build_panel_matrix(config: SingleCellConfig, panel: PanelConfig, obs: pd.DataFrame):
    files = [panel.assignment_folder / f"{fov}{panel.suffix}.csv" for fov in config.fovs]
    missing = [str(path) for path in files if not path.exists()]
    if missing:
        raise FileNotFoundError(f"Missing Module 5 count tables: {missing[:10]}")
    header = pd.read_csv(files[0], nrows=0, index_col="Cell ID")
    genes = tuple(str(column) for column in header.columns)
    if not genes or len(set(genes)) != len(genes):
        raise ValueError(f"Panel {panel.name} has empty or duplicate gene names")
    results = Parallel(
        n_jobs=config.n_jobs, backend=config.backend, verbose=config.verbose
    )(delayed(_read_count_table)(path, genes) for path in files)
    nonempty = [result for result in results if result[0].size]
    if nonempty:
        cell_ids = np.concatenate([result[0] for result in nonempty])
        gene_ids = np.concatenate([result[1] for result in nonempty])
        values = np.concatenate([result[2] for result in nonempty])
        row_ids = pd.Index(obs["cell_id"]).get_indexer(cell_ids)
        if np.any(row_ids < 0):
            unknown = np.unique(cell_ids[row_ids < 0]).tolist()
            raise ValueError(f"Panel {panel.name} contains unknown cell IDs: {unknown[:10]}")
        matrix = coo_matrix(
            (values, (row_ids, gene_ids)), shape=(len(obs), len(genes)), dtype=np.int64
        ).tocsr()
        matrix.sum_duplicates()
    else:
        matrix = coo_matrix((len(obs), len(genes)), dtype=np.int64).tocsr()
    var = pd.DataFrame(
        {"gene_name": genes, "panel": np.full(len(genes), panel.name, dtype=object)}
    )
    return matrix, var


def build_single_cell(config: SingleCellConfig) -> Path:
    if config.output_file.exists() and not config.redo:
        print(f"Output already exists; skipping: {config.output_file}")
        return config.output_file
    obs = segmentation_observations(config)
    panel_data = [build_panel_matrix(config, panel, obs) for panel in config.panels]
    var = pd.concat([item[1] for item in panel_data], ignore_index=True)
    gene_names = var["gene_name"].astype(str)
    duplicated = gene_names.duplicated(keep=False)
    feature_names = gene_names.copy()
    feature_names.loc[duplicated] = (
        var.loc[duplicated, "panel"].astype(str) + "__" + gene_names.loc[duplicated]
    )
    if feature_names.duplicated().any():
        duplicates = feature_names[feature_names.duplicated()].unique().tolist()
        raise ValueError(f"Feature names are not unique: {duplicates[:10]}")
    var.index = pd.Index(feature_names, name="feature_name")
    matrices = [item[0] for item in panel_data]
    matrix = matrices[0] if len(matrices) == 1 else hstack(matrices, format="csr")
    adata = ad.AnnData(X=matrix, obs=obs, var=var)
    adata.layers["counts"] = adata.X.copy()
    adata.obsm["X_spatial"] = obs[["x_um_mosaic", "y_um_mosaic"]].to_numpy()
    adata.obsm["X_spatial_3d"] = obs[
        ["z_um_mosaic", "x_um_mosaic", "y_um_mosaic"]
    ].to_numpy()
    adata.uns["sample"] = config.sample
    adata.uns["tissue_iset"] = config.tissue_iset
    adata.uns["panels"] = np.asarray([panel.name for panel in config.panels], dtype=str)
    adata.uns["source_fovs"] = np.asarray(config.fovs, dtype=str)
    config.output_file.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(config.output_file, compression="gzip")
    print(
        f"Saved {adata.n_obs:,} cells x {adata.n_vars:,} genes "
        f"({int(adata.X.sum()):,} transcripts) to {config.output_file}"
    )
    return config.output_file
