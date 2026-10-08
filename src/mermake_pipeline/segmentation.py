"""Module 3: Cellpose segmentation of one reference-round DAPI volume per FOV."""
from __future__ import annotations

import os
from pathlib import Path
from typing import Any, Iterable, Optional, Union

import cv2
import numpy as np
from tqdm.auto import tqdm

from .helpers.ioMicroS6A import full_deconv, read_im
from .spatial_helpers import fov_set_number, load_npz


def reference_round_from_drift(
    decoded_folder: Union[str, os.PathLike],
    reference_fov: str,
) -> str:
    """Read the reference-round tag saved at the end of a drift payload."""
    drift_file = Path(decoded_folder) / f"driftNew_{reference_fov}--.pkl"
    payload = np.load(drift_file, allow_pickle=True)
    return str(payload[-1])


def segment_single_fov(
    fov: str,
    *,
    data_folder: Union[str, os.PathLike],
    segmentation_folder: Union[str, os.PathLike],
    flat_field_file: Union[str, os.PathLike],
    psf_file: Union[str, os.PathLike],
    reference_round: Optional[str] = None,
    decoded_folder: Optional[Union[str, os.PathLike]] = None,
    reference_fov: Optional[str] = None,
    redo: bool = False,
    update_existing_shape: bool = True,
    model: Any = None,
    resc: int = 3,
) -> str:
    """Segment a single FOV using the shared reference DAPI round."""
    iset = fov_set_number(fov)
    if reference_round is None:
        if decoded_folder is None or reference_fov is None:
            raise ValueError(
                "Provide reference_round, or both decoded_folder and reference_fov"
            )
        reference_round = reference_round_from_drift(decoded_folder, reference_fov)
    base_round = reference_round.rsplit("_set", 1)[0]
    set_round = f"{base_round}_set{iset}"
    reference_image = Path(data_folder) / set_round / fov
    output_folder = Path(segmentation_folder)
    output_folder.mkdir(parents=True, exist_ok=True)
    output = output_folder / f"{fov}--{set_round}--dapi_segm.npz"

    if output.exists() and not redo:
        if update_existing_shape:
            shape = np.asarray(read_im(str(reference_image))[-1].shape)
            saved = load_npz(output)
            if "shape" not in saved or not np.array_equal(saved["shape"], shape):
                saved["shape"] = shape
                np.savez_compressed(output, **saved)
        return str(output)

    from cellpose import models

    image = np.asarray(read_im(str(reference_image))[-1], dtype=np.float32)
    with np.load(flat_field_file) as data:
        flat = cv2.blur(data["im"], (20, 20))
    flat = flat / np.median(flat)
    deconvolved = full_deconv(
        image / flat,
        s_=300,
        pad=100,
        psf=np.load(psf_file, allow_pickle=True),
        parameters={"method": "wiener", "beta": 0.01, "niter": 50},
        gpu=True,
        force=True,
    )
    model = model or models.Cellpose(gpu=True, model_type="nuclei")
    masks, *_ = model.eval(
        np.clip(deconvolved[:, ::resc, ::resc] / 30000, 0, 1),
        channels=[0, 0],
        diameter=30,
        flow_threshold=-10,
        cellprob_threshold=-10,
        min_size=5000,
        do_3D=True,
        anisotropy=1.0,
        stitch_threshold=0.05,
        normalize=True,
    )
    np.savez_compressed(output, segm=masks, shape=np.asarray(image.shape))
    return str(output)


def segment_fovs(fovs: Iterable[str], **kwargs: Any) -> list[str]:
    """Segment FOVs serially while reusing one GPU Cellpose model."""
    from cellpose import models

    model = models.Cellpose(gpu=True, model_type="nuclei")
    return [
        segment_single_fov(fov, model=model, **kwargs)
        for fov in tqdm(fovs, desc="Segment FOVs")
    ]

