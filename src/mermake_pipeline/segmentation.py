"""Module 3: Cellpose segmentation of one reference-round DAPI volume per FOV."""
from __future__ import annotations

import os
import time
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


def reference_image_path(
    fov: str,
    data_folder: Union[str, os.PathLike],
    reference_round: str,
) -> Path:
    """Resolve a set-specific reference image path for an FOV."""
    iset = fov_set_number(fov)
    base_round = reference_round.rsplit("_set", 1)[0]
    return Path(data_folder) / f"{base_round}_set{iset}" / fov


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
    flat_blur_size: int = 20,
    deconvolution_size: int = 300,
    deconvolution_pad: int = 100,
    deconvolution_method: str = "wiener",
    deconvolution_beta: float = 0.01,
    deconvolution_niter: int = 50,
    deconvolution_gpu: bool = True,
    deconvolution_force: bool = True,
    cellpose_gpu: bool = True,
    model_type: str = "nuclei",
    image_scale: float = 30000,
    channels: tuple[int, int] = (0, 0),
    diameter: float = 30,
    flow_threshold: float = -10,
    cellprob_threshold: float = -10,
    min_size: int = 5000,
    do_3d: bool = True,
    anisotropy: float = 1.0,
    stitch_threshold: float = 0.05,
    normalize: bool = True,
) -> str:
    """Segment a single FOV using the shared reference DAPI round."""
    if reference_round is None:
        if decoded_folder is None or reference_fov is None:
            raise ValueError(
                "Provide reference_round, or both decoded_folder and reference_fov"
            )
        reference_round = reference_round_from_drift(decoded_folder, reference_fov)
    reference_image = reference_image_path(fov, data_folder, reference_round)
    set_round = reference_image.parent.name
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

    run_started = time.perf_counter()
    models = None
    if model is None:
        stage_started = time.perf_counter()
        print(f"[{fov}] importing Cellpose", flush=True)
        from cellpose import models as cellpose_models

        models = cellpose_models
        print(
            f"[{fov}] Cellpose imported in {time.perf_counter() - stage_started:.1f}s",
            flush=True,
        )
    stage_started = time.perf_counter()
    print(f"[{fov}] loading reference DAPI", flush=True)
    image = np.asarray(read_im(str(reference_image))[-1], dtype=np.float32)
    print(f"[{fov}] image loaded in {time.perf_counter() - stage_started:.1f}s", flush=True)
    stage_started = time.perf_counter()
    with np.load(flat_field_file) as data:
        flat = cv2.blur(data["im"], (flat_blur_size, flat_blur_size))
    flat = flat / np.median(flat)
    print(
        f"[{fov}] starting deconvolution (gpu={deconvolution_gpu})",
        flush=True,
    )
    deconvolved = full_deconv(
        image / flat,
        s_=deconvolution_size,
        pad=deconvolution_pad,
        psf=np.load(psf_file, allow_pickle=True),
        parameters={
            "method": deconvolution_method,
            "beta": deconvolution_beta,
            "niter": deconvolution_niter,
        },
        gpu=deconvolution_gpu,
        force=deconvolution_force,
    )
    print(
        f"[{fov}] deconvolution finished in {time.perf_counter() - stage_started:.1f}s",
        flush=True,
    )
    stage_started = time.perf_counter()
    print(f"[{fov}] starting Cellpose (gpu={cellpose_gpu})", flush=True)
    model = model or models.Cellpose(gpu=cellpose_gpu, model_type=model_type)
    masks, *_ = model.eval(
        np.clip(deconvolved[:, ::resc, ::resc] / image_scale, 0, 1),
        channels=list(channels),
        diameter=diameter,
        flow_threshold=flow_threshold,
        cellprob_threshold=cellprob_threshold,
        min_size=min_size,
        do_3D=do_3d,
        anisotropy=anisotropy,
        stitch_threshold=stitch_threshold,
        normalize=normalize,
    )
    print(
        f"[{fov}] Cellpose finished in {time.perf_counter() - stage_started:.1f}s",
        flush=True,
    )
    stage_started = time.perf_counter()
    np.savez_compressed(output, segm=masks, shape=np.asarray(image.shape))
    print(
        f"[{fov}] saved {output} in {time.perf_counter() - stage_started:.1f}s "
        f"(total {time.perf_counter() - run_started:.1f}s)",
        flush=True,
    )
    return str(output)


def segment_fovs(fovs: Iterable[str], **kwargs: Any) -> list[str]:
    """Segment FOVs serially while reusing one GPU Cellpose model."""
    started = time.perf_counter()
    print("Importing Cellpose once for the segmentation batch", flush=True)
    from cellpose import models

    print(f"Cellpose imported in {time.perf_counter() - started:.1f}s", flush=True)
    started = time.perf_counter()
    model = models.Cellpose(
        gpu=kwargs.get("cellpose_gpu", True),
        model_type=kwargs.get("model_type", "nuclei"),
    )
    print(f"Cellpose model loaded in {time.perf_counter() - started:.1f}s", flush=True)
    return [
        segment_single_fov(fov, model=model, **kwargs)
        for fov in tqdm(fovs, desc="Segment FOVs")
    ]

