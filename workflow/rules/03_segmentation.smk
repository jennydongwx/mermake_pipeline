rule segmentation:
    input:
        image=RAW + "/" + REF + "/{fov}.zarr"
    output:
        segmentation=OUT + "/segmentation/{fov}--" + REF + "--dapi_segm.npz"
    params:
        reference_round=REF,
        cellpose_major=2
    script:
        "../scripts/03_segmentation.py"
