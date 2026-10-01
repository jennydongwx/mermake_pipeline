rule stitch_segmentation:
    input:
        segmentations=expand(OUT + "/segmentation/{fov}--" + REF + "--dapi_segm.npz", fov=FOVS),
        metadata=([config["stitch_metadata"]] if config.get("stitch_metadata") else [])
    output:
        segmentation=OUT + "/stitching/imfsegm.npz"
    params:
        reference_round=REF,
        fovs=FOVS
    script:
        "../scripts/04_stitch_segmentation.py"
