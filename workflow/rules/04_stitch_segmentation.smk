if not STITCHING_CONFIG:
    raise WorkflowError("stitching_config must point to a Module 4 TOML file")

rule stitch_segmentation:
    input:
        segmentations=expand(OUT + "/segmentation/{fov}--" + REF + "--dapi_segm.npz", fov=FOVS),
        dapi_features=expand(FITTING_OUT + "/{fov}--" + REF + "--dapiFeatures.npz", fov=FOVS),
        settings=STITCHING_CONFIG
    output:
        segmentation=OUT + "/stitching/imfsegm.npz"
    params:
        launcher=WINDOWS_REPO + "/workflow/scripts/run_stitching.cmd",
        windows_config=WINDOWS_REPO + "/" + STITCHING_CONFIG.replace("\\", "/"),
        windows_folder=WINDOWS_REPO + "/" + OUT + "/segmentation",
        windows_output=WINDOWS_REPO + "/" + OUT + "/stitching/imfsegm.npz"
    script:
        "../scripts/04_stitch_segmentation.py"
