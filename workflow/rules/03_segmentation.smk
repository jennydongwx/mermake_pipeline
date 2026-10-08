if not SEGMENTATION_CONFIG:
    raise WorkflowError("segmentation_config must point to a Module 3 TOML file")

rule calibrate_segmentation:
    input:
        image=RAW + "/" + REF + "/" + SEGMENTATION_CALIBRATION_FOV + ".zarr",
        settings=SEGMENTATION_CONFIG
    output:
        approval=OUT + "/segmentation/calibration.approved.json"
    params:
        launcher=WINDOWS_REPO + "/workflow/scripts/run_segmentation.cmd",
        windows_config=WINDOWS_REPO + "/" + SEGMENTATION_CONFIG.replace("\\", "/"),
        windows_folder=WINDOWS_REPO + "/" + OUT + "/segmentation",
        windows_approval=WINDOWS_REPO + "/" + OUT + "/segmentation/calibration.approved.json"
    resources:
        gpu=1
    shell:
        '"/mnt/c/Windows/System32/cmd.exe" /d /c {params.launcher} '
        '"{params.windows_config}" calibrate '
        '"--segmentation-folder={params.windows_folder}" '
        '"--approval-file={params.windows_approval}"'

rule segmentation:
    input:
        images=expand(RAW + "/" + REF + "/{fov}.zarr", fov=FOVS),
        approval=ancient(rules.calibrate_segmentation.output.approval),
        settings=SEGMENTATION_CONFIG
    output:
        segmentations=expand(
            OUT + "/segmentation/{fov}--" + REF + "--dapi_segm.npz",
            fov=FOVS,
        )
    params:
        launcher=WINDOWS_REPO + "/workflow/scripts/run_segmentation.cmd",
        windows_config=WINDOWS_REPO + "/" + SEGMENTATION_CONFIG.replace("\\", "/"),
        windows_folder=WINDOWS_REPO + "/" + OUT + "/segmentation",
        fov_args=" ".join("--fov " + fov for fov in FOVS)
    resources:
        gpu=1
    shell:
        '"/mnt/c/Windows/System32/cmd.exe" /d /c {params.launcher} '
        '"{params.windows_config}" segment {params.fov_args} '
        '"--segmentation-folder={params.windows_folder}" '
        '"--approval-file={input.approval}"'
