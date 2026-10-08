rule single_cell:
    input:
        counts=SINGLE_CELL_COUNTS,
        segmentation=SINGLE_CELL_STITCHED,
        settings=SINGLE_CELL_CONFIG
    output:
        adata=OUT + "/single_cell/" + SAMPLE + ".h5ad"
    params:
        launcher=WINDOWS_REPO + "/workflow/scripts/run_single_cell.cmd",
        windows_config=WINDOWS_REPO + "/" + SINGLE_CELL_CONFIG.replace("\\", "/"),
        windows_stitched=WINDOWS_REPO + "/" + SINGLE_CELL_STITCHED,
        windows_output=WINDOWS_REPO + "/" + OUT + "/single_cell/" + SAMPLE + ".h5ad",
        fovs=FOVS
    script:
        "../scripts/06_single_cell.py"
