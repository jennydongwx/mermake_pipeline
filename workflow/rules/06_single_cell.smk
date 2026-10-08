rule single_cell:
    input:
        counts=expand(OUT + "/assignment/{fov}" + ASSIGNMENT_SUFFIX + ".csv", fov=FOVS)
    output:
        adata=OUT + "/single_cell/" + SAMPLE + ".h5ad"
    params:
        sample=SAMPLE,
        fovs=FOVS
    script:
        "../scripts/06_single_cell.py"
