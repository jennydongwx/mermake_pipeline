rule single_molecule:
    input:
        molecules=expand(
            OUT + "/assignment/parquet/{fov}" + ASSIGNMENT_SUFFIX + ".parquet",
            fov=FOVS,
        )
    output:
        molecules=OUT + "/single_molecule/" + SAMPLE + ".parquet",
        chunks=directory(OUT + "/single_molecule/chunks")
    params:
        sample=SAMPLE,
        fovs=FOVS
    script:
        "../scripts/07_single_molecule.py"
