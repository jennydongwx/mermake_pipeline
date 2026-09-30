rule single_molecule:
    input:
        molecules=expand(OUT + "/assignment/{fov}.parquet", fov=FOVS)
    output:
        molecules=OUT + "/single_molecule/" + SAMPLE + ".parquet",
        chunks=directory(OUT + "/single_molecule/chunks")
    params:
        sample=SAMPLE,
        fovs=FOVS
    script:
        "../scripts/08_single_molecule.py"
