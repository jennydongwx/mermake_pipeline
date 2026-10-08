if not ASSIGNMENT_CONFIG:
    raise WorkflowError("assignment_config must point to a Module 5 TOML file")

rule molecule_assignment:
    input:
        segmentation=rules.stitch_segmentation.output.segmentation,
        decoded=expand(
            OUT + "/decoding/" + DECODING_GENE_SET + "/decodedNew_{fov}.npz",
            fov=FOVS,
        ),
        settings=ASSIGNMENT_CONFIG
    output:
        counts=expand(OUT + "/assignment/{fov}" + ASSIGNMENT_SUFFIX + ".csv", fov=FOVS),
        molecules=expand(
            OUT + "/assignment/parquet/{fov}" + ASSIGNMENT_SUFFIX + ".parquet",
            fov=FOVS,
        )
    params:
        launcher=WINDOWS_REPO + "/workflow/scripts/run_assignment.cmd",
        windows_config=WINDOWS_REPO + "/" + ASSIGNMENT_CONFIG.replace("\\", "/"),
        windows_stitched=WINDOWS_REPO + "/" + OUT + "/stitching/imfsegm.npz",
        windows_decoded=WINDOWS_REPO + "/" + OUT + "/decoding/" + DECODING_GENE_SET,
        windows_output=WINDOWS_REPO + "/" + OUT + "/assignment",
        library_suffix=ASSIGNMENT_SUFFIX,
        fovs=FOVS
    script:
        "../scripts/05_molecule_assignment.py"
