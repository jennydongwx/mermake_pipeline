rule molecule_assignment:
    input:
        segmentation=rules.stitch_segmentation.output.segmentation,
        decoded=rules.decoding.output.decoded
    output:
        counts=OUT + "/assignment/{fov}.csv",
        molecules=OUT + "/assignment/{fov}.parquet"
    params:
        reference_round=REF
    script:
        "../scripts/06_molecule_assignment.py"
