rule compute_drift:
    input:
        dapi=rules.fitting.output.dapi
    output:
        drift=OUT + "/drift/{fov}/drift.pkl"
    params:
        hybes=HYBES,
        reference_round=REF
    script:
        "../scripts/compute_drift.py"
