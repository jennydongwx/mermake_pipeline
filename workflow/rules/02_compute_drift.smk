rule compute_drift:
    input:
        dapi=rules.fitting.output.dapi,
        fitting_validated=rules.validate_fitting.output.report
    output:
        drift=OUT + "/drift/{fov}/drift.pkl"
    params:
        hybes=HYBES,
        reference_round=REF
    script:
        "../scripts/compute_drift.py"
