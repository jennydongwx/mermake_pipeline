rule decoding:
    input:
        fits=rules.fitting.output.fits,
        fitting_validated=rules.validate_fitting.output.report,
        drift=rules.compute_drift.output.drift,
        codebook=config["codebook"]
    output:
        decoded=OUT + "/decoding/decodedNew_{fov}.npz"
    params:
        reference_round=REF,
        hybes=HYBES,
        colors=COLORS
    script:
        "../scripts/03_decoding.py"
