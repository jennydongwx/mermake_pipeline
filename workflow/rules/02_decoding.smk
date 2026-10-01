rule decoding:
    input:
        dapi=rules.fitting.output.dapi,
        fits=rules.fitting.output.fits,
        fitting_validated=rules.validate_fitting.output.report,
        codebook=config["codebook"]
    output:
        drift=OUT + "/drift/{fov}/drift.pkl",
        decoded=OUT + "/decoding/decodedNew_{fov}.npz"
    params:
        reference_round=REF,
        hybes=HYBES,
        colors=COLORS
    script:
        "../scripts/02_decoding.py"
