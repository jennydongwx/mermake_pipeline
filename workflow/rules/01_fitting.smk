# Fitting only. Preserve DAPI features for the separate compute_drift module.
rule fitting:
    input:
        images=expand(RAW + "/{hybe}/{{fov}}.zarr", hybe=HYBES)
    output:
        dapi=expand(OUT + "/fitting/{{fov}}--{hybe}--dapiFeatures.npz", hybe=HYBES),
        fits=expand(OUT + "/fitting/{{fov}}--{hybe}--col{color}__Xhfits.npz", hybe=HYBES, color=COLORS)
    params:
        hybes=HYBES,
        colors=COLORS,
        mermake_version="0.0.72"
    script:
        "../scripts/01_fitting.py"
