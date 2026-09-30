# Generate one isolated MERMAKE configuration and fitting job per FOV.
rule prepare_fitting_settings:
    input:
        base=MERMAKE_SETTINGS
    output:
        settings=OUT + "/settings/mermake_{fov}.toml",
        sentinel=OUT + "/fitting/trick_{fov}.pkl"
    params:
        fov_number=lambda wildcards: FOV_NUMBERS[wildcards.fov],
        hyb_range=HYBES[0] + ":" + HYBES[-1],
        windows_output=WINDOWS_REPO + "/" + OUT + "/fitting"
    script:
        "../scripts/prepare_fitting_settings.py"

rule fitting:
    input:
        images=expand(RAW + "/{hybe}/{{fov}}.zarr", hybe=HYBES),
        settings=rules.prepare_fitting_settings.output.settings,
        sentinel=rules.prepare_fitting_settings.output.sentinel
    output:
        dapi=expand(OUT + "/fitting/{{fov}}--{hybe}--dapiFeatures.npz", hybe=HYBES),
        fits=expand(OUT + "/fitting/{{fov}}--{hybe}--col{color}__Xhfits.npz", hybe=HYBES, color=COLORS)
    params:
        launcher=WINDOWS_REPO + "/workflow/scripts/run_mermake.cmd",
        windows_settings=lambda wildcards: WINDOWS_REPO + "/" + OUT + "/settings/mermake_" + wildcards.fov + ".toml"
    resources:
        gpu=1
    shell:
        '"/mnt/c/Windows/System32/cmd.exe" /d /c {params.launcher} {params.windows_settings}'

rule validate_fitting:
    input:
        dapi=rules.fitting.output.dapi,
        fits=rules.fitting.output.fits
    output:
        report=OUT + "/fitting/{fov}.validated.json"
    params:
        launcher=WINDOWS_REPO + "/workflow/scripts/run_validate_fitting.cmd",
        directory=WINDOWS_REPO + "/" + OUT + "/fitting",
        windows_report=lambda wildcards: WINDOWS_REPO + "/" + OUT + "/fitting/" + wildcards.fov + ".validated.json",
        hybes=",".join(HYBES),
        colors=",".join(COLORS),
        expected_version="0.0.73"
    shell:
        '"/mnt/c/Windows/System32/cmd.exe" /d /c {params.launcher} '
        '--directory {params.directory} --fov {wildcards.fov} '
        '--hybes {params.hybes} --colors {params.colors} '
        '--version {params.expected_version} --report {params.windows_report}'
