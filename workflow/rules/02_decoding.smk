if not DECODING_CONFIG:
    raise WorkflowError("decoding_config must point to a Module 2 TOML file")

rule decoding:
    input:
        dapi=rules.fitting.output.dapi,
        fits=rules.fitting.output.fits,
        fitting_validated=rules.validate_fitting.output.report,
        settings=DECODING_CONFIG
    output:
        drift=OUT + "/decoding/" + DECODING_GENE_SET + "/driftNew_{fov}--.pkl",
        decoded=OUT + "/decoding/" + DECODING_GENE_SET + "/decodedNew_{fov}.npz"
    params:
        launcher=WINDOWS_REPO + "/workflow/scripts/run_decoding.cmd",
        windows_config=WINDOWS_REPO + "/" + DECODING_CONFIG.replace("\\", "/"),
        windows_fitting=WINDOWS_REPO + "/" + FITTING_OUT,
        windows_output=WINDOWS_REPO + "/" + OUT + "/decoding/" + DECODING_GENE_SET,
        gene_set=DECODING_GENE_SET,
        iset=DECODING_ISET
    shell:
        '"/mnt/c/Windows/System32/cmd.exe" /d /c {params.launcher} '
        '"{params.windows_config}" --gene-set {params.gene_set} '
        '--fov {wildcards.fov} --iset {params.iset} '
        '"--fitting-folder={params.windows_fitting}" '
        '"--output-folder={params.windows_output}"'
