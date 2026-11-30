if not DECODING_CONFIG:
    raise WorkflowError("decoding_config must point to a Module 2 TOML file")

# Module 2 has two modes that write the same per-FOV outputs, so Modules 3-6
# do not care which one ran:
#   merfish - drift + combinatorial decoding (decoding_cli)
#   smfish  - drift + per-bit spot calling scored against medH (smfish_cli)
DECODING_MODE = str(config.get("decoding_mode", "merfish")).lower()
if DECODING_MODE not in {"merfish", "smfish"}:
    raise WorkflowError("decoding_mode must be 'merfish' or 'smfish'")

DECODING_DIR = OUT + "/decoding/" + DECODING_GENE_SET
WINDOWS_DECODING_DIR = WINDOWS_REPO + "/" + DECODING_DIR

if DECODING_MODE == "merfish":
    rule decoding:
        input:
            dapi=rules.fitting.output.dapi,
            fits=rules.fitting.output.fits,
            fitting_validated=rules.validate_fitting.output.report,
            settings=DECODING_CONFIG
        output:
            drift=DECODING_DIR + "/driftNew_{fov}--.pkl",
            decoded=DECODING_DIR + "/decodedNew_{fov}.npz"
        params:
            launcher=WINDOWS_REPO + "/workflow/scripts/run_decoding.cmd",
            windows_config=WINDOWS_REPO + "/" + DECODING_CONFIG.replace("\\", "/"),
            windows_fitting=WINDOWS_REPO + "/" + FITTING_OUT,
            windows_output=WINDOWS_DECODING_DIR,
            gene_set=DECODING_GENE_SET,
            iset=DECODING_ISET
        shell:
            '"/mnt/c/Windows/System32/cmd.exe" /d /c {params.launcher} '
            '"{params.windows_config}" --gene-set {params.gene_set} '
            '--fov {wildcards.fov} --iset {params.iset} '
            '"--fitting-folder={params.windows_fitting}" '
            '"--output-folder={params.windows_output}"'

else:
    SMFISH_CALIBRATION_FOVS = [str(f) for f in config.get("smfish_calibration_fovs", FOVS[:1])]
    if not SMFISH_CALIBRATION_FOVS or any(f not in FOVS for f in SMFISH_CALIBRATION_FOVS):
        raise WorkflowError("smfish_calibration_fovs must be a nonempty subset of fovs")
    SMFISH_MEDH = DECODING_DIR + "/medH_smfish.npz"

    # medH is shared by every FOV, so it is calibrated once before any FOV job.
    rule smfish_medh:
        input:
            fits=expand(FITTING_OUT + "/{fov}--{hybe}--col{color}__Xhfits.npz",
                        fov=SMFISH_CALIBRATION_FOVS, hybe=HYBES, color=COLORS),
            fitting_validated=expand(FITTING_OUT + "/{fov}.validated.json", fov=SMFISH_CALIBRATION_FOVS),
            settings=DECODING_CONFIG
        output:
            medh=SMFISH_MEDH
        params:
            launcher=WINDOWS_REPO + "/workflow/scripts/run_smfish.cmd",
            windows_config=WINDOWS_REPO + "/" + DECODING_CONFIG.replace("\\", "/"),
            windows_fitting=WINDOWS_REPO + "/" + FITTING_OUT,
            windows_output=WINDOWS_DECODING_DIR,
            windows_medh=WINDOWS_REPO + "/" + SMFISH_MEDH,
            gene_set=DECODING_GENE_SET,
            iset=DECODING_ISET,
            calibration=" ".join("--calibration-fov " + f for f in SMFISH_CALIBRATION_FOVS)
        shell:
            '"/mnt/c/Windows/System32/cmd.exe" /d /c {params.launcher} '
            '"{params.windows_config}" --gene-set {params.gene_set} --iset {params.iset} '
            '{params.calibration} --calibrate-only '
            '"--fitting-folder={params.windows_fitting}" '
            '"--output-folder={params.windows_output}" '
            '"--medh-file={params.windows_medh}"'

    rule decoding:
        input:
            dapi=rules.fitting.output.dapi,
            fits=rules.fitting.output.fits,
            fitting_validated=rules.validate_fitting.output.report,
            medh=SMFISH_MEDH,
            settings=DECODING_CONFIG
        output:
            drift=DECODING_DIR + "/driftNew_{fov}--.pkl",
            decoded=DECODING_DIR + "/decodedNew_{fov}.npz"
        params:
            launcher=WINDOWS_REPO + "/workflow/scripts/run_smfish.cmd",
            windows_config=WINDOWS_REPO + "/" + DECODING_CONFIG.replace("\\", "/"),
            windows_fitting=WINDOWS_REPO + "/" + FITTING_OUT,
            windows_output=WINDOWS_DECODING_DIR,
            windows_medh=WINDOWS_REPO + "/" + SMFISH_MEDH,
            gene_set=DECODING_GENE_SET,
            iset=DECODING_ISET
        shell:
            '"/mnt/c/Windows/System32/cmd.exe" /d /c {params.launcher} '
            '"{params.windows_config}" --gene-set {params.gene_set} '
            '--fov {wildcards.fov} --iset {params.iset} --reuse-medh '
            '"--fitting-folder={params.windows_fitting}" '
            '"--output-folder={params.windows_output}" '
            '"--medh-file={params.windows_medh}"'
