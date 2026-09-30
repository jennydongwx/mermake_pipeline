# Real MERMAKE Windows fitting test

Work-in-progress integration harness, not a completed production module.
The local TOMLs and generated manifest are intentionally excluded from Git.
Supply `test_mermake.toml` locally and run `mermake_probe.py prepare` before
using this workstation-specific test. Review its hardcoded paths first.

Requested FOV: Conv_zscan1_074; GPU: 0; selected rounds: R0-R15 set1.
The source TOML selects set4; the user confirmed changing the test copy to set1.
The original source TOML and installed MERMAKE implementation remain unchanged.
The current module split supersedes the original fitting-and-drift test:
see `docs/fitting-and-drift.md`. Fitting validation excludes all drift files.

`mermake_probe.py prepare`, run in Windows `mermake_w_drift`, discovers the
selected images using MERMAKE's own folder filter, verifies all sixteen
rounds and image shapes, and generates `test_mermake_set1.toml` and
`mermake_manifest.json`. It changes only the round selection, test output
folder, single-FOV range, drift filename, and redo setting. The test uses
`trick.pkl` as an internal-drift skip sentinel, never as a scientific output.

Run from WSL at `/mnt/d/mermake_pipeline` after preparation:

```bash
~/.venvs/mermake-snakemake/bin/snakemake -s tests/interop/mermake.smk --cores 1 --resources gpu=1 --printshellcmds --keep-incomplete
```

A permanent WSL environment was created at `~/.venvs/mermake-snakemake` with
Python 3.10, Snakemake 7.32.4 and PuLP 2.7.0, matching the successful bridge
test. The first fitting run was launched using the identical temporary
environment. A newer Python/Snakemake migration remains a separate step.

The Windows launcher runs `python -m mermake --gpu 0` in the existing Windows
environment. Logs go to `results/mermake_test/mermake.log`. After exit, it
checks every expected NPZ array, and only then writes
`validated.json`. Snakemake declares the actual fitting products as outputs.

This is a workstation-specific integration test, not a production wrapper:
NAS inputs are preflighted from Windows and recorded in a manifest, but not
mounted/tracked as Snakemake input paths. It does not detect raw data changes.
Do not rerun it with changed scientific parameters into an existing test
output directory: MERMAKE can reuse existing files irrespective of parameter
changes. Use a separate fresh output directory for a different experiment.

GPU resource limits apply only to this Snakemake invocation; they do not
reserve GPU memory against unrelated Windows processes.
