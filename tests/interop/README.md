# WSL to Windows interoperability test

Verified on this workstation on 2026-09-28:

- WSL Python 3.10.12, temporary virtual environment at
  `/tmp/mermake-snakemake-interop`.
- Snakemake 7.32.4 with PuLP 2.7.0. Snakemake 8.30.0 could not be installed
  with this Python version; this is a bridge test, not the final environment.
- Both rules launched Windows Python in the existing `mermake_w_drift` conda
  environment, verified `sys.platform == 'win32'`, and exchanged a file.
- The second invocation reported no work to do.
- The failure target exited Windows Python with code 7, and Snakemake exited
  with code 1 as expected. No success output was created for that target.

From a WSL bash terminal, repeat the successful workflow:

```bash
cd /mnt/d/mermake_pipeline
/tmp/mermake-snakemake-interop/bin/snakemake --snakefile tests/interop/Snakefile --cores 1 --printshellcmds
```

To force this small test to run again without deleting files:

```bash
/tmp/mermake-snakemake-interop/bin/snakemake --snakefile tests/interop/Snakefile --cores 1 --forceall
```

To repeat the deliberate failure (a nonzero exit is the expected result):

```bash
/tmp/mermake-snakemake-interop/bin/snakemake --snakefile tests/interop/Snakefile --cores 1 intentional_failure
```

The temporary environment may disappear after reboot or temporary-file
cleanup. To recreate it with the same direct package versions:

```bash
python3 -m venv /tmp/mermake-snakemake-interop
/tmp/mermake-snakemake-interop/bin/python -m pip install snakemake==7.32.4 pulp==2.7.0
```

Test outputs live in `results/interop/snakemake/`; logs live in
`.snakemake/log/`. Both locations are ignored by Git. Paths in this test are
specific to this workstation. No scientific data or existing environments
are modified, and MERMAKE fitting is not invoked.

This verifies dependency ordering, shared local filesystem visibility,
up-to-date skipping, and error propagation. It does not verify NAS mounts,
GPU fitting performance, cancellation of Windows child processes, or the
production workflow's compatibility with a newer Snakemake release.
