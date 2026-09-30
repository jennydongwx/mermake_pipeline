# Single-image MERMAKE 0.0.73 test

Scope: Conv_zscan1_074, R1_MER_s0__P2_B5__P2_B6_set1, GPU 0.
Outputs: `results/mermake_single_0072`, isolated from supplied fitting files.
The original local TOML is read but not edited. Two color fits plus one DAPI
feature file are expected. No scientific drift file is produced.

Prepare in Windows using the existing environment (requires a fresh output
directory; will refuse to overwrite an earlier experiment):

```powershell
& C:\Users\RenLabUser\anaconda3\Scripts\activate.bat mermake_H0
python tests\interop\single_fitting.py prepare
```

Preparation verifies the installed version, exact image selection, channel
count, and dummy pickle deserialization with MERMAKE's CuPy loader. It also
calls MERMAKE's actual drift function with a block that raises if accessed,
proving that the existing sentinel bypasses computation.

Launch from WSL in `/mnt/d/mermake_pipeline`:

```bash
~/.venvs/mermake-snakemake/bin/snakemake -s tests/interop/single_fitting.smk --cores 1 --resources gpu=1 --printshellcmds --keep-incomplete
```

The fitting rule calls `workflow/scripts/run_mermake.cmd`. The launcher uses
the same sequence as the successful manual run: activate `mermake_H0`, then
run `mermake settings.toml`. Snakemake waits for that command to exit and runs
the lightweight output validator separately.

The Windows subprocess log is `results/mermake_single_0072/mermake.log`.
After successful exit, validation checks all expected arrays for eight
columns, finite values, and embedded version 0.0.73. It also verifies that the
dummy file was not modified, then writes `validated.json`. Repeating the
Snakemake invocation should skip completed work.

This is a fixed workstation integration test. Changed configuration is
rejected rather than silently reusing outputs. Production parameter-change
handling, NAS dependency tracking and cancellation are not implemented here.
