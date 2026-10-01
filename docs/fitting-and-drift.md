# Fitting validation and separate drift module

Module 1 produces only Xh fits and DAPI features. Module 2 computes drift from
DAPI features and immediately decodes the same FOV across ordered hybes.
Modules 3-7 are segmentation, stitch segmentation, molecule assignment,
single-cell processing, and single-molecule processing.

The module 2 decoding adapter is intentionally a placeholder. It produces both
`results/{sample}/drift/{fov}/drift.pkl` and
`results/{sample}/decoding/decodedNew_{fov}.npz`. Its drift payload schema and
decoding algorithm are not yet finalized. Decoding and segmentation use the
same reference-round configuration; fitting does not.

## Existing fitting outputs

Read-only inspection of `results/mermake_test` found all 48 expected NPZ files
for Conv_zscan1_074 across R0-R15: 32 color fits and 16 DAPI-feature files.
All expected arrays loaded with `allow_pickle=False`, had eight columns,
and contained finite values. Empty arrays are allowed.

All files report MERMAKE **0.0.73** in embedded metadata. Saved settings differ
from the supplied TOML only in output folder and drift filename. This is
evidence of fitting-file integrity and format compatibility, but it is not a
scientific spot-quality assessment.

Run the CPU-only validator in the Windows environment:

```powershell
& C:\Users\RenLabUser\anaconda3\envs\mermake_H0\python.exe -B tests\interop\validate_fitting.py
```

It writes `results/mermake_test/fitting_validation_report.json`, including
per-array counts, coordinate extrema, and embedded configuration differences.
It does not write a Snakemake completion marker or read any drift pickle.
Expected rounds and channel count use the previously preflighted manifest.

## Skipping internal drift

The test TOML now uses `drift_save = 'trick.pkl'`. A filename alone is not
enough: the file must exist before fitting starts. In the inspected installed
MERMAKE code, `ImageQueue.containerize` also deserializes it into four fields.
Consequently the test launcher creates a four-item placeholder pickle if
absent; it refuses to overwrite an unexpected existing file. The placeholder
is `[[], [], 'SKIP_INTERNAL_DRIFT', 'NOT_A_DRIFT_RESULT']`. MERMAKE's drift
function sees that the path exists and skips calculation. This compatibility
mechanism was exercised with the MERMAKE 0.0.73 fitting run.

The existing empty `trick_drift.pkl` and real drift file are preserved and
excluded from fitting validation. The dummy is never a module 2 input/output.
Only module 2 may produce the scientific drift pickle alongside decoded data.

## Production module 1

`prepare_fitting_settings` creates one TOML and one sentinel per FOV. It forces
the output directory and filenames to match Snakemake, restricts MERMAKE to the
configured FOV and ordered hybe range, and sets `redo = false`. Snakemake calls
`workflow/scripts/run_mermake.cmd`, which activates `mermake_H0` before running
MERMAKE. The GPU resource serializes FOV jobs on a single configured GPU.

`validate_fitting` loads every declared DAPI and color NPZ, requires embedded
MERMAKE version 0.0.73, verifies the expected arrays are finite `N x 8`
matrices, and writes `{fov}.validated.json`. Module 2 requires that marker, so
corrupt or stale-version fitting outputs cannot flow into drift or decoding.
