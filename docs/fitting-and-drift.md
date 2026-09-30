# Fitting validation and separate drift module

Module 1 now produces only Xh fits and DAPI features. Module 2 computes drift
from DAPI features for one FOV across ordered hybes; decoding is module 3 and
depends on both. Modules 4-8 are segmentation, stitch segmentation, molecule
assignment, single-cell processing, and single-molecule processing.

`workflow/scripts/compute_drift.py` is intentionally a placeholder. Its output
is `results/{sample}/drift/{fov}/drift.pkl`, keeping each FOV's drift separate.
Its payload schema and algorithm are not yet defined. The shared reference
configuration is used by compute_drift and segmentation, not fitting.

## Existing fitting outputs

Read-only inspection of `results/mermake_test` found all 48 expected NPZ files
for Conv_zscan1_074 across R0-R15: 32 color fits and 16 DAPI-feature files.
All expected arrays loaded with `allow_pickle=False`, had eight columns,
and contained finite values. Empty arrays are allowed.

All files report MERMAKE **0.0.73** in embedded metadata. Saved settings differ
from the supplied TOML only in output folder and drift filename. This is
evidence of fitting-file integrity, not proof of the stopped Snakemake run,
exact 0.0.72 reproduction, or scientific spot quality.

Run the CPU-only validator in the Windows environment:

```powershell
& C:\Users\RenLabUser\anaconda3\envs\mermake_w_drift\python.exe -B tests\interop\validate_fitting.py
```

It writes `results/mermake_test/fitting_validation_report.json`, including
per-array counts, coordinate extrema, and embedded configuration differences.
It does not write a Snakemake completion marker or read any drift pickle.
Expected rounds and channel count use the previously preflighted manifest.

## Skipping internal drift

The test TOML now uses `drift_save = 'trick.pkl'`. A filename alone is not
enough: the file must exist before fitting starts. In the inspected installed
0.0.72 code, `ImageQueue.containerize` also deserializes it into four fields.
Consequently the test launcher creates a four-item placeholder pickle if
absent; it refuses to overwrite an unexpected existing file. The placeholder
is `[[], [], 'SKIP_INTERNAL_DRIFT', 'NOT_A_DRIFT_RESULT']`. MERMAKE's drift
function sees that the path exists and skips calculation. This compatibility
mechanism is source-inspected but has not been exercised in a new fitting run.

The existing empty `trick_drift.pkl` and real drift file are preserved and
excluded from fitting validation. The dummy is never a module 2 input/output.
Only compute_drift may produce the scientific drift.pkl consumed by decoding.

No GPU fitting was restarted for this change. The production fitting adapter
remains a placeholder; the separate interoperability launcher contains this
skip mechanism. Parameter-change invalidation still needs implementation
before production use because MERMAKE may reuse existing fitting files.
