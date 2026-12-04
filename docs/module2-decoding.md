# Module 2: drift and decoding

Module 2 uses the current
`D:/PANCAN/Beaumont4GBM_08_12_2026/fitfov.py` as its scientific source. The
source was copied to `src/mermake_pipeline/decoding.py`. The orchestration code
is kept separately in `src/mermake_pipeline/decoding_run.py` so dataset paths,
cache policy, and concurrency do not remain embedded in notebook cells.

The reviewed RNAs2 notebook uses the `cellpose_upgrade` conda environment
(Python 3.8.19). That environment currently imports Joblib 1.2.0, NumPy 1.23.5,
SciPy 1.9.1, PyTorch 2.0.1+cu118, Matplotlib 3.7.0, tqdm 4.64.1, and Zarr
2.14.2. `mermake_H0` does not contain the decoding dependencies.

## Configuration

Copy `config/decoding.example.toml` to an ignored run-specific file. The
configuration has four distinct sections:

- `[run]` identifies tissue acquisition sets and which FOVs to decode: a
  `fovs` selection (default `"all"`), an XML discovery folder template, or
  explicit FOV lists under `[tissues]`.
- Each `[[gene_sets]]` block describes one RNA panel such as RNA_s0, RNA_s1,
  or RNA_s2. It owns its hybe rounds, codebook, fitting and output folders,
  reference round, reference folder, and `medH` file.
- `[decode]` contains scientific and output parameters shared by FOVs; a
  gene set can override any of them.
- `[execution]` controls cache creation, forced reruns, and Joblib concurrency.

Validate a configuration without accessing fitted images:

```powershell
conda activate cellpose_upgrade
$env:PYTHONPATH = "D:\mermake_pipeline\src"
python -m mermake_pipeline.decoding_cli config\decoding.local.toml --check-config
```

Remove `--check-config` to execute the configured run.

## Several libraries, round discovery and FOV selection

A run can decode several libraries (gene sets) that share one reference round,
as the PANCANRNA (RNAs0/1/2) and BRBB notebooks do. Give each library its own
`[[gene_sets]]` block with the same `reference_round` and a `reference_folder`
that holds that round's DAPI fits (it can differ from the library's own
`fitting_folder`, e.g. BRBB fits in `BRBB_fitting`, reference R1 in
`PANCANRNA_fitting`). Each library keeps its own codebook, `medH` file and
output folder.

**Rounds.** `hybe_rounds` is either an explicit list, or a pattern matched
against the rounds that have DAPI fits in the library's `fitting_folder`
(names without `_setN`), sorted by round number:

| Pattern | Picks |
| --- | --- |
| `"R*_s0__*"` | every RNA_s0 round (R1, R2, ... R10 in numeric order) |
| `"R*_s2__*"` | every RNA_s2 round |
| `"B*_MER"` | B1_MER ... B9_MER |

All tissue sets must have the same rounds; otherwise the run stops and lists them.

**Per-library settings.** Any `[decode]` setting can be repeated inside a
`[[gene_sets]]` block to override it for that library, e.g.
`intensity_threshold = 4000` for PANCANRNA and `3600` for BRBB.

**Codebook bits.** Fitted spots in channels the codebook does not define
(bit >= the codebook's bit count) are dropped before decoding, with a message
giving the count. This happens when a library uses fewer bits than
rounds × colors, as PANCANRNA RNAs2 does (20 bits).

**FOVs.** `run.fovs` selects FOVs among those with fits in each library's
`fitting_folder`, in the same format as segmentation: `"all"`, inclusive
ranges and numbers (`"47:48,96"`, FOV numbers from the file names), a list,
or one selection per set (`{ set1 = "47:48", set2 = "all" }`). It is the
default when neither `run.fov_source_template` nor `[tissues]` is given; those
two options still work as before.

Preview what a run will do, without decoding:

```powershell
python -m mermake_pipeline.decoding_cli config\decoding.local.toml --list
python -m mermake_pipeline.decoding_cli config\decoding.local.toml --iset 1 --fovs "47:48,96" --list
```

`--list` prints each library's rounds, intensity threshold, reference round and
FOVs. `--iset` and `--fovs` override `run.isets`/`run.fovs` for one run;
`--fov NAME --iset N` still decodes a single FOV, as Snakemake does.

## First run and `medH`

`medH` normalizes intensity across bits and is shared by every parallel FOV
task in a gene set. It cannot be created independently by multiple workers.
For the first run, set:

```toml
[execution]
recompute_medh = true
calibration_iset = 1
calibration_fov = "Conv_zscan1_074"
```

The runner fully processes that calibration FOV serially and explicitly
overwrites the configured `medh_file`. This also creates the shared score
reference before any workers start. Only after both calibration calculations
does it launch the FOV tasks through `joblib.Parallel`. For subsequent runs, set
`recompute_medh = false`; the runner then requires the configured file to
exist and fails before launching workers if it is absent.

`force_decode` is separate from `recompute_medh`. Set `force_decode = true`
only when existing decoded outputs should be recalculated. A new codebook,
hybe list, intensity threshold, reference round, color correction, or `medH`
normally requires forced decoding or a new output directory.

`recompute_drift` independently controls the per-FOV drift pickle. Set it to
true when changing DAPI features, the reference round, or drift parameters.

## Failed FOVs

With `on_error = "skip"` in `[execution]` (the default), a FOV whose decoding
raises an error is skipped and the run continues with the other FOVs. Typical
cause: a FOV with speckles or other bright debris, where thousands of fits sit
within `cluster_distance` of one another and the clustering step asks for tens
of GB (`DefaultCPUAllocator: not enough memory`).

Each failure is recorded in the gene set's output folder:

- `failed_fovs.csv`: time, gene set, tissue set, FOV, error type and message
  (one row per failure; reruns append);
- `failed_fovs.log`: the full traceback.

The failed FOV writes no `decodedNew_<FOV>.npz`, so a rerun retries it. At the
end the CLI prints how many FOV tasks failed and exits with code 1. Set
`on_error = "raise"` to stop at the first error instead. Errors while
calibrating `medH` always stop the run.

## Concurrency

The notebook used `Parallel(n_jobs=2, backend="threading")`. Those values are
now explicit under `[execution]`. The runner parallelizes `(gene set, tissue
set, FOV)` tasks only after serial `medH` calibration. Exceptions propagate to
the caller instead of being converted into ambiguous success strings. Set
`decode.spatial_workers = 1` when parallelizing across FOVs to avoid multiplying
Joblib workers by SciPy's internal KDTree worker count.

The scientific decoder still requires cleanup and validation before the
Snakemake adapter replaces its current placeholder. In particular, its output
names and directories must be aligned with the rule's declared drift and
decoded outputs.

## Single-FOV validation

The first isolated test used RNA_s2, tissue set1, `Conv_zscan1_074`, one Joblib
worker, the existing `medH_RNAs2.npz`, and a newly computed drift pickle. All
10 DAPI inputs, 20 color-fit inputs, the reference DAPI file, 20-bit codebook,
and 20-value `medH` file passed preflight. The run completed in approximately
2.9 minutes in `cellpose_upgrade`.

The drift payload contains 10 finite three-axis translations and uses
`R2_MER_s0__P2_A1__P2_A2_set1` as its reference. The decoded NPZ contains
1,927,367 molecules across 310 gene/blank codes. `X3d`, `icodesN`, `dist_best`,
and `scoreA` have consistent lengths; coordinates and scores are finite; and
all gene indices are within bounds. The existing `medH` file was not modified.
The ignored test outputs and detailed report are under
`results/decoding_test/RNA_s2`.

The fresh-cache test wrote to `results/decoding_test_fresh/RNA_s2`. It created
drift, a new 20-value `medH`, the shared score reference, and decoded output in
that order. The new normalization was exactly equal to the established
`medH_RNAs2.npz`, and every decoded array was exactly equal to the reuse-cache
test output.

The parallel test reused those validated caches and decoded
`Conv_zscan1_075` and `Conv_zscan1_076` with `n_jobs = 2` and the threading
backend. Both workers ran concurrently and completed in approximately 3.6
minutes. FOV 075 produced 2,105,020 molecules and FOV 076 produced 1,663,060;
both have finite coordinates and scores, 10 finite drift translations, and
valid indices across 310 gene/blank codes. Hash comparison confirmed that the
shared score reference was unchanged, and the reused `medH` still matches the
established normalization. Detailed results are in
`results/decoding_test_parallel/RNA_s2/validation.json`.

The first cross-library test decoded RNA_s0 for `Conv_zscan1_074` using its
15 ordered hybes, the existing `medH_RNAs0.npz`, and copied read-only drift
and score caches. Preflight found all 46 required fitted/reference inputs. The
isolated run completed in approximately 8.9 minutes and produced 7,213,449
molecules across 1,058 gene/blank codes. All decoded arrays have consistent
lengths and finite values, and all gene indices are in bounds. Every array is
exactly equal to the legacy RNA_s0 result. The report is under
`results/decoding_test_rna_s0/RNA_s0/validation.json`.

The corresponding RNA_s1 test found all 46 required inputs and completed in
approximately 5.3 minutes. It produced 4,893,984 molecules across 766
gene/blank codes. Schema, array-length, finite-value, and gene-index checks all
passed. Its gene-name array equals the legacy output, while the molecule count
is 67 lower than the legacy count of 4,894,051 (about 0.0014%); molecule-level
arrays are therefore not exactly equal. The report is under
`results/decoding_test_rna_s1/RNA_s1/validation.json`.

The repeated RNA_s2 test found all 31 required inputs and completed in
approximately 2.3 minutes. It produced 2,047,846 molecules across 310
gene/blank codes, with all structural checks passing. Its gene-name array
equals the legacy output. The molecule count is 3,493 higher than the legacy
count of 2,044,353 (about 0.171%), so the molecule-level arrays are not exactly
equal. This run intentionally reused the legacy drift and score caches, as
specified by `recompute_drift = false`. The report is under
`results/decoding_test_rna_s2/RNA_s2/validation.json`.

## Snakemake integration validation

The Module 2 rule now launches `cellpose_upgrade` through the native Windows
batch launcher and accepts FOV, tissue set, fitting folder, output folder, and
gene-set overrides from Snakemake. Its declared outputs use the decoder's real
filenames: `driftNew_{fov}--.pkl` and `decodedNew_{fov}.npz`.

The end-to-end integration test used the validated MERMAKE 0.0.73 outputs in
`results/mermake_test` for RNA_s0 and `Conv_zscan1_074`. The dry run scheduled
exactly one decoding job with 15 DAPI files, 30 fitted-color files, the Module
1 validation report, and the decoding TOML as inputs. The real job completed
through Snakemake in approximately 9.6 minutes. Its 7,213,449-molecule output
is exactly equal across every array to the direct validated RNA_s0 result. A
second Snakemake invocation reported that all requested files were present and
up to date, proving completed decoding is skipped.
