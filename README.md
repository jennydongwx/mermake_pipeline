# mermake_pipeline

Snakemake pipeline for one MERFISH tissue/sample per run. Module 1 fitting is
implemented and validated with MERMAKE 0.0.73. Module 2 drift and decoding is
implemented and validated for RNA_s0, RNA_s1, and RNA_s2. Modules 3-7 retain
their file contracts while their scientific implementations are developed.

```mermaid
flowchart LR
    Raw[Raw Zarr images] --> F[1. Fitting]
    F --> D[2. Drift + decoding or smFISH calling]
    Codebook[Codebook] --> D
    Raw --> S[3. Segmentation]
    S --> T[4. Stitch segmentation]
    D --> A[5. Molecule assignment]
    T --> A
    A --> C[6. Single cell processing]
    A --> M[7. Single molecule processing]
```

## Installation (Windows, steps 2-6)

Steps 2-6 and the analysis notebooks run in one conda environment whose
package versions are pinned to the validated `cellpose_upgrade` environment:

```bat
conda env create -f environments\pipeline-windows.yaml
conda activate mermake-pipeline
set PYTHONPATH=%CD%\src
python -m mermake_pipeline.check_env --run-tests
```

`check_env` confirms package versions, imports, and that PyTorch can use this
PC's GPU. The `run_*.cmd` launchers find conda and the environment
automatically (override with `MERMAKE_CONDA_ROOT` / `MERMAKE_ENV`). Step 1
(MERMAKE fitting) uses its own environment. See
[Installation](docs/installation.md) for GPU requirements, how the lock files
are generated, and how to update them.

## Layout and configuration

`workflow/Snakefile` loads seven module rule files in `workflow/rules/`. Matching
adapters live in `workflow/scripts/`. Edit `config/config.yaml` or supply a
local override file. Run commands from the repository root.

Expected raw input layout (Zarr stores may be directories):

```text
data/raw/
  H1/FOV001.zarr
  H1/FOV002.zarr
  H2/FOV001.zarr
  H2/FOV002.zarr
  H3/FOV001.zarr
  H3/FOV002.zarr
```

All configured FOVs must exist in all configured hybes. Hybes are explicitly
listed in acquisition order, never sorted alphabetically. With
`reference_round: null`, the shared reference is `hybes[len(hybes) // 2]`.
An even number of rounds selects the later middle round; confirm this choice
when implementing decoding. An explicit reference override must occur in the
hybe list. Decoding's drift calculation and segmentation receive exactly the
same resolved reference.

The example assumes `{raw_root}/{hybe}/{fov}.zarr`. Associated per-FOV folders
are not modeled yet because their names and contents have not been supplied.
Raw data, local configuration, codebooks, and generated results are ignored
by Git. Keep a separate configuration for each sample/run.

Module 1 also requires `mermake_settings`, the checked-in base MERMAKE TOML,
and `windows_repo_root`, the Windows path to this checkout. Snakemake derives
one TOML per FOV, overriding its FOV/hybe ranges, output folder, output naming,
`redo`, and drift sentinel. If an FOV name does not end in its numeric image
index, provide the index under `fov_numbers`.

Module 2 requires `decoding_config`, `decoding_gene_set`, and `decoding_iset`. Set `decoding_mode: smfish` for libraries
with one gene per (round, color) channel: spots are called per channel and
scored as `log2(h / medH)` instead of being decoded, using a codebook with a
single 1 per gene. Outputs are identical in name and format, so Modules 3-7 are
unchanged; the brightness cutoff is Module 5's `score_threshold`. See
[Module 2 smFISH mode](docs/module2-smfish.md).
The Snakemake rule launches Windows `cellpose_upgrade` through
`workflow/scripts/run_decoding.cmd`. One Snakemake invocation represents one
RNA library; the Python CLI can still process multiple `[[gene_sets]]` blocks
in one direct batch run. Set `fitting_results_root` when decoding an existing
Module 1 folder instead of the default `results/{sample}/fitting`.

## Module contracts

All paths below are relative to `results/{sample}/`.

| Module | Job scope | Outputs |
| --- | --- | --- |
| 1. Fitting | One FOV, all hybes/colors | `fitting/{fov}--{hybe}--dapiFeatures.npz`, `fitting/{fov}--{hybe}--col{color}__Xhfits.npz` |
| 2. Drift and decoding (MERFISH or smFISH mode) | One FOV, all hybes/colors | `decoding/{gene_set}/driftNew_{fov}--.pkl`, `decoding/{gene_set}/decodedNew_{fov}.npz` |
| 3. Segmentation | All FOVs in one persistent process, reference hybe | `segmentation/{fov}--{ref_round}--dapi_segm.npz` |
| 4. Stitch segmentation | All sample FOVs | `stitching/imfsegm.npz` |
| 5. Molecule assignment | One FOV | `assignment/{fov}.csv`, `assignment/{fov}.parquet` |
| 6. Single cell | All sample FOVs | `single_cell/{sample}.h5ad` |
| 7. Single molecule | All sample FOVs | `single_molecule/{sample}.parquet`, `single_molecule/chunks/` |

Fitting is deliberately one job per FOV so no concurrent jobs write the same
DAPI features. Per-hybe/color parallelism can be introduced once
the MERMAKE adapter is understood. Segmentation has no fitting dependency.
The two final aggregation branches can run independently after assignment.
The chunks directory belongs exclusively to module 8; do not put unrelated
files there, since Snakemake manages directory outputs on reruns.

The single-cell extension is `.h5ad`, interpreting the supplied `.h5adt` as a
typo. Stitch metadata can be configured as an explicit input file via
`stitch_metadata`; it remains optional until its actual source is known.
Module 6 combines Module 5 count tables into a sparse AnnData object with
segmentation-derived morphology and spatial coordinates. See
[Module 6 single-cell processing](docs/module6-single-cell.md).

## Planning a run

Snakemake runs in WSL, launching module 1 through a Windows batch file that
activates `mermake_H0` and runs `mermake settings.toml`, matching the validated
Anaconda Prompt invocation. Fresh MERMAKE 0.0.73 outputs passed integrity checks.
See [module 1 validation and drift split](docs/fitting-and-drift.md).

```bash
source ~/.venvs/mermake-snakemake/bin/activate
snakemake --snakefile workflow/Snakefile --cores 1 --dry-run
# Optional local configuration override:
snakemake --snakefile workflow/Snakefile --configfile config/local.yaml --cores 1 --dry-run
```

Supply real paths, ordered hybes, FOVs, colors, and a codebook before a dry run.
The checked-in example data do not exist: a default dry run should report
missing inputs. With valid inputs a dry run should build the graph without
executing adapters. Modules 1 and 2 are runnable; downstream placeholder
modules fail explicitly until their implementations are added.
Do not use empty files or `--touch` to make a production run appear successful.

CPU, memory, GPU resources, scheduler profiles, and per-module environments
are deferred until hardware and existing dependencies are confirmed. Defaults
are not estimates of the scientific workload.

## Implementation sources and decisions still needed

- Fitting: external [MERMAKE](https://github.com/deprekate/MERMAKE), version
  **0.0.73** in `mermake_H0`. The Windows launcher mirrors the successful
  manual invocation. Per-FOV settings use a dedicated sentinel to skip internal
  drift, and every NPZ is validated before downstream rules run.
- Decoding: staged from `D:/PANCAN/Beaumont4GBM_08_12_2026/fitfov.py`, with
  configured orchestration under `src/mermake_pipeline/decoding_run.py`.
- Segmentation: Cellpose **2**, using `segm_assign_fov.py` in that directory.
- Stitching: that script and `090226_stitched_segm_set234.ipynb`.
- Assignment: that script and `090826_decode_RNAs2.ipynb`.
- Single-molecule formatting: `083126_format_merfisheyes.ipynb`; target
  [merfisheyes](https://github.com/kresnajenie/merfisheyes).

Before connecting implementations, confirm:

1. A real input directory tree, including associated folders; ordered hybes,
   FOV naming, DAPI/color indexes, and whether any acquisitions are missing.
2. Where stage positions, pixel sizes, Z spacing, and coordinate transforms
   live. Stitching and molecule assignment must share a coordinate system.
3. Exact array keys/shapes in NPZ and drift files, codebook bit-to-hybe/color
   mapping, and CSV/Parquet column definitions.
4. Global cell identifiers and ownership of cells crossing FOV boundaries.
   Aggregation must not double-count boundary cells or duplicate molecules.
5. Native Windows Snakemake compatibility, GPU/CUDA setup, and CPU/memory needs.
   Cellpose 2.2 is installed in the reviewed notebook environment; segmentation
   still needs its own dependency and execution review.
6. Exact merfisheyes chunk format and preprocessing options from the local
   notebook, plus metadata needed in the final AnnData object.

The current decoding source and shared helper are staged under `src/`; they
now have typed run configuration, explicit first-run `medH` handling, and
Joblib parallel orchestration. See [module 2 drift and decoding](docs/module2-decoding.md).

The combined segmentation, stitching, and molecule-assignment source has been
split into module-specific files with shared spatial utilities. See
[Modules 3–5 source map](docs/modules3-5-source-map.md).
Module 3 requires visual approval of a calibration FOV before tissue-wide
segmentation. See [Module 3 segmentation calibration](docs/module3-segmentation.md).

Module 4 uses explicit segmentation inputs and supports strict optional
position refinement. See [Module 4 stitched segmentation](docs/module4-stitching.md).

Module 5 assigns decoded molecules to global cells and writes count matrices
and molecule Parquet files. See [Module 5 molecule assignment](docs/module5-assignment.md).
