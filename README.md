# mermake_pipeline

Snakemake skeleton for one MERFISH tissue/sample per run. The eight modules
define file dependencies; scientific processing is **not implemented yet**.
Every script intentionally raises `NotImplementedError` rather than writing
fake scientific outputs. Nothing is submitted to GitHub automatically.

```mermaid
flowchart LR
    Raw[Raw Zarr images] --> F[1. Fitting]
    F --> R[2. Compute drift]
    F --> D[3. Decoding]
    R --> D
    Codebook[Codebook] --> D
    Raw --> S[4. Segmentation]
    S --> T[5. Stitch segmentation]
    D --> A[6. Molecule assignment]
    T --> A
    A --> C[7. Single cell processing]
    A --> M[8. Single molecule processing]
```

## Layout and configuration

`workflow/Snakefile` loads eight rule files in `workflow/rules/`. Matching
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
when implementing compute_drift. An explicit
reference override must occur in the hybe list. Both compute-drift and segmentation
receive exactly the same resolved reference.

The example assumes `{raw_root}/{hybe}/{fov}.zarr`. Associated per-FOV folders
are not modeled yet because their names and contents have not been supplied.
Raw data, local configuration, codebooks, and generated results are ignored
by Git. Keep a separate configuration for each sample/run.

## Module contracts

All paths below are relative to `results/{sample}/`.

| Module | Job scope | Outputs |
| --- | --- | --- |
| 1. Fitting | One FOV, all hybes/colors | `fitting/{fov}--{hybe}--dapiFeatures.npz`, `fitting/{fov}--{hybe}--col{color}__Xhfits.npz` |
| 2. Compute drift | One FOV, all hybes | `drift/{fov}/drift.pkl` |
| 3. Decoding | One FOV, all hybes/colors | `decoding/decodedNew_{fov}.npz` |
| 4. Segmentation | One FOV, reference hybe | `segmentation/{fov}--{ref_round}--dapi_segm.npz` |
| 5. Stitch segmentation | All sample FOVs | `stitching/imfsegm.npz` |
| 6. Molecule assignment | One FOV | `assignment/{fov}.csv`, `assignment/{fov}.parquet` |
| 7. Single cell | All sample FOVs | `single_cell/{sample}.h5ad` |
| 8. Single molecule | All sample FOVs | `single_molecule/{sample}.parquet`, `single_molecule/chunks/` |

Fitting is deliberately one job per FOV so no concurrent jobs write the same
DAPI features. Per-hybe/color parallelism can be introduced once
the MERMAKE adapter is understood. Segmentation has no fitting dependency.
The two final aggregation branches can run independently after assignment.
The chunks directory belongs exclusively to module 8; do not put unrelated
files there, since Snakemake manages directory outputs on reruns.

The single-cell extension is `.h5ad`, interpreting the supplied `.h5adt` as a
typo. Stitch metadata can be configured as an explicit input file via
`stitch_metadata`; it remains optional until its actual source is known.

## Planning a run

Snakemake runs in WSL, launching scientific modules in Windows conda
environments. The bridge test passed; the real fitting run was stopped at the
user's request. Existing outputs have now passed read-only integrity checks.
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
executing adapters. An actual run will fail intentionally at the placeholders.
Do not use empty files or `--touch` to make a production run appear successful.

CPU, memory, GPU resources, scheduler profiles, and per-module environments
are deferred until hardware and existing dependencies are confirmed. Defaults
are not estimates of the scientific workload.

## Implementation sources and decisions still needed

- Fitting: external [MERMAKE](https://github.com/deprekate/MERMAKE), requested
  version **0.0.72**. The adapter must enforce that version and skip internal
  drift using a dedicated sentinel. No invocation or environment compatibility is assumed yet.
- Decoding: `D:/PANCAN/Beaumont4GBM_08_12_2026/fitfov.py` (future `decode.py`).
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
6. Whether MERMAKE can process one selected FOV and accept an explicit reference
   round; otherwise adapt rule granularity to its supported API.
7. Exact merfisheyes chunk format and preprocessing options from the local
   notebook, plus metadata needed in the final AnnData object.

Local scientific scripts have not been copied or modified. Review those with
the next implementation step rather than guessing their internal contracts.
