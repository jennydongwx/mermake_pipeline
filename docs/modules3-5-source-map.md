# Modules 3–5 source map

The scientific functions formerly combined in
`D:/PANCAN/Beaumont4GBM_08_12_2026/segm_assign_fov.py` are separated by
pipeline responsibility under `src/mermake_pipeline/`.

| Pipeline module | New source | Extracted responsibilities |
| --- | --- | --- |
| Shared | `spatial_helpers.py` | FOV naming and set parsing, fitted/XML FOV discovery, mosaic orientation, safe NPZ loading |
| 3. Segmentation | `segmentation.py` | Reference-round resolution, flat-field correction, deconvolution, Cellpose 3D nuclei segmentation |
| 4. Stitch segmentation | `stitching.py` | Stage positions, neighbor drift refinement, overlap arbitration, stitched segmentation mosaic |
| 5. Molecule assignment | `assignment.py` | Score filtering, duplicate removal, FOV ownership, cell assignment, mosaic coordinates, cell-by-gene CSV, and molecule Parquet output |

The extraction preserves the calculations and important defaults from the
source script. Module imports now explicitly name the required functions from
`helpers/ioMicroS6A.py` instead of importing that large helper with `*`.

## Parameters removed from notebook state

Segmentation now accepts `reference_round` directly. This removes the normal
dependency on the hard-coded `Conv_zscan1_000` drift file. For compatibility,
the reference round can still be read from a drift payload when both
`decoded_folder` and `reference_fov` are explicitly provided.

Set number is parsed from `Conv_zscan{iset}_...`, and the reference round gets
the corresponding `_set{iset}` suffix. Output folders, flat-field and PSF
files, thresholds, rescaling, stitch refinement, padding, and assignment
parameters are all function arguments rather than notebook globals.

## Notebook orchestration retained as configuration guidance

The reviewed notebook used:

- `cellpose_upgrade` and one GPU segmentation job at a time;
- tissue sets 2, 3, and 4;
- stitched-position refinement enabled;
- assignment with Joblib's `threading` backend;
- assignment score thresholds of `-1.5` or `-1`;
- minimum retained nucleus volume `2000` and expansion `9`;
- four excluded set4 FOVs: `Conv_zscan4_223`, `Conv_zscan4_226`,
  `Conv_zscan4_227`, and `Conv_zscan4_228`.

These run-specific values have not been embedded in the scientific modules.
They belong in the upcoming Module 3–5 run configuration and orchestration.

## Module 5 output contract

Module 5 writes two per-FOV files:

- `{fov}{library_suffix}.csv` is a cell-by-gene count matrix. Rows are positive
  global cell IDs, columns follow codebook gene order, and values are molecule
  counts. Molecules with Cell ID 0 are excluded from this matrix.
- `parquet/{fov}{library_suffix}.parquet` is the molecule-level visualization
  table with `iGene`, `Gene`, `X`, `Y`, `Z`, and `Cell ID`. Unassigned
  molecules remain present with Cell ID 0.

The legacy intermediate XF NPZ is no longer a Module 5 pipeline output.

