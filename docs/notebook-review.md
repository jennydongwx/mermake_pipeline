# Windows decoding notebook review

Reviewed all 25 cells of `D:/PANCAN/Beaumont4GBM_08_12_2026/090826_decode_RNAs2.ipynb`
and the imported local `fitfov.py`. Source was read without executing notebook
cells or rerunning decoding. Local import verification used `python -B`.

## Actual computation

- Notebook markdown says R16–30, but executable configuration uses R31–40.
- Each round name receives `_set1` or `_set2`; FOVs look like `Conv_zscan1_074`.
- `main` defaults to two colors, numbered 0 and 1. Ten rounds give 20 bits.
  `Nhybes=15` and `start_hybe=1` are passed but do not determine the actual
  round list in the inspected implementation. Explicit `htags` do.
- Fits come from the analysis directory. `Xh` is loaded from each NPZ;
  recorded output shows eight columns. Drift is added to the first three
  coordinates, and color/bit columns are appended to form ten-column `XH`.
  Bit index is round-list index * number of colors + color index.
- Intensity is divided by `medHs[bit]` if available, then filtered at 2000.
  Optional chromatic correction uses `color_correction.pkl` via `np.load`.
- This decoder computes drift from `Xh_plus` and `Xh_minus` DAPI features.
  Its explicit reference is external `R2_MER_s0__P2_A1__P2_A2_set{iset}`.
  Default in `fitfov.py` is the FIRST round, not the middle round.
- Drift output is `driftNew_{fov}--.pkl` in the decoding folder. Payload is
  `[newdrifts, htags, fov, htagref]`. This differs from the proposed fitting
  module's `driftNew_{fov}.pkl` contract; reconcile before wiring adapters.
- KDTree neighborhoods use distance 3 and at least 3 bits. Torch selects a
  code by normalized bit intensities; tensors in this implementation remain
  on CPU. GPU availability is not required for this decoding path.
- Scoring combines intensity, spatial spread, and code distance against a
  sorted reference distribution. Saved molecules satisfy `scoreA > -2`.
- With `use_zarr=False, save_XH_pruned=False`, saved NPZ keys are `X3d`
  (float32), `icodesN` (uint32), `gns_names`, `dist_best` (float32), and
  `scoreA` (float32). In-memory `XH_pruned` still exists during processing.
- Regular/background-subtracted analyses use separate `_bk` directories.
  The first exploratory regular run uses `save=False`; batch runs save.
- Interactive cells compare MDM2 with smFISH in Napari. Batch cells enumerate
  XML sidecars, then run two FOVs concurrently using joblib threading.
- This notebook does not implement segmentation, cell assignment, CSV,
  Parquet, or AnnData generation. Those dependencies need separate review.

## Reproducibility issues to resolve

1. `decode_single_FOV` ignores its `fov_folder` argument and uses global
   `fit_fld`; it also constructs the reference from global `iset`.
2. `HelperFiles/medH.npz` is shared. If absent, an arbitrary first FOV creates
   it, potentially racing other jobs. The actual local file has 30 entries,
   while this run indexes 20. Establish its provenance/bit mapping before use.
3. `scores_th3.npy` is similarly initialized from the first saving FOV and
   reused across jobs and sets. Make reference calibration an explicit,
   deterministic dependency before parallel decoding.
4. `force=True` does not invalidate an existing drift cache. Changed reference
   or hybe lists can silently reuse stale drift. Configuration provenance is
   needed for these intermediate products.
5. KDTree calls hardcode `workers=20`, in addition to joblib and Torch threads.
   Expose a per-job CPU budget to avoid oversubscription under Snakemake.
6. When output already exists and force is false, `fit` skips calculation but
   does not reload it; the returned object is not a populated decode result.
7. The unused Zarr output path uses Zarr 3 `BloscCodec`/`create_array`, while
   the notebook environment has Zarr 2.14.2. Its unbounded retry loop swallows
   failures. Keep NPZ output for reproduction; fix before enabling Zarr output.
8. Codebook reader assumes two leading metadata columns followed by numeric
   bits, and equally sized active-bit lists. Validate explicitly in the adapter.

## Example path inventory

These are observed notebook paths, not portable defaults. No data are copied.
The first three remote roots below were confirmed accessible outside the
sandbox; mapped drives are not visible in the sandbox account.

| Role | Observed path |
| --- | --- |
| Fitted spots | `\\132.239.201.42\DragonNas1\dragonfruit2\Beaumont4GBM_08_12_2026__RMER_s2__analysis` |
| Reference features | `U:\Beaumont4GBM_08_12_2026__RMER_analysis` |
| XML FOV discovery | `V:\dragonNas4\Beaumont4GBM_08_12_2026\H1__MDM2_RNAs2__EGFR_RNAs2_set1` |
| Decode destination | `\\132.239.201.42\DragonNas1\dragonfruit2\Beaumont4GBM_08_12_2026__RMER_s2__decoding` |
| Codebook (exists locally) | `C:\PANCAN\RNAMERFISHDesign\code_set2__PANCANRNA_blank.csv` |
| Helpers (exists locally) | `D:\PANCAN\Beaumont4GBM_08_12_2026\HelperFiles` |
| smFISH images | `V:\dragonNas4\Beaumont4GBM_08_12_2026\H2__MDM2_RNAs2__EGFR_RNAs2_set1` |
| smFISH DAPI features | `U:\Beaumont4GBM_08_12_2026__unique_H_analysis` |

`read_im` reads neighboring `{fov}.xml`: stage_position gives x/y in microns,
z_offsets supplies channel count, and filetype selects storage layout.
Fast layout reads `{fov}.zarr`; legacy layout reads `{hybe}/{numeric_fov}/data`
and skips the first frame. uint8 values are squared after conversion to uint16.
Frames reshape into channel, z, and two spatial dimensions. XML sidecars are
therefore real dependencies, not merely optional stitching metadata.

## Environment and verification

Notebook metadata identifies `cellpose_upgrade`, Python 3.8.19. Installed
metadata and runtime queries agree. `environments/decode-windows.yaml` captures
the relevant direct dependencies, including the old Napari GUI used here.
Cellpose is not imported by this decoding notebook; MERMAKE is not imported
either. Keep their scientific environments separate for now.

The existing environment successfully imported fitfov, joblib, dask.array, and
zarr; PyTorch reported CUDA available. No full decoding or GUI run was done.
The new YAML has not been solved/installed and is not a transitive lockfile.

In an Anaconda PowerShell prompt:

```powershell
Set-Location D:\mermake_pipeline
conda env create -f environments/decode-windows.yaml
conda activate mermake-decode
python -m ipykernel install --user --name mermake-decode --display-name "MERMAKE decoding (Windows)"
```

Select that kernel in VS Code. Run the original notebook from its original
directory so `from fitfov import *` and relative `HelperFiles` resolve. The
environment alone does not fix the scientific issues above; do not batch-run
until calibration provenance is settled. Python 3.8 reproduces the legacy
baseline; modernizing it is a separate, validated migration.

Native Windows is the target. Current [Snakemake installation documentation](https://snakemake.readthedocs.io/en/stable/getting_started/installation.html#setup-on-windows)
directs Windows users to WSL. That is not the requested deployment. Native
Snakemake installation and execution must be tested separately; the original
Bioconda orchestration YAML was not a validated Windows setup. No WSL migration
or alternative workflow engine is being applied automatically.
