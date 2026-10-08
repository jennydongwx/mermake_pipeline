# Module 3: segmentation calibration and execution

Module 3 uses one visually approved calibration FOV before processing the full
tissue. Scientific and run-specific settings live in
`config/segmentation.example.toml`; copy it to the ignored
`config/segmentation.local.toml` for an actual run.

## Calibration behavior

The first run segments `calibration.fov`, then opens a native Napari viewer
with two aligned 3D layers:

- `Reference DAPI`: the raw reference-round image;
- `Cellpose nuclei`: the segmentation labels, scaled into raw-image pixel
  coordinates and shown with partial opacity.

Inspect the mask throughout the z stack, close Napari, and answer the terminal
prompt. Answering `yes` writes `calibration.approval_file`; answering anything
else leaves the run unapproved and exits unsuccessfully.

The approval stores a SHA-256 fingerprint of the calibration FOV, reference
round, raw/flat-field/PSF inputs, deconvolution settings, and Cellpose
settings. Calibration runs again when:

- no approval exists;
- the approved segmentation file is missing;
- a fingerprinted input or parameter changes;
- `calibration.force = true`; or
- `--force` is supplied to the calibration command.

Otherwise calibration exits without opening Napari. The Snakemake approval
record is an input to every tissue segmentation job, so unapproved parameters
cannot proceed.

## Editable parameters

The TOML exposes:

- reference round and calibration FOV;
- flat-field blur size;
- deconvolution size, padding, method, beta, iterations, GPU, and force flags;
- Cellpose model type and GPU use;
- XY rescaling and input intensity scale;
- channels, diameter, flow threshold, cell-probability threshold, and minimum
  object size;
- 3D mode, anisotropy, stitch threshold, and normalization.

Validate configuration without segmenting or opening a GUI:

```powershell
conda activate cellpose_upgrade
$env:PYTHONPATH = "D:\mermake_pipeline\src"
python -m mermake_pipeline.segmentation_cli `
  config\segmentation.local.toml calibrate --check-config
```

Run calibration directly:

```powershell
python -m mermake_pipeline.segmentation_cli `
  config\segmentation.local.toml calibrate
```

Snakemake uses `workflow/scripts/run_segmentation.cmd` to activate the same
Windows environment for both calibration and tissue segmentation. After
calibration, all configured FOVs are passed to one persistent Python process.
Cellpose and its model are initialized once and reused across the batch, which
matches the process lifetime of an interactive notebook and avoids repeating
the expensive Cellpose/Numba startup for every FOV.

The CLI also supports explicit batches by repeating `--fov`:

```powershell
python -m mermake_pipeline.segmentation_cli `
  config\segmentation.local.toml segment `
  --fov Conv_zscan1_074 --fov Conv_zscan1_075
```

