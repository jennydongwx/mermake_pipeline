# Module 4: stitched segmentation

Module 4 combines the per-FOV masks from Module 3 into one labeled tissue
volume. It reads stage positions from the reference-round Zarr metadata,
converts them into segmentation pixels, rotates each FOV into mosaic
orientation, assigns globally unique cell IDs, and resolves cells in overlap
regions with `choose_bigger_cell`.

Run-specific settings live in `config/stitching.example.toml`. Copy it to the
ignored `config/stitching.local.toml` before changing paths or parameters.

## Inputs and output

The runner receives an explicit list or manifest of segmentation archives. It
does not glob every mask in the output folder, so stale or unrelated masks
cannot enter a run silently.

The output archive contains:

- `imfsegm`: stitched 3D label volume;
- `coordsf`: each input FOV's bounds in mosaic coordinates;
- `segm_fls`: ordered input segmentation files;
- `resc`: raw-image to segmentation scaling;
- `pix_size`: stitched XY pixel size.

## Position refinement

`stitching.refine = false` uses microscope stage positions directly. This mode
was validated on adjacent FOVs 073 and 074, including an 80-pixel overlap and
boundary arbitration.

`stitching.refine = true` additionally requires the reference-round
`dapiFeatures.npz` output from Module 1 for every FOV. Snakemake declares these
files as inputs. Refinement failures and non-finite shifts stop the workflow;
the pipeline does not silently substitute zero drift.

The legacy DAPI-feature matcher returned non-finite shifts for the tested
073/074 pair across several thresholds and search windows. Until that matcher
is replaced or validated on another acquisition, use stage-position mode for
production runs.
