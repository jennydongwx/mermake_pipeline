# Module 5: molecule assignment

Module 5 loads one stitched Module 4 mosaic, then assigns decoded molecules to
global cells for each configured FOV. The shared mosaic remains in memory while
FOV tasks run through Joblib, matching the notebook's threading workflow.

Run-specific paths and parameters live in `config/assignment.example.toml`.
Copy it to the ignored `config/assignment.local.toml` for a production run.

Configurable parameters include:

- FOV list, tissue set, and RNA-library suffix;
- decoded, stitched-segmentation, and output paths;
- molecule score threshold;
- minimum retained cell volume;
- segmentation expansion distance;
- overwrite behavior;
- Joblib worker count, backend, and verbosity.

For each FOV the module writes:

- `{fov}{library_suffix}.csv`: cell-by-gene count matrix, excluding Cell ID 0;
- `parquet/{fov}{library_suffix}.parquet`: molecule-level table retaining
  unassigned molecules as Cell ID 0.

Snakemake executes all configured FOVs in one native-Windows process and passes
the FOV list through a manifest, avoiding Windows command-length limits while
loading the stitched mosaic only once.
