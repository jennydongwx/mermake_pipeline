# Module 6: single-cell processing

Module 6 combines the per-FOV cell-by-gene CSV files from Module 5 into a
sparse tissue-level AnnData object. The stitched segmentation supplies the
complete cell index, volumes, centroids, and spatial coordinates, so cells
without assigned transcripts remain in the output with zero counts.

Configure the run in `config/single_cell.example.toml`. Each `[[panels]]`
entry identifies one RNA library's assignment folder and filename suffix.
Multiple entries produce one joint matrix. If a gene occurs in more than one
panel, its `var_name` is qualified as `{panel}__{gene}` while the original
gene name remains in `adata.var["gene_name"]`.
Use repository-relative paths so the same configuration is readable by both
Snakemake in WSL and the native Windows runner.
For a joint multi-panel Snakemake run, also list every panel/FOV CSV under
`single_cell_inputs` in the workflow YAML. `single_cell_stitched` can point to
an existing stitched archive; otherwise the current run's Module 4 output is
used.

Run directly on Windows:

```bat
workflow\scripts\run_single_cell.cmd config\single_cell.example.toml
```

The output contains raw sparse counts in both `adata.X` and
`adata.layers["counts"]`, cell morphology in `adata.obs`, two-dimensional
coordinates in `adata.obsm["X_spatial"]`, and z/x/y coordinates in
`adata.obsm["X_spatial_3d"]`. Existing output is skipped unless `redo = true`.
