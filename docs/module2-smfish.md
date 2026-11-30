# Module 2, smFISH mode: per-bit spot calling

smFISH mode replaces MERFISH decoding for libraries where every gene is imaged
in its own (round, color) channel. There is no codeword to decode. Each fitted
spot in a gene's channel is called as a molecule of that gene, scored against
`medH`, the median spot brightness of that channel:

```text
scoreA = log2(h / medH[bit])
```

`scoreA = 0` is a spot exactly at the channel's median brightness, `-1` is half
of it and `+1` twice it. Because each channel is measured against its own
median, one cutoff works across dim and bright channels.

Everything outside Module 2 is unchanged. smFISH mode writes the same files as
MERFISH decoding, `driftNew_{fov}--.pkl` and `decodedNew_{fov}.npz` (keys
`X3d`, `icodesN`, `gns_names`, `scoreA`, plus QC keys `H`, `cor`, `bit`).
Segmentation, stitching, molecule assignment and single-cell steps therefore
run exactly as for MERFISH, and still end in a cell × gene matrix.

## Codebook

The codebook has the same CSV layout as MERFISH codebooks: a header row, then
one row per gene with the gene name, a free metadata column, and one 0/1
column per bit. The only difference is that **each row has exactly one 1**.

Bits are numbered like MERFISH decoding: `bit = round_index × ncols + color`,
with rounds in `hybe_rounds` order. The loader rejects rows with zero or
several 1s, bits shared by two genes, duplicate gene names, and a bit-column
count that differs from `len(hybe_rounds) × ncols`. Channels without a gene
are allowed and simply not loaded.

Generate one from a round × color table:

```python
from mermake_pipeline.smfish import write_single_bit_codebook

write_single_bit_codebook("config/my_smfish_codebook.csv", [
    ["EGFR", "MYC", "GAPDH"],   # round 1: col0, col1, col2
    ["SOX2", "GFAP", None],     # round 2: col2 unused
])
```

`config/smfish_codebook.example.csv` was produced this way.

## How it works

For each FOV:

1. **Drift**: identical to MERFISH decoding. DAPI features of every round are
   registered to the reference round (`get_best_translation_pointsT`) and
   cached as `driftNew_{fov}--.pkl`. Use the **segmentation reference round**
   so molecules share the stitched mosaic's coordinate frame. A cached drift
   file computed for other rounds or another reference is refused.
2. **Spot calling**: for each gene, load its channel's `Xh` fits. Keep spots
   with raw brightness above `intensity_threshold` and PSF correlation above
   `min_correlation`. Compute `scoreA`, keep spots with `scoreA >= min_score`
   (a permissive storage floor), apply optional chromatic correction and the
   round's drift.

`medH` is calibrated once per gene set and shared by all FOVs, like the MERFISH
`medH`:

```text
medH[bit] = median brightness of fits in that bit with correlation > medh_min_correlation
            (default 0, the MERFISH decoder's rule) and brightness > intensity_threshold
```

It is pooled over `calibration_fovs`, saved with the codebook it belongs to
(`medH_abs` in absolute units, `medHs` normalized like MERFISH files), and
a per-gene histogram of `log2(h / medH)` is written next to it as a PNG. Using
a calibration file with a different codebook is an error.

## Choosing the cutoff

The analysis cutoff is Module 5's `score_threshold` (strictly greater than).
For example, in an assignment TOML:

```toml
[assignment]
score_threshold = -1     # keep spots brighter than half the channel's median
```

Use the calibration PNG to choose it. Real spots usually form a peak around
`scoreA = 0` and dim background a shoulder or second peak below it; put the
cutoff in the valley. Changing the cutoff only requires rerunning Module 5,
not Module 2, as long as it stays above `min_score`.

## Running it directly

```powershell
conda activate cellpose_upgrade
$env:PYTHONPATH = "D:\mermake_pipeline\src"
python -m mermake_pipeline.smfish_cli config\smfish.local.toml --check-config
python -m mermake_pipeline.smfish_cli config\smfish.local.toml
```

The first run of a gene set needs `recompute_medh = true` (it calibrates
serially, then calls FOVs in parallel); later runs use `false` and require the
saved file. Other CLI options: `--calibrate-only`, `--reuse-medh`,
`--medh-file`, `--calibration-fov` (repeatable, with `--iset`), and the same
`--gene-set`, `--fov/--iset`, `--fitting-folder`, `--output-folder` overrides
as `decoding_cli`.

## Snakemake

Set in the workflow YAML:

```yaml
decoding_mode: smfish
decoding_config: config/smfish.local.toml
decoding_gene_set: smFISH
smfish_calibration_fovs: [Conv_zscan1_064]   # default: first FOV
```

This adds one `smfish_medh` job that calibrates
`results/{sample}/decoding/{gene_set}/medH_smfish.npz` from the calibration
FOVs, then one `decoding` job per FOV that reuses it (`--reuse-medh`). Their
outputs have the same names as in MERFISH mode, so Modules 3–7 are untouched.
`decoding_mode: merfish` (the default) builds exactly the jobs it did before.

## Tests

`tests/test_smfish.py` covers codebook validation, medH, scoring and per-round
drift, the drift-cache guard, the medH/codebook guard, serial calibration
followed by parallel FOV calls, and an end-to-end check that Module 5's
`process_single_fov` reads smFISH output with the cutoff in medH units.
