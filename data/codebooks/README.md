# Shared codebooks

Codebooks used by the pipeline, kept here so every computer uses identical
copies. Files are stored byte-for-byte as delivered (`.gitattributes` turns off
line-ending conversion), so their MD5 checksums match the originals.

Format (read by `load_library` in decoding): a header row; one row per gene or
blank with the name in column 0, an id in column 1, then one 0/1 column per
bit. Bit `k` (0-based) is round `k // ncols`, color `k % ncols` in the
`hybe_rounds` order of the decoding config.

| File | Library | Rows (genes + blanks) | Blanks | Bits | Source | MD5 |
| --- | --- | --- | --- | --- | --- | --- |
| `code_set0__PANCANRNA_blank.csv` | PANCANRNA RNAs0 | 1058 | 529 | 30 | `C:\PANCAN\RNAMERFISHDesign\` | `abfce37394815784e578d0f7d082b4d3` |
| `code_set1__PANCANRNA_blank.csv` | PANCANRNA RNAs1 | 766 | 383 | 30 | `C:\PANCAN\RNAMERFISHDesign\` | `ae80505c782e3a36259a374fc2888444` |
| `code_set2__PANCANRNA_blank.csv` | PANCANRNA RNAs2 | 310 | 155 | 20 | `C:\PANCAN\RNAMERFISHDesign\` | `5d3fa558c453cafee975717684be5ad9` |
| `codebook_BRBB_500Markergn_NewAdaptors.csv` | BRBB (mouse brain markers, new adaptors) | 625 | 125 | 27 | `D:\GBM39\Cell_revisions\GBM39_in_vivo__BRBB_PANCANRNA__10_26_2026\` | `3c06e0f1415235bff536bbb2927ed6cc` |

Refer to them from a decoding config with a path relative to the repository,
for example `codebook = '''data\codebooks\code_set0__PANCANRNA_blank.csv'''`.

To update a codebook, replace the file, update its row in this table
(`certutil -hashfile <file> MD5` on Windows), and commit both together.
