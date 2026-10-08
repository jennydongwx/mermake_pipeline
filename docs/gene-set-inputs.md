# Module 2 dataset specification

This file records the dataset-specific inputs needed to configure drift
calculation and decoding for all three RNA libraries.

## Shared acquisition settings

| Setting | Value |
| --- | --- |
| Tissue sets (`iset`) | `1, 2, 3, 4` |
| FOV discovery folder template | `V:\dragonNas4\Beaumont4GBM_08_12_2026\H1__MDM2_RNAs2__EGFR_RNAs2_set{iset}` |
| Color channels per hybe | `2` |
| Reference DAPI round | `R2_MER_s0__P2_A1__P2_A2` |
| Reference DAPI folder | `U:\Beaumont4GBM_08_12_2026__RMER_analysis` |
| Calibration tissue set | `1` |
| Calibration FOV | `Conv_zscan1_074` |

The runner adds the appropriate `_set{iset}` suffix to every hybe and the
reference DAPI round. Hybe names below therefore omit tissue-set suffixes.

## RNA_s0

| Setting | Value |
| --- | --- |
| Codebook | `C:\PANCAN\RNAMERFISHDesign\code_set0__PANCANRNA_blank.csv` |
| MERMAKE fitting output | `\\132.239.201.42\DragonNas2\Beaumont4GBM_08_12_2026__RMER_analysis` |
| Decoding output | `\\132.239.201.42\DragonNas2\Beaumont4GBM_08_12_2026__RMER_analysisDecodingN` |
| `medH` file | `D:\PANCAN\Beaumont4GBM_08_12_2026\HelperFiles\medH_RNAs0.npz` |

Ordered hybe rounds:

1. `R2_MER_s0__P2_A1__P2_A2`
2. `R3_MER_s0__P2_A3__P2_A4`
3. `R4_MER_s0__P2_A5__P2_A6`
4. `R5_MER_s0__P2_A7__P2_A8`
5. `R6_MER_s0__P2_A9__P2_A10`
6. `R7_MER_s0__P2_A11__P2_A12`
7. `R8_MER_s0__P2_B1__P2_B2`
8. `R9_MER_s0__P2_B3__P2_B4`
9. `R1_MER_s0__P2_B5__P2_B6`
10. `R10_MER_s0__P2_B7__P2_B8`
11. `R11_MER_s0__P2_B9__P2_B10`
12. `R12_MER_s0__P2_B11__P2_B12`
13. `R13_MER_s0__P2_C1__P2_C2`
14. `R14_MER_s0__P2_C3__P2_C4`
15. `R15_MER_s0__P2_C5__P2_C6`

## RNA_s1

| Setting | Value |
| --- | --- |
| Codebook | `C:\PANCAN\RNAMERFISHDesign\code_set1__PANCANRNA_blank.csv` |
| MERMAKE fitting output | `\\132.239.201.42\DragonNas1\dragonfruit2\Beaumont4GBM_08_12_2026__RMER_s1__analysis` |
| Decoding output | `\\132.239.201.42\DragonNas1\dragonfruit2\Beaumont4GBM_08_12_2026__RMER_s1__decoding` |
| `medH` file | `D:\PANCAN\Beaumont4GBM_08_12_2026\HelperFiles\medH_RNAs1.npz` |

Ordered hybe rounds:

1. `R16_MER_s1__P2_C7__P2_C8`
2. `R17_MER_s1__P2_C9__P2_C10`
3. `R18_MER_s1__P2_C11__P2_C12`
4. `R19_MER_s1__P2_D1__P2_D2`
5. `R20_MER_s1__P2_D3__P2_D4`
6. `R21_MER_s1__P2_D5__P2_D6`
7. `R22_MER_s1__P2_D7__P2_D8`
8. `R23_MER_s1__P2_D9__P2_D10`
9. `R24_MER_s1__P2_D11__P2_D12`
10. `R25_MER_s1__P2_E1__P2_E2`
11. `R26_MER_s1__P2_E3__P2_E4`
12. `R27_MER_s1__P2_E5__P2_E6`
13. `R28_MER_s1__P2_E7__P2_E8`
14. `R29_MER_s1__P2_E9__P2_E10`
15. `R30_MER_s1__P2_E11__P2_E12`

## RNA_s2

| Setting | Value |
| --- | --- |
| Codebook | `C:\PANCAN\RNAMERFISHDesign\code_set2__PANCANRNA_blank.csv` |
| MERMAKE fitting output | `\\132.239.201.42\DragonNas1\dragonfruit2\Beaumont4GBM_08_12_2026__RMER_s2__analysis` |
| Decoding output | `\\132.239.201.42\DragonNas1\dragonfruit2\Beaumont4GBM_08_12_2026__RMER_s2__decoding` |
| `medH` file | `D:\PANCAN\Beaumont4GBM_08_12_2026\HelperFiles\medH_RNAs2.npz` |

Ordered hybe rounds:

1. `R31_MER_s2__P2_F1__P2_F2`
2. `R32_MER_s2__P2_F3__P2_F4`
3. `R33_MER_s2__P2_F5__P2_F6`
4. `R34_MER_s2__P2_F7__P2_F8`
5. `R35_MER_s2__P2_F9__P2_F10`
6. `R36_MER_s2__P2_F11__P2_F12`
7. `R37_MER_s2__P2_G1__P2_G2`
8. `R38_MER_s2__P2_G3__P2_G4`
9. `R39_MER_s2__P2_G5__P2_G6`
10. `R40_MER_s2__P2_G7__P2_G8`

## Initial execution settings

| Setting | Value |
| --- | --- |
| Recompute `medH` | `true` |
| Recompute drift | `false` |
| Parallel FOV jobs | `2` |
| Joblib backend | `threading` |
| Initial test FOV subset | To be selected |

