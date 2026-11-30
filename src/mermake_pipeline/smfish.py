"""smFISH mode for Module 2: per-bit spot calling instead of MERFISH decoding.

In smFISH each gene is imaged in exactly one (round, color) bit, so there is no
codeword to decode. A fitted spot in bit ``b`` is a molecule of the gene that
owns ``b`` if it is bright enough. Brightness is judged relative to ``medH``,
the median brightness of fitted spots in that bit:

    scoreA = log2(h / medH[bit])

``scoreA = 0`` is a spot at the bit's median brightness and ``scoreA = -1`` is
half of it. The output file uses the same name and keys as MERFISH decoding
(``decodedNew_{fov}.npz`` with ``X3d``, ``icodesN``, ``gns_names``, ``scoreA``),
so Modules 5 and 6 run unchanged; the final brightness cutoff is Module 5's
``score_threshold``.

Drift is computed exactly as in MERFISH decoding (DAPI features of each round
against the shared reference round) and written to the same
``driftNew_{fov}--.pkl`` payload, so molecules share the segmentation's
coordinate frame.
"""
from __future__ import annotations

import csv
import os
import pickle
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Optional, Sequence, Union

import numpy as np

PathLike = Union[str, os.PathLike]

# Column layout of MERMAKE ``Xh`` fits, as used by the MERFISH decoder:
# z, x, y in raw pixels first; column 4 is the correlation with the Gaussian
# PSF; the last column is the spot brightness ``h``.
XH_CORRELATION_COLUMN = 4
XH_BRIGHTNESS_COLUMN = -1


@dataclass(frozen=True)
class SmfishCodebook:
    """Single-bit codebook: every gene owns exactly one bit."""

    genes: tuple[str, ...]          # gene names, in codebook row order
    gene_bits: tuple[int, ...]      # bit owned by each gene
    nbits: int                      # number of bit columns in the file
    source: Optional[Path] = None

    @property
    def bit_to_gene(self) -> dict[int, int]:
        return {bit: index for index, bit in enumerate(self.gene_bits)}


def bit_index(round_index: int, color: int, ncols: int) -> int:
    """Bit numbering shared with MERFISH decoding: rounds in order, colors within."""
    return round_index * ncols + color


def load_single_bit_codebook(path: PathLike, nbits: Optional[int] = None) -> SmfishCodebook:
    """Read a codebook CSV in the MERFISH layout, requiring one 1 per gene row.

    Layout (same as the MERFISH codebooks): a header row; then one row per gene
    with the gene name in column 0, one free metadata column, and one 0/1 column
    per bit. Bits that no gene uses are allowed (they are simply not loaded).
    """
    path = Path(path)
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = [row for row in csv.reader(handle) if any(cell.strip() for cell in row)]
    if len(rows) < 2:
        raise ValueError(f"{path}: codebook needs a header row and at least one gene")
    header, body = rows[0], rows[1:]
    file_bits = len(header) - 2
    if file_bits < 1:
        raise ValueError(f"{path}: expected gene, metadata, then bit columns")

    genes, gene_bits = [], []
    for line, row in enumerate(body, start=2):
        if len(row) != len(header):
            raise ValueError(f"{path}:{line}: {len(row)} columns, header has {len(header)}")
        try:
            values = np.array([int(float(cell)) for cell in row[2:]])
        except ValueError as error:
            raise ValueError(f"{path}:{line}: bit columns must be 0/1") from error
        if not np.isin(values, (0, 1)).all():
            raise ValueError(f"{path}:{line}: bit columns must be 0/1")
        on = np.flatnonzero(values)
        if len(on) != 1:
            raise ValueError(
                f"{path}:{line}: gene {row[0]!r} has {len(on)} bits set; "
                "smFISH codebooks need exactly one 1 per row"
            )
        genes.append(row[0].strip())
        gene_bits.append(int(on[0]))

    if len(set(genes)) != len(genes):
        duplicated = sorted({gene for gene in genes if genes.count(gene) > 1})
        raise ValueError(f"{path}: duplicate gene names {duplicated}")
    if len(set(gene_bits)) != len(gene_bits):
        shared = sorted({bit for bit in gene_bits if gene_bits.count(bit) > 1})
        raise ValueError(f"{path}: bits {shared} are assigned to more than one gene")
    if nbits is not None and file_bits != nbits:
        raise ValueError(
            f"{path}: {file_bits} bit columns, but rounds x colors = {nbits}"
        )
    return SmfishCodebook(tuple(genes), tuple(gene_bits), file_bits, path)


def write_single_bit_codebook(
    path: PathLike,
    genes_by_round: Sequence[Sequence[Optional[str]]],
) -> SmfishCodebook:
    """Write an smFISH codebook from a table of genes per round and color.

    ``genes_by_round[i][c]`` is the gene imaged in round ``i``, color ``c``
    (``None`` or ``""`` for an unused channel). Every round must list the same
    number of colors.
    """
    ncols = {len(colors) for colors in genes_by_round}
    if len(ncols) != 1:
        raise ValueError("every round must list the same number of colors")
    ncols_ = ncols.pop()
    nbits = len(genes_by_round) * ncols_
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["name", "id"] + [f"bit{bit}" for bit in range(nbits)])
        for round_index, colors in enumerate(genes_by_round):
            for color, gene in enumerate(colors):
                if not gene:
                    continue
                bits = [0] * nbits
                bits[bit_index(round_index, color, ncols_)] = 1
                writer.writerow([gene, f"R{round_index + 1}_col{color}"] + bits)
    return load_single_bit_codebook(path, nbits=nbits)


# --------------------------------------------------------------------------- drift
def compute_drifts(
    fov: str,
    htags: Sequence[str],
    htagref: str,
    fitting_folder: PathLike,
    reference_folder: PathLike,
    rescale: float = 5,
    threshold: float = 0,
):
    """Per-round DAPI drift to the reference round (MERFISH decoder's method)."""
    from .decoding import get_best_translation_pointsT  # heavy imports (torch) only here

    return [
        get_best_translation_pointsT(
            fov, htag, htagref, str(fitting_folder), str(reference_folder),
            set_="", resc=rescale, th=threshold,
        )
        for htag in htags
    ]


def load_or_compute_drift(
    fov: str,
    htags: Sequence[str],
    htagref: str,
    fitting_folder: PathLike,
    reference_folder: PathLike,
    output_folder: PathLike,
    *,
    recompute: bool = False,
    rescale: float = 5,
    threshold: float = 0,
) -> list[np.ndarray]:
    """Return one ``[dz, dx, dy]`` per round; caches ``driftNew_{fov}--.pkl``."""
    drift_file = Path(output_folder) / f"driftNew_{fov}--.pkl"
    if drift_file.exists() and not recompute:
        drifts, saved_htags, _, saved_ref = pickle.load(drift_file.open("rb"))
        if list(saved_htags) != list(htags) or saved_ref != htagref:
            raise ValueError(
                f"{drift_file} was computed for different rounds/reference "
                f"({saved_ref}); set recompute_drift = true"
            )
    else:
        missing = [
            name for name in [*(f"{fov}--{h}--dapiFeatures.npz" for h in htags)]
            if not (Path(fitting_folder) / name).exists()
        ]
        reference = Path(reference_folder) / f"{fov}--{htagref}--dapiFeatures.npz"
        if not reference.exists():
            missing.append(str(reference))
        if missing:
            raise FileNotFoundError(f"Missing DAPI features for drift: {missing[:5]}")
        drifts = compute_drifts(fov, htags, htagref, fitting_folder, reference_folder,
                                rescale=rescale, threshold=threshold)
        Path(output_folder).mkdir(parents=True, exist_ok=True)
        with drift_file.open("wb") as handle:
            pickle.dump([drifts, list(htags), fov, htagref], handle)
    translations = [np.asarray(item[0], dtype=float) for item in drifts]
    bad = [htag for htag, t in zip(htags, translations) if t.shape != (3,) or not np.all(np.isfinite(t))]
    if bad:
        raise RuntimeError(f"{fov}: non-finite drift for rounds {bad}")
    return translations


# --------------------------------------------------------------------------- fits
def fit_file(fitting_folder: PathLike, fov: str, htag: str, color: int) -> Path:
    return Path(fitting_folder) / f"{fov}--{htag}--col{color}__Xhfits.npz"


def load_bit_fits(
    fitting_folder: PathLike,
    fov: str,
    htags: Sequence[str],
    ncols: int,
    bits: Iterable[int],
) -> dict[int, np.ndarray]:
    """Load raw ``Xh`` fits for the requested bits (no drift, no normalization)."""
    result = {}
    for bit in sorted(set(bits)):
        round_index, color = divmod(bit, ncols)
        path = fit_file(fitting_folder, fov, htags[round_index], color)
        if not path.exists():
            raise FileNotFoundError(path)
        with np.load(path, allow_pickle=True) as data:
            xh = np.asarray(data["Xh"])
        if xh.ndim != 2 or xh.shape[1] < 5:
            xh = np.zeros((0, 8), dtype=np.float32)
        result[bit] = xh
    return result


def calibrate_medh(
    fits_per_fov: Iterable[dict[int, np.ndarray]],
    codebook: SmfishCodebook,
    *,
    intensity_threshold: float = 0,
    min_correlation: float = 0,
) -> np.ndarray:
    """Median brightness per bit over spots with correlation > ``min_correlation``.

    Returns an array of length ``codebook.nbits``; unused bits are NaN. This is
    the MERFISH decoder's medH rule (``cor > 0`` and the raw intensity
    prefilter), kept in absolute brightness units.
    """
    pooled: dict[int, list[np.ndarray]] = {bit: [] for bit in codebook.gene_bits}
    for fits in fits_per_fov:
        for bit in codebook.gene_bits:
            xh = fits[bit]
            if len(xh):
                h = xh[:, XH_BRIGHTNESS_COLUMN]
                keep = (xh[:, XH_CORRELATION_COLUMN] > min_correlation) & (h > intensity_threshold)
                pooled[bit].append(h[keep])
    medh = np.full(codebook.nbits, np.nan)
    empty = []
    for bit, chunks in pooled.items():
        values = np.concatenate(chunks) if chunks else np.zeros(0)
        if not len(values):
            empty.append(codebook.genes[codebook.bit_to_gene[bit]])
            continue
        medh[bit] = float(np.median(values))
    if empty:
        raise RuntimeError(f"No calibration spots for genes {empty}; lower the thresholds")
    return medh


def save_medh(path: PathLike, medh: np.ndarray, codebook: SmfishCodebook, **provenance) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    used = np.isfinite(medh)
    relative = np.full_like(medh, np.nan)
    relative[used] = medh[used] / np.median(medh[used])
    np.savez(
        path,
        medH_abs=medh,                  # absolute median brightness per bit (used by smFISH)
        medHs=relative,                 # normalized like the MERFISH medH files
        genes=np.array(codebook.genes),
        gene_bits=np.array(codebook.gene_bits),
        mode=np.array("smfish"),
        **{key: np.asarray(value) for key, value in provenance.items()},
    )
    return path


def load_medh(path: PathLike, codebook: SmfishCodebook) -> np.ndarray:
    with np.load(path, allow_pickle=False) as data:
        if "medH_abs" not in data.files:
            raise ValueError(
                f"{path} is not an smFISH medH file (no medH_abs); "
                "set recompute_medh = true to calibrate one"
            )
        medh = np.asarray(data["medH_abs"], dtype=float)
        saved_bits = tuple(int(b) for b in data["gene_bits"])
        saved_genes = tuple(str(g) for g in data["genes"])
    if saved_bits != codebook.gene_bits or saved_genes != codebook.genes:
        raise ValueError(f"{path} was calibrated for a different codebook")
    return medh


# --------------------------------------------------------------------------- calling
def call_spots(
    fits: dict[int, np.ndarray],
    drifts: Sequence[np.ndarray],
    codebook: SmfishCodebook,
    medh: np.ndarray,
    *,
    ncols: int,
    intensity_threshold: float = 0,
    min_correlation: float = -np.inf,
    min_score: float = -2,
    color_correction: Optional[Sequence] = None,
) -> dict[str, np.ndarray]:
    """Turn per-bit fits into molecules with a medH-relative score.

    Keeps spots with raw brightness > ``intensity_threshold``, correlation >
    ``min_correlation`` and ``scoreA >= min_score`` (a storage floor; the
    analysis cutoff is applied later in Module 5).
    """
    X, genes, scores, heights, correlations, bits = [], [], [], [], [], []
    for gene_index, bit in enumerate(codebook.gene_bits):
        xh = fits[bit]
        if not len(xh):
            continue
        round_index, color = divmod(bit, ncols)
        h = xh[:, XH_BRIGHTNESS_COLUMN].astype(float)
        cor = xh[:, XH_CORRELATION_COLUMN].astype(float)
        with np.errstate(divide="ignore", invalid="ignore"):
            score = np.log2(h / medh[bit])
        keep = (h > intensity_threshold) & (cor > min_correlation) & np.isfinite(score) & (score >= min_score)
        if not keep.any():
            continue
        xyz = xh[keep, :3].astype(float)
        if color_correction is not None:
            from .decoding import apply_colorcor
            xyz = apply_colorcor(xyz, color_correction[color])
        xyz = xyz + drifts[round_index]          # into the reference-round frame
        X.append(xyz)
        genes.append(np.full(len(xyz), gene_index, dtype=np.uint32))
        scores.append(score[keep])
        heights.append(h[keep])
        correlations.append(cor[keep])
        bits.append(np.full(len(xyz), bit, dtype=np.uint16))

    def stack(chunks, shape, dtype):
        return np.concatenate(chunks).astype(dtype) if chunks else np.zeros(shape, dtype)

    return {
        "X3d": stack(X, (0, 3), np.float32),
        "icodesN": stack(genes, (0,), np.uint32),
        "gns_names": np.array(codebook.genes),
        "scoreA": stack(scores, (0,), np.float32),
        "H": stack(heights, (0,), np.float32),
        "cor": stack(correlations, (0,), np.float32),
        "bit": stack(bits, (0,), np.uint16),
    }


def call_fov(
    fov: str,
    *,
    htags: Sequence[str],
    reference_round: str,
    fitting_folder: PathLike,
    reference_folder: PathLike,
    output_folder: PathLike,
    codebook: SmfishCodebook,
    medh: np.ndarray,
    ncols: int,
    intensity_threshold: float = 0,
    min_correlation: float = -np.inf,
    min_score: float = -2,
    drift_rescale: float = 5,
    drift_threshold: float = 0,
    recompute_drift: bool = False,
    force: bool = False,
    color_correction_file: Optional[PathLike] = None,
) -> Path:
    """Drift-correct and call one FOV; writes ``decodedNew_{fov}.npz``."""
    output = Path(output_folder) / f"decodedNew_{fov}.npz"
    if output.exists() and not force:
        return output
    drifts = load_or_compute_drift(
        fov, htags, reference_round, fitting_folder, reference_folder, output_folder,
        recompute=recompute_drift, rescale=drift_rescale, threshold=drift_threshold,
    )
    fits = load_bit_fits(fitting_folder, fov, htags, ncols, codebook.gene_bits)
    color_correction = None
    if color_correction_file is not None:
        color_correction = np.load(color_correction_file, allow_pickle=True)
    result = call_spots(
        fits, drifts, codebook, medh, ncols=ncols,
        intensity_threshold=intensity_threshold, min_correlation=min_correlation,
        min_score=min_score, color_correction=color_correction,
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_name(output.stem + ".tmp.npz")
    np.savez_compressed(temporary, **result, mode=np.array("smfish"),
                        reference_round=np.array(reference_round))
    temporary.replace(output)
    return output
