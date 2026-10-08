"""Validate a decoded MERFISH NPZ and optionally compare a reference result."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def arrays_equal(left: np.ndarray, right: np.ndarray) -> bool:
    try:
        return bool(np.array_equal(left, right, equal_nan=True))
    except TypeError:
        return bool(np.array_equal(left, right))


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("result", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()

    required = ("X3d", "icodesN", "gns_names", "dist_best", "scoreA")
    report: dict[str, object] = {"result": str(args.result)}
    with np.load(args.result, allow_pickle=True) as current:
        missing = [name for name in required if name not in current]
        if missing:
            raise ValueError(f"Missing decoded arrays: {missing}")
        molecule_count = len(current["X3d"])
        lengths = {name: len(current[name]) for name in ("X3d", "icodesN", "dist_best", "scoreA")}
        if len(set(lengths.values())) != 1:
            raise ValueError(f"Molecule arrays have inconsistent lengths: {lengths}")
        if not all(np.isfinite(current[name]).all() for name in ("X3d", "dist_best", "scoreA")):
            raise ValueError("Decoded coordinates, distances, or scores contain non-finite values")
        gene_count = len(current["gns_names"])
        codes = current["icodesN"]
        if codes.size and (codes.min() < 0 or codes.max() >= gene_count):
            raise ValueError("Decoded gene indices fall outside gns_names")
        report.update({
            "keys": sorted(current.files),
            "molecule_count": molecule_count,
            "gene_count": gene_count,
            "array_lengths": lengths,
            "finite": True,
            "gene_index_min": int(codes.min()) if codes.size else None,
            "gene_index_max": int(codes.max()) if codes.size else None,
        })

        if args.reference:
            with np.load(args.reference, allow_pickle=True) as reference:
                same_keys = set(current.files) == set(reference.files)
                equality = {
                    name: arrays_equal(current[name], reference[name])
                    for name in sorted(set(current.files) & set(reference.files))
                }
                report["reference"] = str(args.reference)
                report["reference_molecule_count"] = len(reference["X3d"])
                report["reference_gene_count"] = len(reference["gns_names"])
                report["same_keys_as_reference"] = same_keys
                report["arrays_equal_to_reference"] = equality
                report["exact_match"] = same_keys and all(equality.values())

    output = json.dumps(report, indent=2)
    print(output)
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(output + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
