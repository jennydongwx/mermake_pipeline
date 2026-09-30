"""Validate every fitting artifact for one FOV before downstream rules run."""
import argparse
from pathlib import Path
import json
import numpy as np


parser = argparse.ArgumentParser()
parser.add_argument("--directory", type=Path, required=True)
parser.add_argument("--fov", required=True)
parser.add_argument("--hybes", required=True)
parser.add_argument("--colors", required=True)
parser.add_argument("--version", required=True)
parser.add_argument("--report", type=Path, required=True)
args = parser.parse_args()

hybes = args.hybes.split(",")
colors = args.colors.split(",")
dapi_files = [args.directory / f"{args.fov}--{hybe}--dapiFeatures.npz" for hybe in hybes]
fit_files = [args.directory / f"{args.fov}--{hybe}--col{color}__Xhfits.npz"
             for hybe in hybes for color in colors]
counts = {}
errors = []
expected_version = args.version

for filename in dapi_files:
    try:
        with np.load(filename, allow_pickle=False) as data:
            version = str(data["version"].item())
            if version != expected_version:
                raise ValueError(f"version {version}, expected {expected_version}")
            for key in ("Xh_plus", "Xh_minus"):
                array = data[key]
                if array.ndim != 2 or array.shape[1] != 8 or not np.isfinite(array).all():
                    raise ValueError(f"{key} has invalid shape or nonfinite values")
                counts[f"{Path(filename).name}:{key}"] = len(array)
    except Exception as exc:
        errors.append({"file": filename, "error": str(exc)})

for filename in fit_files:
    try:
        with np.load(filename, allow_pickle=False) as data:
            version = str(data["version"].item())
            if version != expected_version:
                raise ValueError(f"version {version}, expected {expected_version}")
            array = data["Xh"]
            if array.ndim != 2 or array.shape[1] != 8 or not np.isfinite(array).all():
                raise ValueError("Xh has invalid shape or nonfinite values")
            counts[f"{Path(filename).name}:Xh"] = len(array)
    except Exception as exc:
        errors.append({"file": filename, "error": str(exc)})

if errors:
    raise ValueError(json.dumps(errors, indent=2))

report = args.report
report.parent.mkdir(parents=True, exist_ok=True)
report.write_text(json.dumps({"status": "passed", "version": expected_version, "counts": counts}, indent=2))
