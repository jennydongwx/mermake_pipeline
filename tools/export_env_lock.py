"""Regenerate environments/requirements-*.lock.txt from a working environment.

Run with the Python of the environment to export (the validated one), from the
repository root:

    conda activate cellpose_upgrade
    python tools\\export_env_lock.py

It starts from the packages pipeline steps 2-6 (and the analysis notebooks)
import, follows each installed package's declared dependencies, and pins every
package reached at its installed version. Packages the pipeline never reaches
are left out. OVERRIDES replaces versions that can no longer be installed.
"""
from __future__ import annotations

import re
import sys
from datetime import date
from importlib import metadata
from pathlib import Path
from typing import Dict, List, Set, Tuple

from packaging.requirements import Requirement

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "environments"

# Top-level packages imported by steps 2-6 (src/mermake_pipeline, helpers included).
PIPELINE_ROOTS = [
    "numpy", "scipy", "pandas", "pyarrow", "joblib", "tqdm", "matplotlib", "opencv-python",
    "dask[array]", "zarr", "numcodecs", "torch", "cellpose", "napari", "PyQt5", "networkx",
    "anndata", "scikit-image", "h5py", "tomli",
]
# Extra packages for running the pipeline and analysis notebooks.
NOTEBOOK_ROOTS = ["jupyterlab", "ipywidgets", "ipykernel", "scanpy", "seaborn", "leidenalg", "igraph", "psutil"]

TORCH_INDEX = "https://download.pytorch.org/whl/cu118"
# name -> (version to pin, reason). For installed versions that are no longer installable.
OVERRIDES = {
    "imagecodecs": ("2023.3.16", "cellpose_upgrade has 2023.1.23, which was yanked and its wheels removed "
                                 "from PyPI;\n# 2023.3.16 is the nearest release with a Windows Python 3.8 "
                                 "wheel (used only for compressed TIFF I/O)."),
}


def canonical(name: str) -> str:
    return re.sub(r"[-_.]+", "-", name).lower()


def installed() -> Dict[str, metadata.Distribution]:
    return {canonical(d.metadata["Name"]): d for d in metadata.distributions() if d.metadata["Name"]}


def closure(roots: List[str], dists: Dict[str, metadata.Distribution]) -> Set[str]:
    """Every installed package reachable from ``roots`` through declared dependencies."""
    extras_done: Dict[str, Set[str]] = {}
    stack: List[Tuple[Requirement, str]] = [(Requirement(r), "root") for r in roots]
    missing = []
    while stack:
        req, parent = stack.pop()
        name = canonical(req.name)
        if name not in dists:
            missing.append(f"{req} (needed by {parent})")
            continue
        done = extras_done.get(name)
        wanted = set(req.extras)
        if done is not None and wanted <= done:
            continue
        first_visit = done is None
        new_extras = wanted - (done or set())
        extras_done[name] = (done or set()) | wanted
        for text in dists[name].requires or []:
            sub = Requirement(text)
            marker = sub.marker
            if marker is None:
                include = first_visit
            elif "extra" in str(marker):
                include = any(marker.evaluate({"extra": extra}) for extra in new_extras)
            else:
                include = first_visit and marker.evaluate({"extra": ""})
            if include:
                stack.append((sub, name))
    if missing:
        sys.exit("Not installed in this environment:\n  " + "\n  ".join(sorted(set(missing))))
    return set(extras_done)


def write_lock(path: Path, names: Set[str], dists: Dict[str, metadata.Distribution], what: str, torch: bool) -> None:
    lines = [
        f"# Exact pins exported from the working `{Path(sys.prefix).name}` environment "
        f"(Python {sys.version.split()[0]}, Windows)",
        f"# on {date.today().isoformat()}: {what}, plus every package they depend on, at the installed version.",
        "# Regenerate with tools/export_env_lock.py; do not edit by hand.",
    ]
    if torch:
        lines += ["# torch is the CUDA 11.8 build from PyTorch's index (bundles its own CUDA runtime).",
                  f"--extra-index-url {TORCH_INDEX}"]
    else:
        lines.append("# Packages already in requirements-pipeline.lock.txt are not repeated here.")
    for name in sorted(names, key=lambda n: dists[n].metadata["Name"].lower()):
        display = dists[name].metadata["Name"]
        version = dists[name].version
        if name in OVERRIDES:
            version, reason = OVERRIDES[name]
            lines.append(f"# {display}: {reason}")
        lines.append(f"{display}=={version}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    print(f"{path.relative_to(REPO)}: {len(names)} packages")


def main() -> int:
    dists = installed()
    core = closure(PIPELINE_ROOTS, dists)
    everything = closure(PIPELINE_ROOTS + NOTEBOOK_ROOTS, dists)
    write_lock(OUT / "requirements-pipeline.lock.txt", core, dists,
               "what pipeline steps 2-6 import", torch=True)
    write_lock(OUT / "requirements-notebook.lock.txt", everything - core, dists,
               "JupyterLab, ipykernel, scanpy, seaborn, leidenalg/igraph, psutil for the analysis notebooks",
               torch=False)
    print(f"left out {len(dists) - len(everything)} installed packages the pipeline does not need")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
