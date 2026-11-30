"""Regenerate environments/requirements-*.lock.txt from a working environment.

Run with the Python of the environment to export (the validated one), from the
repository root:

    conda activate cellpose_upgrade
    python tools\\export_env_lock.py

It starts from every package imported anywhere in src/ (found by parsing the
code, including imports inside functions) plus a few listed extras and the
analysis-notebook packages, follows each installed package's declared dependencies, and pins every
package reached at its installed version. Packages the pipeline never reaches
are left out. OVERRIDES replaces versions that can no longer be installed.
"""
from __future__ import annotations

import ast
import re
import sys
from datetime import date
import importlib.util
from importlib import metadata
from pathlib import Path
from typing import Dict, List, Set, Tuple

from packaging.requirements import Requirement

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "environments"

# Packages steps 2-6 need beyond what the source imports. Everything the code
# imports (anywhere, including inside functions) is found by scanning src/;
# these are loaded indirectly: pyarrow (pandas writes the step 5 parquet files),
# PyQt5 (napari's viewer), dask[array] extras, h5py (anndata's .h5ad files).
EXTRA_PIPELINE_ROOTS = ["dask[array]", "pyarrow", "PyQt5", "opencv-python", "h5py"]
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


def module_to_distributions(dists: Dict[str, metadata.Distribution]) -> Dict[str, Set[str]]:
    """Map importable top-level module names to the distributions that install them."""
    mapping: Dict[str, Set[str]] = {}
    for key, dist in dists.items():
        names = set((dist.read_text("top_level.txt") or "").split())
        for file in dist.files or []:
            first = str(file).replace("\\", "/").split("/")[0]
            if first.endswith(".py"):
                names.add(first[:-3])
            elif "." not in first and first not in ("..", "__pycache__"):
                names.add(first)
        for name in names:
            mapping.setdefault(name, set()).add(key)
    return mapping


def source_roots(dists: Dict[str, metadata.Distribution]) -> List[str]:
    """Distributions providing every third-party module imported anywhere in src/."""
    modules: Dict[str, Set[str]] = {}
    for path in sorted((REPO / "src").rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"), str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                found = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                found = [node.module]
            else:
                continue
            for name in found:
                modules.setdefault(name.split(".")[0], set()).add(path.name)
    providers = module_to_distributions(dists)
    roots, unresolved = set(), []
    for module, users in sorted(modules.items()):
        if module == "mermake_pipeline":
            continue
        if module in providers:
            candidates = providers[module]
            # Prefer the distribution named like the module (cellpose over cellpose-omni).
            exact = [c for c in candidates if c == canonical(module)]
            roots.update(exact or sorted(candidates))
            continue
        spec = importlib.util.find_spec(module)
        if spec is None:
            unresolved.append(f"{module} (imported in {', '.join(sorted(users))})")
        elif "site-packages" in (spec.origin or ""):
            unresolved.append(f"{module} (installed without package metadata)")
        # otherwise standard library
    if unresolved:
        print("Not mapped to an installed package (fine if the import is optional or for a newer Python):\n  "
              + "\n  ".join(unresolved))
    return sorted(dists[r].metadata["Name"] for r in roots)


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
    pipeline_roots = source_roots(dists) + EXTRA_PIPELINE_ROOTS
    print("pipeline roots:", ", ".join(pipeline_roots))
    core = closure(pipeline_roots, dists)
    everything = closure(pipeline_roots + NOTEBOOK_ROOTS, dists)
    write_lock(OUT / "requirements-pipeline.lock.txt", core, dists,
               "what pipeline steps 2-6 import", torch=True)
    write_lock(OUT / "requirements-notebook.lock.txt", everything - core, dists,
               "JupyterLab, ipykernel, scanpy, seaborn, leidenalg/igraph, psutil for the analysis notebooks",
               torch=False)
    print(f"left out {len(dists) - len(everything)} installed packages the pipeline does not need")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
