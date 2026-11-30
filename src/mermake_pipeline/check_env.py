"""Check that this Python environment can run mermake_pipeline steps 2-6.

    python -m mermake_pipeline.check_env              # versions, imports, GPU
    python -m mermake_pipeline.check_env --run-tests  # ... plus the unit tests
    python -m mermake_pipeline.check_env --require-gpu

Compares installed package versions with the lock files in ``environments/``,
imports every step 2-6 module, and checks that PyTorch can run on this PC's GPU.
Exit code 0 means everything required passed; warnings do not fail the check.
"""
from __future__ import annotations

import argparse
import importlib
import os
import platform
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Tuple

REPO = Path(__file__).resolve().parents[2]
LOCK_FILES = {
    "pipeline": REPO / "environments" / "requirements-pipeline.lock.txt",
    "notebook": REPO / "environments" / "requirements-notebook.lock.txt",
}
EXPECTED_PYTHON = (3, 8)
PIPELINE_MODULES = [
    "mermake_pipeline.helpers.ioMicroS6A",
    "mermake_pipeline.decoding",
    "mermake_pipeline.decoding_run",
    "mermake_pipeline.smfish_run",
    "mermake_pipeline.segmentation_run",
    "mermake_pipeline.stitching_run",
    "mermake_pipeline.assignment_run",
    "mermake_pipeline.single_cell",
    "cellpose.models",
    "napari",
    # imported inside helper functions (deconvolution, clustering), so list them explicitly
    "sdeconv.deconv",
    "sklearn",
    "scanpy",
]


class Report:
    def __init__(self) -> None:
        self.failures: List[str] = []
        self.warnings: List[str] = []

    def ok(self, message: str) -> None:
        print(f"  ok    {message}")

    def warn(self, message: str) -> None:
        self.warnings.append(message)
        print(f"  WARN  {message}")

    def fail(self, message: str) -> None:
        self.failures.append(message)
        print(f"  FAIL  {message}")


def _canonical(name: str) -> str:
    return re.sub(r"[-_.]+", "-", name).lower()


def read_lock(path: Path) -> Dict[str, str]:
    pins = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith(("#", "-")):
            continue
        name, _, version = line.partition("==")
        pins[_canonical(name)] = version.strip()
    return pins


def version_matches(installed: str, pinned: str) -> bool:
    """Compare like pip's ``==``: a pin without a ``+local`` suffix matches any build of that release.

    PyTorch's index serves e.g. ``torchvision 0.15.2+cu118`` for a ``==0.15.2`` pin.
    """
    if installed == pinned:
        return True
    if "+" in pinned:
        return False
    return installed.split("+", 1)[0] == pinned


def installed_versions() -> Dict[str, str]:
    from importlib import metadata

    versions = {}
    for dist in metadata.distributions():
        name = dist.metadata["Name"]
        if name:
            versions[_canonical(name)] = dist.version
    return versions


def check_python(report: Report) -> None:
    print("Python")
    version = sys.version_info
    text = f"{version.major}.{version.minor}.{version.micro} at {sys.executable}"
    if (version.major, version.minor) == EXPECTED_PYTHON:
        report.ok(text)
    else:
        report.fail(f"{text}; the lock files are for Python {EXPECTED_PYTHON[0]}.{EXPECTED_PYTHON[1]}")
    if platform.system() != "Windows":
        report.warn(f"running on {platform.system()}; the environment is built and validated for Windows")


def check_versions(report: Report, groups: List[str]) -> None:
    installed = installed_versions()
    for group in groups:
        path = LOCK_FILES[group]
        print(f"Package versions ({path.name})")
        if not path.exists():
            report.fail(f"missing lock file {path}")
            continue
        pins = read_lock(path)
        missing = sorted(name for name in pins if name not in installed)
        different = sorted(
            (name, pins[name], installed[name]) for name in pins
            if name in installed and not version_matches(installed[name], pins[name])
        )
        variants = sorted(
            (name, installed[name]) for name in pins
            if name in installed and installed[name] != pins[name]
            and version_matches(installed[name], pins[name])
        )
        for name in missing:
            report.fail(f"{name}=={pins[name]} is not installed")
        for name, wanted, have in different:
            report.fail(f"{name}: installed {have}, lock file pins {wanted}")
        if not missing and not different:
            report.ok(f"all {len(pins)} pinned packages match")
            for name, have in variants:
                print(f"        ({name} {have} is a build of the pinned release, as pip allows)")


def check_imports(report: Report) -> None:
    print("Imports")
    sys.path.insert(0, str(REPO / "src"))
    for module in PIPELINE_MODULES:
        try:
            importlib.import_module(module)
        except Exception as error:  # report every failure, keep going
            report.fail(f"import {module}: {type(error).__name__}: {error}")
        else:
            report.ok(f"import {module}")


def _nvidia_smi() -> Tuple[str, str]:
    exe = shutil.which("nvidia-smi")
    if not exe:
        return "", ""
    try:
        out = subprocess.run(
            [exe, "--query-gpu=name,driver_version", "--format=csv,noheader"],
            capture_output=True, text=True, timeout=30,
        ).stdout.strip().splitlines()
    except Exception:
        return "", ""
    if not out:
        return "", ""
    name, _, driver = out[0].partition(",")
    return name.strip(), driver.strip()


def check_gpu(report: Report, require_gpu: bool) -> None:
    print("GPU (steps 2-3 use it for drift/deconvolution and Cellpose)")
    flag = report.fail if require_gpu else report.warn
    gpu_name, driver = _nvidia_smi()
    if driver:
        major = int(driver.split(".")[0])
        if major < 452:
            report.fail(f"NVIDIA driver {driver} is too old for CUDA 11.8 (need 452.39 or newer)")
        else:
            report.ok(f"{gpu_name}, NVIDIA driver {driver}")
    try:
        import torch
    except Exception as error:
        report.fail(f"import torch: {error}")
        return
    report.ok(f"torch {torch.__version__}, built for CUDA {torch.version.cuda}")
    if not torch.cuda.is_available():
        flag("torch cannot see a CUDA GPU; GPU steps will fail or run on CPU "
             "(check the NVIDIA driver, or that this PC has an NVIDIA GPU)")
        return
    name = torch.cuda.get_device_name(0)
    major, minor = torch.cuda.get_device_capability(0)
    arch = f"sm_{major}{minor}"
    built = torch.cuda.get_arch_list()
    # Compiled code for sm_XY also runs on the same major version with a higher minor (sm_86 -> sm_89).
    compatible = any(
        a.startswith("sm_") and int(a[3:-1]) == major and int(a[-1]) <= minor for a in built
    ) or any(a.startswith("compute_") and (int(a[8:-1]), int(a[-1])) <= (major, minor) for a in built)
    try:
        x = torch.randn(256, 256, device="cuda")
        value = float((x @ x).sum().item())
        assert value == value  # not NaN
    except Exception as error:
        hint = "" if compatible else (
            f" {name} is {arch}, which torch {torch.__version__} was not built for ({', '.join(built)});"
            " newer GPUs such as RTX 50-series (sm_120) need a newer PyTorch, which needs Python >= 3.9.")
        report.fail(f"CUDA computation on {name} failed: {error}.{hint}")
        return
    memory = torch.cuda.get_device_properties(0).total_memory / 1e9
    report.ok(f"CUDA works on {name} ({arch}, {memory:.0f} GB)")


def check_cellpose_weights(report: Report) -> None:
    print("Cellpose model weights")
    folder = Path.home() / ".cellpose" / "models"
    if any(folder.glob("nucleitorch_*")):
        report.ok(f"nuclei model found in {folder}")
    else:
        report.warn(f"nuclei model not in {folder}; Cellpose downloads it on first use (needs internet)")


def run_tests(report: Report) -> None:
    print("Unit tests (python -m unittest discover tests)")
    result = subprocess.run(
        [sys.executable, "-m", "unittest", "discover", "-s", "tests"],
        cwd=str(REPO), env={**os.environ, "PYTHONPATH": str(REPO / "src")},
        capture_output=True, text=True,
    )
    tail = (result.stderr or result.stdout).strip().splitlines()[-3:]
    if result.returncode == 0:
        report.ok(" / ".join(tail))
    else:
        print((result.stderr or result.stdout)[-4000:])
        report.fail("unit tests failed: " + " / ".join(tail))


def main() -> int:
    parser = argparse.ArgumentParser(description="Check the mermake_pipeline steps 2-6 environment")
    parser.add_argument("--no-notebook", action="store_true",
                        help="Skip the notebook lock file (pipeline packages only)")
    parser.add_argument("--require-gpu", action="store_true", help="Fail instead of warn without a usable GPU")
    parser.add_argument("--run-tests", action="store_true", help="Also run the unit tests")
    args = parser.parse_args()

    report = Report()
    check_python(report)
    check_versions(report, ["pipeline"] if args.no_notebook else ["pipeline", "notebook"])
    check_imports(report)
    check_gpu(report, args.require_gpu)
    check_cellpose_weights(report)
    if args.run_tests:
        run_tests(report)

    print()
    if report.failures:
        print(f"FAILED: {len(report.failures)} problem(s), {len(report.warnings)} warning(s)")
        return 1
    print(f"PASSED with {len(report.warnings)} warning(s)" if report.warnings else "PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
