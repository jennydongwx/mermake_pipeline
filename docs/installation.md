# Installation on Windows (steps 2–6)

This sets up the Python environment for pipeline steps 2–6, which are drift
and decoding (or smFISH calling), segmentation, stitching, molecule assignment
and single cell, plus the analysis notebooks. Step 1 (MERMAKE fitting) runs in
its own environment and is not covered here.

The environment copies the package versions of `cellpose_upgrade`, the
environment the pipeline was validated in, as closely as Windows installers
allow. Python 3.8.19 comes from conda-forge. Every other package is pinned to
its exact installed version in two lock files:

| File | Contents |
| --- | --- |
| `environments/pipeline-windows.yaml` | The environment `mermake-pipeline`: Python, pip, and the two lock files below |
| `environments/requirements-pipeline.lock.txt` | 151 packages: what steps 2–6 import and everything those depend on, including `torch 2.0.1+cu118`, `cellpose 2.2`, `sdeconv 1.0.1` and `napari 0.4.16` |
| `environments/requirements-notebook.lock.txt` | 55 more for the notebooks: JupyterLab, ipykernel, leidenalg/igraph, psutil |

## Requirements for each PC

- **Windows 10 or 11, 64-bit, with internet access** for the installation.
- **Miniconda or Anaconda.** Any recent version works, because it only creates the environment.
- **An NVIDIA GPU with driver 452.39 or newer.** The PyTorch build includes its own CUDA 11.8 runtime, so you
  don't need to install the CUDA toolkit. Run `nvidia-smi` to see the GPU and driver version.
- **A GPU that PyTorch 2.0.1 supports.** That covers GTX 900/10-series, RTX 20/30/40-series, and Quadro/RTX A-series and
  similar (compute capability 5.0 to 9.0). **RTX 50-series (Blackwell, sm_120) is not supported.** Those GPUs need
  a newer PyTorch, which needs a newer Python, so the environment could no longer match. The check below reports this.
- **About 8 GB of free disk space** for the environment.

## Install

From a terminal with conda available (for example "Anaconda Prompt"):

```bat
git clone <repository URL> D:\mermake_pipeline
cd /d D:\mermake_pipeline
conda env create -f environments\pipeline-windows.yaml
conda activate mermake-pipeline
set PYTHONPATH=%CD%\src
python -m mermake_pipeline.check_env --run-tests
```

`conda env create` takes roughly 10–20 minutes, mostly downloading PyTorch.
`PYTHONPATH` makes the pipeline's own code importable; the launchers and the
notebooks set it themselves.

`check_env` reports each item as `ok`, `WARN` or `FAIL`, and the run passes only with no `FAIL`. It checks that:

- every installed package matches its lock-file version;
- every step 2–6 module imports, including Cellpose and napari;
- PyTorch can run on this PC's GPU. It checks the driver, that the GPU's architecture is in the PyTorch build, and
  runs a small CUDA calculation;
- the unit tests pass (with `--run-tests`).

A missing GPU is a warning, because steps 4–6 don't need one. Add `--require-gpu` to make it a failure.

To use the environment in Jupyter:

```bat
python -m ipykernel install --user --name mermake-pipeline --display-name "Python (mermake-pipeline)"
```

Cellpose downloads its `nuclei` model weights the first time segmentation
runs, into `%USERPROFILE%\.cellpose\models`. That needs internet access once;
copying that folder from another PC works too.

## Launchers

The `workflow\scripts\run_*.cmd` launchers for steps 2–6 activate the
environment through `workflow\scripts\_activate_env.cmd`, which no longer
contains a fixed user path. It finds conda from `CONDA_EXE`, or else from the
usual install folders: `%USERPROFILE%\anaconda3`, `miniconda3` and `miniforge3`,
their `%ProgramData%` equivalents, then `C:\anaconda3` and `C:\miniconda3`. It
uses the `mermake-pipeline` environment if it exists and `cellpose_upgrade`
otherwise, so the original PC keeps working unchanged.

To override either setting, set it before running, or save it permanently with `setx`:

```bat
setx MERMAKE_CONDA_ROOT "C:\Tools\miniconda3"
setx MERMAKE_ENV "mermake-pipeline"
```

## How the lock files were made, and where they differ

`tools\export_env_lock.py` parses every Python file in `src/` and collects
every third-party import, including imports inside functions. It adds a
few packages that are loaded indirectly (pyarrow for parquet files, PyQt5
for napari, h5py for `.h5ad`) and the notebook packages. It then follows
each installed package's declared dependencies and pins everything it
reaches at the installed version. Of the 273 packages in `cellpose_upgrade`,
67 aren't needed and are left out, for example omnipose, the Google Cloud
libraries, pyensembl, PyQt6 and pylint. All pinned
versions are consistent with each other's requirements.

The new environment is identical to `cellpose_upgrade` for every pinned package, with these exceptions:

- **imagecodecs 2023.3.16 instead of 2023.1.23.** The author withdrew 2023.1.23 and deleted its Windows wheels from
  PyPI. Only cellpose needs imagecodecs, to read compressed TIFFs, and no step 2–6 code path uses it.
- **The conda base packages differ.** `cellpose_upgrade` mixed packages from conda's `defaults` channel (MKL builds of
  NumPy and related libraries) with pip. Only Python and its runtime come from conda here, from conda-forge. The
  NumPy that `cellpose_upgrade` actually loads is pip's 1.23.5, and that's what the lock pins. Its conda record for
  NumPy 1.24.3 was out of date.
- **`opencv-python` and `opencv-python-headless` are both kept,** at the same version 4.7.0.72, as in
  `cellpose_upgrade`. They provide the same `cv2` module.
- **Four packages install from source rather than wheels:** asciitree, pynndescent, session_info and umap-learn.
  They're pure Python, so this needs no compiler.

`environments/decode-windows.yaml` was an earlier, partial version of this list and is superseded.

## Updating the environment

When a package version should change:

1. Make the change in a working environment and validate it.
2. Run `python tools\export_env_lock.py` with that environment active. This rewrites both lock files; review the diff.
3. Commit the lock files. On every PC, recreate the environment:

```bat
conda env remove -n mermake-pipeline
conda env create -f environments\pipeline-windows.yaml
python -m mermake_pipeline.check_env --run-tests
```

Recreating is more reliable than `conda env update` when pinned versions go down as well as up.

## Troubleshooting

- **The torch download fails or is very slow.** It comes from `download.pytorch.org` (about 2.5 GB). Check that the
  network or proxy allows that host.
- **`check_env` says the GPU architecture isn't supported, or a step fails with "no kernel image is available".** The
  GPU is newer than PyTorch 2.0.1 supports; see the requirements above.
- **`torch cannot see a CUDA GPU`.** Update the NVIDIA driver, and check that `nvidia-smi` works.
- **The napari window doesn't open over Remote Desktop.** Qt needs a display. Run the segmentation calibration
  review at the PC itself, or with a remote tool that provides OpenGL.
- **Byte-for-byte identical copies, or a PC without internet.** Pack a validated environment with
  [conda-pack](https://conda.github.io/conda-pack/) (`conda install -n base -c conda-forge conda-pack`):
  `conda pack -n mermake-pipeline -o mermake-pipeline.zip`. On the other PC, unzip it to a folder, run
  `Scripts\conda-unpack.exe` once from that folder, and set `MERMAKE_CONDA_ROOT` to the folder; the launchers then
  activate it with its own `Scripts\activate.bat`. The zip is several GB; keep it outside git.
