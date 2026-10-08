"""Invoke the native-Windows Module 6 runner from Snakemake under WSL."""
from pathlib import Path
import subprocess


def windows_path(path):
    return subprocess.check_output(
        ["wslpath", "-w", str(Path(path).resolve())], text=True
    ).strip()


output = Path(str(snakemake.output.adata))
output.parent.mkdir(parents=True, exist_ok=True)
manifest = output.parent / ".single_cell_fovs.txt"
manifest.write_text("\n".join(snakemake.params.fovs) + "\n", encoding="utf-8")
try:
    subprocess.check_call(
        [
            "/mnt/c/Windows/System32/cmd.exe", "/d", "/c",
            snakemake.params.launcher,
            snakemake.params.windows_config,
            "--stitched-file", snakemake.params.windows_stitched,
            "--output-file", snakemake.params.windows_output,
            "--fov-manifest", windows_path(manifest),
        ]
    )
finally:
    manifest.unlink(missing_ok=True)
