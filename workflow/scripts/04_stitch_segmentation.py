"""Invoke the native-Windows Module 4 runner from Snakemake under WSL."""
from pathlib import Path
import subprocess


def windows_path(path):
    return subprocess.check_output(
        ["wslpath", "-w", str(Path(path).resolve())], text=True
    ).strip()


output = Path(str(snakemake.output.segmentation))
output.parent.mkdir(parents=True, exist_ok=True)
manifest = output.with_suffix(output.suffix + ".inputs.txt")
manifest.write_text(
    "\n".join(windows_path(path) for path in snakemake.input.segmentations) + "\n",
    encoding="utf-8",
)
try:
    subprocess.check_call(
        [
            "/mnt/c/Windows/System32/cmd.exe", "/d", "/c",
            snakemake.params.launcher,
            snakemake.params.windows_config,
            "--segmentation-manifest", windows_path(manifest),
            "--segmentation-folder", snakemake.params.windows_folder,
            "--output-file", snakemake.params.windows_output,
        ]
    )
finally:
    manifest.unlink(missing_ok=True)
