"""Invoke the native-Windows Module 5 runner from Snakemake under WSL."""
from pathlib import Path
import subprocess


def windows_path(path):
    return subprocess.check_output(
        ["wslpath", "-w", str(Path(path).resolve())], text=True
    ).strip()


first_output = Path(str(snakemake.output.counts[0]))
first_output.parent.mkdir(parents=True, exist_ok=True)
manifest = first_output.parent / ".assignment_fovs.txt"
manifest.write_text("\n".join(snakemake.params.fovs) + "\n", encoding="utf-8")
try:
    subprocess.check_call(
        [
            "/mnt/c/Windows/System32/cmd.exe", "/d", "/c",
            snakemake.params.launcher,
            snakemake.params.windows_config,
            "--stitched-file", snakemake.params.windows_stitched,
            "--decoded-folder", snakemake.params.windows_decoded,
            "--output-folder", snakemake.params.windows_output,
            "--fov-manifest", windows_path(manifest),
            "--library-suffix", snakemake.params.library_suffix,
        ]
    )
finally:
    manifest.unlink(missing_ok=True)
