"""Create a per-FOV MERMAKE TOML whose outputs match the Snakemake rule."""
from pathlib import Path
import pickle
import re


source = Path(str(snakemake.input.base))
text = source.read_text(encoding="utf-8-sig")

replacements = {
    "hyb_range": repr(str(snakemake.params.hyb_range)),
    "output_folder": repr(str(snakemake.params.windows_output)),
    "fov_range": repr(f"{snakemake.params.fov_number}:{snakemake.params.fov_number}"),
    "hyb_save": repr("{fov}--{tag}--col{icol}__Xhfits.npz"),
    "dapi_save": repr("{fov}--{tag}--dapiFeatures.npz"),
    "drift_save": repr("trick_{fov}.pkl"),
    "redo": "false",
}
for key, value in replacements.items():
    text, count = re.subn(rf"^{key}\s*=.*$", f"{key} = {value}", text, count=1, flags=re.MULTILINE)
    if count != 1:
        raise ValueError(f"Expected exactly one {key!r} setting in {source}")

settings = Path(str(snakemake.output.settings))
settings.parent.mkdir(parents=True, exist_ok=True)
settings.write_text(text, encoding="utf-8")

sentinel = Path(str(snakemake.output.sentinel))
sentinel.parent.mkdir(parents=True, exist_ok=True)
with sentinel.open("wb") as handle:
    pickle.dump([[], [], "SKIP_INTERNAL_DRIFT", "NOT_A_DRIFT_RESULT"], handle)
