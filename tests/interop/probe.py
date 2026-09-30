"""Tiny Windows-only subprocess probe; does not import or execute MERMAKE."""
import sys
from pathlib import Path

if sys.platform != "win32":
    raise RuntimeError("This probe must execute in Windows Python")

out = Path("D:/mermake_pipeline/results/interop/snakemake")
mode = sys.argv[1]
if mode == "fail":
    print("INTENTIONAL_TEST_FAILURE: Windows Python exits with code 7", flush=True)
    sys.exit(7)
elif mode == "write":
    out.mkdir(parents=True, exist_ok=True)
    (out / "value.txt").write_text("45\n", encoding="utf-8")
    print("WINDOWS_WRITE_OK", sys.executable)
elif mode == "verify":
    value = (out / "value.txt").read_text(encoding="utf-8").strip()
    if value != "45":
        raise ValueError(f"Unexpected upstream value: {value!r}")
    (out / "verified.txt").write_text("WINDOWS_DEPENDENCY_OK\n", encoding="utf-8")
    print("WINDOWS_DEPENDENCY_OK", sys.executable)
else:
    raise ValueError(f"Unknown mode: {mode}")
