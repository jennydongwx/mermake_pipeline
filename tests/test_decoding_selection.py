"""Decoding: codebook-bit filter, round discovery, per-library settings, FOV selection."""
import contextlib
import importlib
import importlib.util
import io
import sys
import types
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

try:
    import torch  # noqa: F401  (decoding.py imports it at module level)
except ImportError:
    # Without torch, import decoding.py against a stand-in; the functions tested
    # here do not use torch. Remove it afterwards so it cannot leak.
    _torch = types.ModuleType("torch")
    _torch.Tensor = type("Tensor", (), {})
    sys.modules["torch"] = _torch
    try:
        decoding = importlib.import_module("mermake_pipeline.decoding")
    finally:
        sys.modules.pop("torch", None)
else:
    decoding = importlib.import_module("mermake_pipeline.decoding")

from mermake_pipeline import decoding_cli
from mermake_pipeline.decoding_run import (
    discover_hybe_rounds, gene_set_fovs, load_run_config, params_for, resolve_hybe_rounds, run_decoding,
)

ROUNDS_S0 = ["R1_MER_s0__P3_A1", "R2_MER_s0__P3_A4", "R10_MER_s0__P3_C4"]
ROUNDS_S1 = ["R11_MER_s1__P3_C7"]
ROUNDS_B = ["B1_MER", "B2_MER", "B9_MER"]


def fit_folder(root: Path, name: str, rounds, fovs, isets=(1,)) -> Path:
    folder = root / name
    folder.mkdir(parents=True, exist_ok=True)
    for iset in isets:
        for fov in fovs:
            for tag in rounds:
                (folder / f"Conv_zscan{iset}_{fov:03d}--{tag}_set{iset}--dapiFeatures.npz").touch()
    return folder


def write_toml(root: Path, run: str, gene_sets: str) -> Path:
    path = root / "decoding.toml"
    path.write_text(f"""
[run]
{run}
[decode]
ncols = 3
intensity_threshold = 2000
[execution]
n_jobs = 1
joblib_verbose = 0
recompute_medh = true
{gene_sets}
""")
    return path


def gene_set(root: Path, name: str, rounds, folder: str, extra: str = "") -> str:
    rounds_value = rounds if isinstance(rounds, str) and rounds.startswith('"') else rounds
    return f"""
[[gene_sets]]
name = "{name}"
hybe_rounds = {rounds_value}
codebook = '{(root / "cb.csv").as_posix()}'
fitting_folder = '{(root / folder).as_posix()}'
output_folder = '{(root / ("out_" + name)).as_posix()}'
helper_folder = '{(root / "helpers").as_posix()}'
medh_file = '{(root / "helpers" / ("medH_" + name + ".npz")).as_posix()}'
reference_round = "R1_MER_s0__P3_A1"
reference_folder = '{(root / "pancan_fit").as_posix()}'
{extra}
"""


class BitFilterTests(unittest.TestCase):
    def test_drops_spots_in_bits_the_codebook_does_not_have(self):
        XH = np.zeros((6, 10))
        XH[:, -1] = [0, 5, 19, 20, 21, 20]
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            kept = decoding.drop_bits_outside_codebook(XH, nbits=20)
        np.testing.assert_array_equal(kept[:, -1], [0, 5, 19])
        self.assertIn("Dropping 3 spots from bits [20, 21]", out.getvalue())

    def test_keeps_everything_when_bits_match(self):
        XH = np.zeros((3, 10)); XH[:, -1] = [0, 1, 2]
        with contextlib.redirect_stdout(io.StringIO()) as out:
            kept = decoding.drop_bits_outside_codebook(XH, nbits=3)
        self.assertEqual(len(kept), 3)
        self.assertEqual(out.getvalue(), "")


class RoundDiscoveryTests(unittest.TestCase):
    def test_pattern_picks_library_rounds_in_numeric_order(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            fit = fit_folder(root, "pancan_fit", ROUNDS_S1 + ROUNDS_S0[::-1], [47, 48])
            self.assertEqual(discover_hybe_rounds(fit, "R*_s0__*", 1), tuple(ROUNDS_S0))
            self.assertEqual(discover_hybe_rounds(fit, "R*_s1__*", 1), tuple(ROUNDS_S1))
            with self.assertRaisesRegex(FileNotFoundError, "No rounds matching"):
                discover_hybe_rounds(fit, "R*_s2__*", 1)
            with self.assertRaisesRegex(FileNotFoundError, "No rounds"):
                discover_hybe_rounds(fit, "R*_s0__*", 2)


class ConfigTests(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.root = Path(self.tmp.name)
        fit_folder(self.root, "pancan_fit", ROUNDS_S0 + ROUNDS_S1, [47, 48, 64, 96], isets=(1, 2))
        fit_folder(self.root, "brbb_fit", ROUNDS_B, [47, 48, 127])

    def tearDown(self):
        self.tmp.cleanup()

    def config(self, run, *gene_sets):
        return load_run_config(write_toml(self.root, run, "".join(gene_sets)))

    def test_per_library_overrides_and_patterns(self):
        config = self.config(
            "isets = [1]",
            gene_set(self.root, "RNAs0", '"R*_s0__*"', "pancan_fit", "intensity_threshold = 4000"),
            gene_set(self.root, "BRBB", '"B*_MER"', "brbb_fit", "intensity_threshold = 3600"),
            gene_set(self.root, "RNAs1", f"{ROUNDS_S1!r}".replace("'", '"'), "pancan_fit"),
        )
        rnas0, brbb, rnas1 = config.gene_sets
        self.assertEqual(params_for(config, rnas0).intensity_threshold, 4000)
        self.assertEqual(params_for(config, brbb).intensity_threshold, 3600)
        self.assertEqual(params_for(config, rnas1).intensity_threshold, 2000)   # global
        self.assertEqual(params_for(config, brbb).ncols, 3)                      # inherited
        resolved = resolve_hybe_rounds(config)
        self.assertEqual(resolved.gene_sets[0].hybe_rounds, tuple(ROUNDS_S0))
        self.assertEqual(resolved.gene_sets[1].hybe_rounds, tuple(ROUNDS_B))
        self.assertEqual(resolved.gene_sets[2].hybe_rounds, tuple(ROUNDS_S1))
        with self.assertRaisesRegex(RuntimeError, "not resolved"):
            rnas0.hybes_for_tissue(1)

    def test_fovs_default_to_all_fitted_fovs_per_library(self):
        config = self.config("isets = [1]",
                             gene_set(self.root, "RNAs0", '"R*_s0__*"', "pancan_fit"),
                             gene_set(self.root, "BRBB", '"B*_MER"', "brbb_fit"))
        self.assertEqual(config.fovs, "all")
        pancan, brbb = config.gene_sets
        self.assertEqual(gene_set_fovs(config, pancan)[1],
                         ("Conv_zscan1_047", "Conv_zscan1_048", "Conv_zscan1_064", "Conv_zscan1_096"))
        self.assertEqual(gene_set_fovs(config, brbb)[1],
                         ("Conv_zscan1_047", "Conv_zscan1_048", "Conv_zscan1_127"))

    def test_fov_ranges_tables_and_missing_fovs(self):
        config = self.config('fovs = { set1 = "47:48,96", set2 = "64" }',
                             gene_set(self.root, "RNAs0", '"R*_s0__*"', "pancan_fit"))
        self.assertEqual(config.isets, (1, 2))
        self.assertEqual(gene_set_fovs(config, config.gene_sets[0]),
                         {1: ("Conv_zscan1_047", "Conv_zscan1_048", "Conv_zscan1_096"),
                          2: ("Conv_zscan2_064",)})
        with self.assertRaisesRegex(ValueError, r"not found.*\[49\]"):
            gene_set_fovs(config, config.gene_sets[0], isets=[1], fovs="47:49")

    def test_legacy_tissues_and_template_unchanged_and_exclusive(self):
        config = self.config('isets = [1]\n[tissues]\nset1 = ["Conv_zscan1_064"]',
                             gene_set(self.root, "RNAs0", f"{ROUNDS_S0!r}".replace("'", '"'), "pancan_fit"))
        self.assertIsNone(config.fovs)
        self.assertEqual(gene_set_fovs(config, config.gene_sets[0]), {1: ("Conv_zscan1_064",)})
        with self.assertRaisesRegex(ValueError, "not several"):
            self.config('isets = [1]\nfovs = "all"\n[tissues]\nset1 = ["Conv_zscan1_064"]',
                        gene_set(self.root, "RNAs0", '"R*_s0__*"', "pancan_fit"))

    def test_unknown_gene_set_key_is_an_error(self):
        with self.assertRaisesRegex(ValueError, "unknown keys.*th_h"):
            self.config("isets = [1]", gene_set(self.root, "RNAs0", '"R*_s0__*"', "pancan_fit", "th_h = 4000"))


class RunTests(unittest.TestCase):
    def test_each_library_calibrates_once_then_decodes_its_fovs_with_its_settings(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            fit_folder(root, "pancan_fit", ROUNDS_S0, [47, 48])
            fit_folder(root, "brbb_fit", ROUNDS_B, [47, 127])
            config = load_run_config(write_toml(
                root, 'isets = [1]\nfovs = "all"',
                gene_set(root, "RNAs0", '"R*_s0__*"', "pancan_fit", "intensity_threshold = 4000")
                + gene_set(root, "BRBB", '"B*_MER"', "brbb_fit", "intensity_threshold = 3600")))
            calls = []

            def fake_main(**kwargs):
                calls.append(kwargs)
                Path(kwargs["medH_fl"]).parent.mkdir(parents=True, exist_ok=True)
                Path(kwargs["medH_fl"]).touch()
                return object()

            with patch.object(decoding, "main", side_effect=fake_main):
                results = run_decoding(config)
            self.assertEqual(len(results), 4)
            by_lib = {}
            for call in calls:
                by_lib.setdefault(Path(call["save_folder"]).name, []).append(call)
            pancan, brbb = by_lib["out_RNAs0"], by_lib["out_BRBB"]
            self.assertTrue(pancan[0]["recompute_medh"])                 # calibration first
            self.assertEqual([c["fov"] for c in pancan[1:]], ["Conv_zscan1_047", "Conv_zscan1_048"])
            self.assertEqual([c["fov"] for c in brbb[1:]], ["Conv_zscan1_047", "Conv_zscan1_127"])
            self.assertEqual({c["th_h"] for c in pancan}, {4000})
            self.assertEqual({c["th_h"] for c in brbb}, {3600})
            self.assertEqual(pancan[1]["htags"], tuple(f"{r}_set1" for r in ROUNDS_S0))
            self.assertEqual(brbb[1]["htags"], tuple(f"{r}_set1" for r in ROUNDS_B))
            self.assertEqual(brbb[1]["htagref"], "R1_MER_s0__P3_A1_set1")  # shared reference round


    def _two_fov_config(self, root, on_error=None):
        fit_folder(root, "pancan_fit", ROUNDS_S0, [47, 48, 49])
        path = write_toml(root, 'isets = [1]\nfovs = "all"',
                          gene_set(root, "RNAs0", '"R*_s0__*"', "pancan_fit"))
        if on_error:
            path.write_text(path.read_text().replace("[execution]", f'[execution]\non_error = "{on_error}"'))
        return load_run_config(path)

    @staticmethod
    def _fake_main_failing_on(bad_fov):
        def fake_main(**kwargs):
            Path(kwargs["medH_fl"]).parent.mkdir(parents=True, exist_ok=True)
            Path(kwargs["medH_fl"]).touch()
            if kwargs["fov"] == bad_fov and not kwargs["recompute_medh"]:
                raise RuntimeError("[enforce fail at alloc_cpu.cpp:72] data. DefaultCPUAllocator: "
                                   "not enough memory: you tried to allocate 80078541616 bytes")
            return object()
        return fake_main

    def test_failing_fov_is_recorded_and_the_rest_continue(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            config = self._two_fov_config(root)
            self.assertEqual(config.execution.on_error, "skip")              # default
            with patch.object(decoding, "main", side_effect=self._fake_main_failing_on("Conv_zscan1_048")), \
                    contextlib.redirect_stdout(io.StringIO()):
                results = run_decoding(config)
            from mermake_pipeline.decoding_run import failed_results
            self.assertEqual(len(results), 3)
            self.assertEqual(len(failed_results(results)), 1)
            self.assertIn("Conv_zscan1_048: RuntimeError: [enforce fail", failed_results(results)[0])
            self.assertTrue(results[0].endswith("success") and results[2].endswith("success"))
            out = root / "out_RNAs0"
            import csv
            rows = list(csv.DictReader((out / "failed_fovs.csv").open()))
            self.assertEqual([(r["gene_set"], r["iset"], r["fov"], r["error_type"]) for r in rows],
                             [("RNAs0", "1", "Conv_zscan1_048", "RuntimeError")])
            self.assertIn("80078541616 bytes", rows[0]["message"])
            log = (out / "failed_fovs.log").read_text()
            self.assertIn("Traceback", log)
            self.assertIn("Conv_zscan1_048", log)
            with patch.object(decoding, "main", side_effect=self._fake_main_failing_on("Conv_zscan1_048")), \
                    contextlib.redirect_stdout(io.StringIO()):
                run_decoding(config)                                          # a rerun appends
            self.assertEqual(len(list(csv.DictReader((out / "failed_fovs.csv").open()))), 2)

    def test_on_error_raise_stops_the_run(self):
        with TemporaryDirectory() as folder:
            config = self._two_fov_config(Path(folder), on_error="raise")
            with patch.object(decoding, "main", side_effect=self._fake_main_failing_on("Conv_zscan1_048")), \
                    self.assertRaisesRegex(RuntimeError, "not enough memory"):
                run_decoding(config)
            self.assertFalse((Path(folder) / "out_RNAs0" / "failed_fovs.csv").exists())

    def test_bad_on_error_value_is_a_config_error(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            fit_folder(root, "pancan_fit", ROUNDS_S0, [47])
            path = write_toml(root, 'isets = [1]\nfovs = "all"', gene_set(root, "RNAs0", '"R*_s0__*"', "pancan_fit"))
            path.write_text(path.read_text().replace("[execution]", '[execution]\non_error = "ignore"'))
            with self.assertRaisesRegex(ValueError, "on_error"):
                load_run_config(path)


class CliTests(unittest.TestCase):
    def run_cli(self, *args):
        out = io.StringIO()
        with patch.object(sys, "argv", ["decoding_cli", *args]), contextlib.redirect_stdout(out):
            code = decoding_cli.main()
        return code, out.getvalue()

    def test_list_shows_rounds_thresholds_and_fovs_without_decoding(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            fit_folder(root, "pancan_fit", ROUNDS_S0, [47, 48, 96])
            path = write_toml(root, "isets = [1]",
                              gene_set(root, "RNAs0", '"R*_s0__*"', "pancan_fit", "intensity_threshold = 4000"))
            with patch.object(decoding_cli, "run_decoding") as run:
                code, out = self.run_cli(str(path), "--fovs", "47:48", "--list")
                run.assert_not_called()
            self.assertEqual(code, 0)
            self.assertIn("[RNAs0] 3 rounds, intensity_threshold=4000", out)
            self.assertIn("R10_MER_s0__P3_C4", out)
            self.assertIn("set1: 2 FOVs: Conv_zscan1_047, Conv_zscan1_048", out)

    def test_cli_exits_1_and_points_to_the_table_when_a_fov_failed(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            fit_folder(root, "pancan_fit", ROUNDS_S0, [47])
            path = write_toml(root, 'isets = [1]\nfovs = "all"', gene_set(root, "RNAs0", '"R*_s0__*"', "pancan_fit"))
            with patch.object(decoding_cli, "run_decoding",
                              return_value=["RNAs0 set1 Conv_zscan1_047: success",
                                            "FAILED RNAs0 set1 Conv_zscan1_048: RuntimeError: x"]):
                code, out = self.run_cli(str(path))
            self.assertEqual(code, 1)
            self.assertIn("1 of 2 FOV tasks failed and were skipped", out)
            self.assertIn("failed_fovs.csv", out)

    def test_single_fov_mode_still_works(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            fit_folder(root, "pancan_fit", ROUNDS_S0, [64])
            path = write_toml(root, "isets = [1]",
                              gene_set(root, "RNAs0", f"{ROUNDS_S0!r}".replace("'", '"'), "pancan_fit"))
            with patch.object(decoding_cli, "run_decoding", return_value=["ok"]) as run:
                self.assertEqual(self.run_cli(str(path), "--fov", "Conv_zscan1_064", "--iset", "1")[0], 0)
            config = run.call_args[0][0]
            self.assertEqual(config.fovs_by_iset, {1: ("Conv_zscan1_064",)})
            self.assertIsNone(config.fovs)
            self.assertEqual(config.execution.calibration_fov, "Conv_zscan1_064")


if __name__ == "__main__":
    unittest.main()
