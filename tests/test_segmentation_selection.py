"""FOV selection for Module 3 `segment` (TOML [run] isets/fovs and CLI overrides)."""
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

try:
    importlib.import_module("mermake_pipeline.segmentation_run")
except ImportError:
    # Without torch/cv2 (CI, non-pipeline envs): import against stand-ins for the
    # image helpers that FOV selection never calls, then remove them so they
    # cannot leak into other test modules.
    _stubs = {"mermake_pipeline.helpers.ioMicroS6A": types.ModuleType("ioMicroS6A_stub")}
    _stubs["mermake_pipeline.helpers.ioMicroS6A"].read_im = lambda *a, **k: None
    _stubs["mermake_pipeline.helpers.ioMicroS6A"].full_deconv = lambda *a, **k: None
    if importlib.util.find_spec("cv2") is None:
        _stubs["cv2"] = types.ModuleType("cv2")
    _saved = {name: sys.modules.get(name) for name in _stubs}
    sys.modules.update(_stubs)
    try:
        importlib.import_module("mermake_pipeline.segmentation_run")
        importlib.import_module("mermake_pipeline.segmentation_cli")
    finally:
        for name, module in _saved.items():
            if module is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = module

from mermake_pipeline import segmentation_cli
from mermake_pipeline.segmentation_run import load_segmentation_config, parse_fov_spec, select_fovs

ROUND = "R1_MER_s0__P3_A1__P3_A2__P3_A3"


def make_set(data: Path, iset: int, numbers, without_data=()):
    folder = data / f"{ROUND}_set{iset}"
    folder.mkdir(parents=True, exist_ok=True)
    for number in numbers:
        (folder / f"Conv_zscan{iset}_{number:03d}.xml").write_text("<xml/>")
        if number not in without_data:
            (folder / f"{number:03d}" / "data").mkdir(parents=True)


def write_config(root: Path, run_section: str = "") -> Path:
    path = root / "segmentation.toml"
    path.write_text(f"""
[paths]
data_folder = '{(root / "data").as_posix()}'
segmentation_folder = '{(root / "seg").as_posix()}'
flat_field_file = '{(root / "flat.npz").as_posix()}'
psf_file = '{(root / "psf.pkl").as_posix()}'
[reference]
round = "{ROUND}"
[calibration]
fov = "Conv_zscan1_002"
approval_file = '{(root / "seg" / "approved.json").as_posix()}'
[run]
update_existing_shape = true
{run_section}
""")
    return path


class ParseTests(unittest.TestCase):
    def test_all_ranges_numbers_names_and_lists(self):
        self.assertIsNone(parse_fov_spec("all"))
        self.assertIsNone(parse_fov_spec(" ALL "))
        numbers, names = parse_fov_spec("64:66, 70")
        self.assertEqual(numbers, {64, 65, 66, 70})
        self.assertEqual(names, set())
        numbers, names = parse_fov_spec([64, "Conv_zscan1_070", "80:81"])
        self.assertEqual(numbers, {64, 80, 81})
        self.assertEqual(names, {"Conv_zscan1_070"})
        self.assertEqual(parse_fov_spec("74:74")[0], {74})       # MERMAKE fov_range style
        self.assertEqual(parse_fov_spec(7)[0], {7})

    def test_rejects_malformed_selections(self):
        for bad in ("66:64", "foo", "all,3", "", [], "1:2:3", True):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                parse_fov_spec(bad)


class SelectTests(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.root = Path(self.tmp.name)
        make_set(self.root / "data", 1, [1, 2, 3, 4, 10])
        make_set(self.root / "data", 2, [1, 2, 3])

    def tearDown(self):
        self.tmp.cleanup()

    def config(self, run_section=""):
        return load_segmentation_config(write_config(self.root, run_section))

    def test_old_toml_defaults_to_all_fovs_of_the_calibration_set(self):
        fovs = select_fovs(self.config())
        self.assertEqual(fovs, [f"Conv_zscan1_{n:03d}" for n in (1, 2, 3, 4, 10)])

    def test_toml_isets_and_range(self):
        config = self.config('isets = [1, 2]\nfovs = "2:3"')
        self.assertEqual(select_fovs(config), ["Conv_zscan1_002", "Conv_zscan1_003",
                                               "Conv_zscan2_002", "Conv_zscan2_003"])

    def test_per_set_table(self):
        config = self.config('fovs = { set1 = "10", set2 = "all" }')
        self.assertEqual(select_fovs(config), ["Conv_zscan1_010", "Conv_zscan2_001",
                                               "Conv_zscan2_002", "Conv_zscan2_003"])
        self.assertEqual(select_fovs(config, isets=[2], fovs="1"), ["Conv_zscan2_001"])

    def test_overrides_replace_the_toml_selection(self):
        config = self.config('isets = [1]\nfovs = "1"')
        self.assertEqual(len(select_fovs(config, isets=[1, 2])), 2)
        self.assertEqual(len(select_fovs(config, isets=[1, 2], fovs="all")), 8)
        self.assertEqual(select_fovs(config, fovs=["Conv_zscan1_004"]), ["Conv_zscan1_004"])

    def test_errors_for_missing_fovs_wrong_set_missing_data_and_missing_set(self):
        config = self.config()
        with self.assertRaisesRegex(ValueError, r"not found.*\[5, 6\]"):
            select_fovs(config, fovs="5:6")
        with self.assertRaisesRegex(ValueError, "not in set1"):
            select_fovs(config, fovs=["Conv_zscan2_001"])
        with self.assertRaisesRegex(FileNotFoundError, "set3"):
            select_fovs(config, isets=[3])
        make_set(self.root / "data", 1, [20], without_data=[20])
        with self.assertRaisesRegex(FileNotFoundError, "image data missing"):
            select_fovs(config, fovs="20")

    def test_malformed_toml_selection_fails_at_load(self):
        with self.assertRaises(ValueError):
            self.config('fovs = "40:10"')
        with self.assertRaisesRegex(ValueError, "no entry for set"):
            self.config('isets = [1, 2]\nfovs = { set1 = "all" }')


class CliTests(unittest.TestCase):
    def run_cli(self, *args):
        out = io.StringIO()
        with patch.object(sys, "argv", ["segmentation_cli", *args]), contextlib.redirect_stdout(out):
            code = segmentation_cli.main()
        return code, out.getvalue()

    def test_list_shows_selection_without_calibration_or_gpu(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            make_set(root / "data", 1, [1, 2])
            make_set(root / "data", 2, [7])
            config = write_config(root)
            with patch.object(segmentation_cli, "run_segmentations") as run:
                code, out = self.run_cli(str(config), "segment", "--iset", "1", "2", "--list")
                run.assert_not_called()
            self.assertEqual(code, 0)
            self.assertIn("FOVs selected: 3 (set1: 2, set2: 1)", out)
            self.assertIn("Conv_zscan2_007", out)

    def test_segment_without_fov_runs_the_toml_selection_in_one_batch(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            make_set(root / "data", 1, [1, 2, 3])
            config = write_config(root, 'fovs = "1:2"')
            with patch.object(segmentation_cli, "calibration_is_current", return_value=True), \
                    patch.object(segmentation_cli, "run_segmentations", return_value=[]) as run:
                self.assertEqual(self.run_cli(str(config), "segment")[0], 0)
            self.assertEqual(run.call_args[0][1], ["Conv_zscan1_001", "Conv_zscan1_002"])

    def test_explicit_fov_names_still_work_and_cannot_mix_with_selection(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            make_set(root / "data", 1, [1])
            config = write_config(root)
            with patch.object(segmentation_cli, "calibration_is_current", return_value=True), \
                    patch.object(segmentation_cli, "run_segmentations", return_value=[]) as run:
                self.assertEqual(self.run_cli(str(config), "segment", "--fov", "Conv_zscan1_074")[0], 0)
            self.assertEqual(run.call_args[0][1], ["Conv_zscan1_074"])   # passed through unchanged
            with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
                self.run_cli(str(config), "segment", "--fov", "Conv_zscan1_001", "--iset", "1")

    def test_segment_refuses_without_current_calibration(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            make_set(root / "data", 1, [1])
            with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
                self.run_cli(str(write_config(root)), "segment")


if __name__ == "__main__":
    unittest.main()
