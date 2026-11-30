"""Tests for Module 2 smFISH mode (synthetic fits; no images, GPU, or torch needed)."""
import importlib
import pickle
import sys
import types
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from mermake_pipeline import smfish
from mermake_pipeline.smfish_run import load_smfish_config, run_smfish

FOV = "Conv_zscan1_064"
HTAGS = ("H1_x_set1", "H2_x_set1")
REF = "R1_ref_set1"
NCOLS = 2
# bit = round * NCOLS + color: GeneA -> bit 0 (H1 col0), GeneB -> bit 3 (H2 col1); bits 1, 2 unused
GENES = [["GeneA", None], [None, "GeneB"]]
DRIFTS = [np.array([0.0, 1.0, 2.0]), np.array([0.0, -5.0, 10.0])]


def xh(points, heights, cor=0.5):
    """Synthetic 8-column MERMAKE fits: z, x, y, bk, cor, ..., h."""
    out = np.zeros((len(points), 8), dtype=np.float32)
    out[:, :3] = points
    out[:, 4] = cor
    out[:, -1] = heights
    return out


def write_fits(folder: Path, fov: str = FOV, scale: float = 1.0):
    """GeneA: brightness 100..1000 (median 550); GeneB: 1000..10000 (median 5500)."""
    folder.mkdir(parents=True, exist_ok=True)
    h_a = np.linspace(100, 1000, 10) * scale
    h_b = np.linspace(1000, 10000, 10) * scale
    pts = np.column_stack([np.arange(10), np.full(10, 50.0), np.full(10, 60.0)])
    fits = {(0, 0): xh(pts, h_a), (0, 1): xh(pts, h_a * 0 + 1),
            (1, 0): xh(pts, h_a * 0 + 1), (1, 1): xh(pts, h_b)}
    for (round_index, color), array in fits.items():
        np.savez(smfish.fit_file(folder, fov, HTAGS[round_index], color), Xh=array)
    for htag in HTAGS:
        np.savez(folder / f"{fov}--{htag}--dapiFeatures.npz", Xh_plus=np.zeros((0, 4)), Xh_minus=np.zeros((0, 4)))


def fake_drifts(fov, htags, htagref, *args, **kwargs):
    return [[d, d, d, 1, 1] for d in DRIFTS[: len(htags)]]


class CodebookTests(unittest.TestCase):
    def test_writer_round_trip_and_bit_numbering(self):
        with TemporaryDirectory() as folder:
            cb = smfish.write_single_bit_codebook(Path(folder) / "cb.csv", GENES)
            self.assertEqual(cb.genes, ("GeneA", "GeneB"))
            self.assertEqual(cb.gene_bits, (0, 3))
            self.assertEqual(cb.nbits, 4)
            self.assertEqual(smfish.load_single_bit_codebook(Path(folder) / "cb.csv", nbits=4), cb)

    def test_rejects_merfish_rows_shared_bits_and_wrong_width(self):
        cases = {
            "name,id,b0,b1,b2\nA,x,1,1,0\n": "exactly one 1",
            "name,id,b0,b1,b2\nA,x,1,0,0\nB,y,1,0,0\n": "more than one gene",
            "name,id,b0,b1,b2\nA,x,0,0,0\n": "exactly one 1",
        }
        with TemporaryDirectory() as folder:
            for text, message in cases.items():
                path = Path(folder) / "cb.csv"
                path.write_text(text)
                with self.assertRaisesRegex(ValueError, message):
                    smfish.load_single_bit_codebook(path)
            path.write_text("name,id,b0,b1,b2\nA,x,1,0,0\n")
            with self.assertRaisesRegex(ValueError, "rounds x colors"):
                smfish.load_single_bit_codebook(path, nbits=4)


class CallingTests(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.codebook = smfish.write_single_bit_codebook(self.root / "cb.csv", GENES)
        write_fits(self.root / "fits")

    def tearDown(self):
        self.tmp.cleanup()

    def fits(self):
        return smfish.load_bit_fits(self.root / "fits", FOV, HTAGS, NCOLS, self.codebook.gene_bits)

    def test_medh_is_per_bit_median_and_respects_filters(self):
        medh = smfish.calibrate_medh([self.fits()], self.codebook)
        self.assertAlmostEqual(medh[0], 550.0)
        self.assertAlmostEqual(medh[3], 5500.0)
        self.assertTrue(np.isnan(medh[1]) and np.isnan(medh[2]))   # unused bits
        filtered = smfish.calibrate_medh([self.fits()], self.codebook, intensity_threshold=500)
        self.assertAlmostEqual(filtered[0], 800.0)                  # median of 600..1000

    def test_scores_are_log2_relative_to_medh_and_drift_is_per_round(self):
        medh = smfish.calibrate_medh([self.fits()], self.codebook)
        out = smfish.call_spots(self.fits(), DRIFTS, self.codebook, medh, ncols=NCOLS, min_score=-10)
        self.assertEqual(out["X3d"].shape, (20, 3))
        a, b = out["icodesN"] == 0, out["icodesN"] == 1
        np.testing.assert_allclose(out["scoreA"][a], np.log2(np.linspace(100, 1000, 10) / 550), rtol=1e-6)
        np.testing.assert_allclose(out["scoreA"][b], np.log2(np.linspace(1000, 10000, 10) / 5500), rtol=1e-6)
        np.testing.assert_allclose(out["X3d"][a][0], [0, 51, 62])    # H1 drift
        np.testing.assert_allclose(out["X3d"][b][0], [0, 45, 70])    # H2 drift
        self.assertEqual(list(out["gns_names"]), ["GeneA", "GeneB"])
        # The same relative brightness gives the same score in a dim and a bright bit.
        self.assertTrue(np.allclose(np.sort(out["scoreA"][a]), np.sort(out["scoreA"][b])))

    def test_min_score_is_a_floor_in_medh_units(self):
        medh = smfish.calibrate_medh([self.fits()], self.codebook)
        out = smfish.call_spots(self.fits(), DRIFTS, self.codebook, medh, ncols=NCOLS, min_score=0)
        h_kept = out["H"][out["icodesN"] == 0]
        self.assertTrue(np.all(h_kept >= 550))

    def test_call_fov_writes_decoder_compatible_outputs_and_checks_drift_cache(self):
        medh = smfish.calibrate_medh([self.fits()], self.codebook)
        kwargs = dict(htags=HTAGS, reference_round=REF, fitting_folder=self.root / "fits",
                      reference_folder=self.root / "fits", output_folder=self.root / "out",
                      codebook=self.codebook, medh=medh, ncols=NCOLS)
        np.savez(self.root / "fits" / f"{FOV}--{REF}--dapiFeatures.npz", Xh_plus=np.zeros((0, 4)))
        with patch("mermake_pipeline.smfish.compute_drifts", side_effect=fake_drifts) as drift:
            output = smfish.call_fov(FOV, **kwargs)
            smfish.call_fov(FOV, force=True, **kwargs)      # reuses the cached drift
            self.assertEqual(drift.call_count, 1)
        with np.load(output) as data:
            for key in ("X3d", "icodesN", "gns_names", "scoreA"):
                self.assertIn(key, data.files)
            self.assertEqual(len(data["X3d"]), len(data["scoreA"]))
        drifts, htags, fov, ref = pickle.load((self.root / "out" / f"driftNew_{FOV}--.pkl").open("rb"))
        self.assertEqual((list(htags), fov, ref), (list(HTAGS), FOV, REF))
        with self.assertRaisesRegex(ValueError, "different rounds/reference"):
            smfish.call_fov(FOV, force=True, **{**kwargs, "reference_round": "R9_other_set1"})

    def test_medh_file_round_trip_and_codebook_guard(self):
        medh = smfish.calibrate_medh([self.fits()], self.codebook)
        path = smfish.save_medh(self.root / "medH.npz", medh, self.codebook)
        np.testing.assert_array_equal(smfish.load_medh(path, self.codebook), medh)
        other = smfish.write_single_bit_codebook(self.root / "cb2.csv", [["GeneA", "GeneB"], [None, None]])
        with self.assertRaisesRegex(ValueError, "different codebook"):
            smfish.load_medh(path, other)


class RunAndAssignmentTests(unittest.TestCase):
    def write_toml(self, root: Path, recompute: bool) -> Path:
        smfish.write_single_bit_codebook(root / "cb.csv", GENES)
        path = root / "smfish.toml"
        path.write_text(f"""
[run]
isets = [1]
[tissues]
set1 = ["{FOV}", "Conv_zscan1_065"]
[smfish]
ncols = {NCOLS}
min_score = -10
[execution]
n_jobs = 2
joblib_verbose = 0
recompute_medh = {str(recompute).lower()}
calibration_fovs = ["{FOV}"]
[[gene_sets]]
name = "smFISH"
hybe_rounds = ["H1_x", "H2_x"]
codebook = '{(root / "cb.csv").as_posix()}'
fitting_folder = '{(root / "fits").as_posix()}'
output_folder = '{(root / "out").as_posix()}'
medh_file = '{(root / "out" / "medH.npz").as_posix()}'
reference_round = "R1_ref"
reference_folder = '{(root / "fits").as_posix()}'
""")
        return path

    def test_run_calibrates_once_then_calls_every_fov(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            write_fits(root / "fits", FOV)
            write_fits(root / "fits", "Conv_zscan1_065", scale=2.0)
            for fov in (FOV, "Conv_zscan1_065"):
                np.savez(root / "fits" / f"{fov}--R1_ref_set1--dapiFeatures.npz", Xh_plus=np.zeros((0, 4)))
            config = load_smfish_config(self.write_toml(root, recompute=True))
            with patch("mermake_pipeline.smfish.compute_drifts", side_effect=fake_drifts):
                results = run_smfish(config)
            self.assertEqual(len(results), 2)
            medh = np.load(root / "out" / "medH.npz")["medH_abs"]
            self.assertAlmostEqual(medh[0], 550.0)            # calibrated on FOV 064 only
            with np.load(root / "out" / f"decodedNew_{FOV}.npz") as a, \
                    np.load(root / "out" / "decodedNew_Conv_zscan1_065.npz") as b:
                # FOV 065 is twice as bright and shares FOV 064's medH: every score shifts by log2(2) = 1
                np.testing.assert_array_equal(a["icodesN"], b["icodesN"])
                np.testing.assert_allclose(b["scoreA"] - a["scoreA"], 1.0, atol=1e-5)

    def test_reuse_requires_existing_medh(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            config = load_smfish_config(self.write_toml(root, recompute=False))
            with self.assertRaisesRegex(FileNotFoundError, "recompute_medh = true"):
                run_smfish(config)

    def test_step5_assignment_reads_smfish_output_and_score_cutoff_is_in_medh_units(self):
        try:
            assignment = importlib.import_module("mermake_pipeline.assignment")
        except ModuleNotFoundError:   # heavy helper deps (torch, dask, cv2) absent: stub the one function used
            stub = types.ModuleType("mermake_pipeline.helpers.ioMicroS6A")
            stub.expand_segmentation = lambda image, _: image
            sys.modules["mermake_pipeline.helpers.ioMicroS6A"] = stub
            sys.modules.pop("mermake_pipeline.assignment", None)
            assignment = importlib.import_module("mermake_pipeline.assignment")
        with TemporaryDirectory() as folder:
            root = Path(folder)
            codebook = smfish.write_single_bit_codebook(root / "cb.csv", GENES)
            fits = {0: xh(np.array([[0, 1, 1], [0, 2, 2]]), [1000, 250]),
                    3: xh(np.array([[1, 1, 2]]), [100])}
            medh = np.array([500.0, np.nan, np.nan, 100.0])
            result = smfish.call_spots(fits, [np.zeros(3), np.zeros(3)], codebook, medh, ncols=NCOLS, min_score=-10)
            (root / "dec").mkdir()
            np.savez_compressed(root / "dec" / f"decodedNew_{FOV}.npz", **result)
            seg = root / f"{FOV}--{REF}--dapi_segm.npz"
            np.savez_compressed(seg, segm=np.ones((2, 4, 4), np.int32), shape=np.array((2, 4, 4)))
            with patch.object(assignment, "expand_segmentation", side_effect=lambda image, _: image), \
                    patch("pandas.DataFrame.to_parquet"):
                out = assignment.process_single_fov(
                    FOV, segm_fls=np.array([str(seg)]), coordsf=np.array([[0, 4, 0, 4]]),
                    imfsegm=np.ones((2, 4, 4), np.int32), set_name="_set1",
                    decoded_folder=root / "dec", save_folder=root / "assigned",
                    library_suffix="_smFISH", score_th=-1, th_volume=0, expansion=0)
            import pandas as pd
            counts = pd.read_csv(out["csv"], index_col="Cell ID")
            # GeneA: 1000/500 -> +1 kept, 250/500 -> -1 dropped (strict >); GeneB: 100/100 -> 0 kept
            self.assertEqual(counts.loc[1].to_dict(), {"GeneA": 1, "GeneB": 1})


if __name__ == "__main__":
    unittest.main()
