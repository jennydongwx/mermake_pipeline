from pathlib import Path
from tempfile import TemporaryDirectory
import threading
import unittest
from unittest.mock import patch

from mermake_pipeline.decoding_run import (
    DecodeParameters,
    DecodeRunConfig,
    ExecutionParameters,
    GeneSetConfig,
    run_decoding,
)


class DecodingRunTests(unittest.TestCase):
    def make_config(self, root: Path, recompute: bool) -> DecodeRunConfig:
        gene_set = GeneSetConfig(
            name="RNA_s2",
            hybe_rounds=("R31_x", "R32_x"),
            codebook=root / "code.csv",
            fitting_folder=root / "fits",
            output_folder=root / "decoded",
            helper_folder=root / "helpers",
            medh_file=root / "helpers" / "medH_RNAs2.npz",
            reference_round="R2_ref",
            reference_folder=root / "reference",
        )
        return DecodeRunConfig(
            gene_sets=(gene_set,),
            isets=(1,),
            fovs_by_iset={1: ("Conv_zscan1_001", "Conv_zscan1_002")},
            fov_source_template=None,
            decode=DecodeParameters(),
            execution=ExecutionParameters(
                n_jobs=2,
                backend="threading",
                joblib_verbose=0,
                recompute_medh=recompute,
                recompute_drift=True,
                calibration_iset=1,
                calibration_fov="Conv_zscan1_001",
            ),
        )

    def test_calibration_finishes_before_parallel_decode(self):
        with TemporaryDirectory() as folder:
            config = self.make_config(Path(folder), recompute=True)
            calls = []
            lock = threading.Lock()

            def fake_main(**kwargs):
                medh = Path(kwargs["medH_fl"])
                if kwargs["recompute_medh"]:
                    medh.parent.mkdir(parents=True, exist_ok=True)
                    medh.write_bytes(b"calibrated")
                else:
                    self.assertTrue(medh.exists())
                with lock:
                    calls.append((kwargs["fov"], kwargs["recompute_medh"],
                                  kwargs["recompute_drift"], kwargs["save"]))
                return object()

            with patch("mermake_pipeline.decoding.main", side_effect=fake_main):
                results = run_decoding(config)

            self.assertEqual(calls[0], ("Conv_zscan1_001", True, True, True))
            self.assertCountEqual([item[0] for item in calls[1:]],
                                  ["Conv_zscan1_001", "Conv_zscan1_002"])
            self.assertTrue(all(not item[1] and item[2] and item[3] for item in calls[1:]))
            self.assertEqual(len(results), 2)

    def test_missing_reused_medh_fails_before_parallel_work(self):
        with TemporaryDirectory() as folder:
            config = self.make_config(Path(folder), recompute=False)
            with patch("mermake_pipeline.decoding.main") as mocked:
                with self.assertRaisesRegex(FileNotFoundError, "recompute_medh=true"):
                    run_decoding(config)
                mocked.assert_not_called()

    def test_parallel_reuse_requires_score_reference(self):
        with TemporaryDirectory() as folder:
            config = self.make_config(Path(folder), recompute=False)
            config.gene_sets[0].medh_file.parent.mkdir(parents=True)
            config.gene_sets[0].medh_file.write_bytes(b"existing")
            with patch("mermake_pipeline.decoding.main") as mocked:
                with self.assertRaisesRegex(FileNotFoundError, "score reference"):
                    run_decoding(config)
                mocked.assert_not_called()


if __name__ == "__main__":
    unittest.main()
