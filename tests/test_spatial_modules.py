from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from mermake_pipeline.assignment import process_single_fov
from mermake_pipeline.spatial_helpers import fov_name, fov_set_number, orient_fov


class SpatialHelperTests(unittest.TestCase):
    def test_fov_parsing_and_orientation(self):
        self.assertEqual(fov_name("C:/x/Conv_zscan3_012--round--dapi_segm.npz"), "Conv_zscan3_012")
        self.assertEqual(fov_set_number("Conv_zscan3_012"), 3)
        source = np.arange(2 * 3 * 4).reshape(2, 3, 4)
        expected = source.transpose(0, 2, 1)[:, ::-1, :]
        np.testing.assert_array_equal(orient_fov(source), expected)

    def test_assignment_writes_expected_feature_payload(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            fov = "Conv_zscan2_007"
            segmentation = root / f"{fov}--ref_set2--dapi_segm.npz"
            np.savez_compressed(
                segmentation,
                segm=np.ones((2, 4, 4), dtype=np.int32),
                shape=np.array((2, 4, 4)),
            )
            decoded = root / "decoded"
            decoded.mkdir()
            np.savez_compressed(
                decoded / f"decodedNew_{fov}.npz",
                X3d=np.array([[0, 1, 1], [0, 1, 1], [1, 2, 2]], dtype=float),
                icodesN=np.array([0, 0, 1]),
                gns_names=np.array(["GeneA", "GeneB"]),
                scoreA=np.array([0.0, 0.0, 0.0]),
            )
            mosaic = np.ones((2, 4, 4), dtype=np.int32)
            with patch("mermake_pipeline.assignment.expand_segmentation", side_effect=lambda image, _: image), patch(
                "pandas.DataFrame.to_parquet"
            ):
                result = process_single_fov(
                    fov,
                    segm_fls=np.array([str(segmentation)]),
                    coordsf=np.array([[0, 4, 0, 4]]),
                    imfsegm=mosaic,
                    set_name="_set2",
                    decoded_folder=decoded,
                    save_folder=root / "assigned",
                    score_th=-1.5,
                    th_volume=0,
                    expansion=1,
                )
            import pandas as pd

            counts = pd.read_csv(result["csv"], index_col="Cell ID")
            self.assertEqual(counts.index.tolist(), [1])
            self.assertEqual(counts.columns.tolist(), ["GeneA", "GeneB"])
            self.assertEqual(counts.loc[1].tolist(), [1, 1])
            self.assertTrue(result["parquet"].endswith(f"{fov}_RNAs0.parquet"))


if __name__ == "__main__":
    unittest.main()

