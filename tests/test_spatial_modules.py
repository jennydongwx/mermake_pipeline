from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from dataclasses import replace

import numpy as np
import pandas as pd

from mermake_pipeline.assignment import process_single_fov
from mermake_pipeline.spatial_helpers import fov_name, fov_set_number, orient_fov
from mermake_pipeline.stitching import validate_stitched_archive
from mermake_pipeline.single_cell import PanelConfig, SingleCellConfig, build_single_cell
from mermake_pipeline.segmentation_run import (
    calibration_is_current,
    configuration_fingerprint,
    load_segmentation_config,
    run_segmentations,
    write_approval,
)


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

    def test_segmentation_approval_tracks_parameters_and_force(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            config_file = root / "segmentation.toml"
            approval = root / "approved.json"
            config_file.write_text(
                """
[paths]
data_folder = 'raw'
segmentation_folder = 'segmentation'
flat_field_file = 'flat.npz'
psf_file = 'psf.pkl'
[reference]
round = 'R2_ref'
[calibration]
fov = 'Conv_zscan1_074'
approval_file = 'APPROVAL'
force = false
[cellpose]
diameter = 30
channels = [0, 0]
""".replace("APPROVAL", approval.as_posix()),
                encoding="utf-8",
            )
            config = load_segmentation_config(config_file)
            mask = root / "segmentation.npz"
            np.savez_compressed(mask, segm=np.ones((1, 2, 2)), shape=np.array((1, 2, 2)))
            write_approval(config, mask)
            self.assertTrue(calibration_is_current(config))

            forced = replace(
                config,
                calibration=replace(config.calibration, force=True),
            )
            self.assertFalse(calibration_is_current(forced))
            self.assertTrue(calibration_is_current(forced, respect_force=False))

            original_fingerprint = configuration_fingerprint(config)
            changed = replace(
                config,
                cellpose=replace(config.cellpose, diameter=45),
            )
            self.assertNotEqual(original_fingerprint, configuration_fingerprint(changed))
            self.assertFalse(calibration_is_current(changed))

    def test_segmentation_batch_preserves_order_and_uses_one_call(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            config_file = root / "segmentation.toml"
            config_file.write_text(
                """
[paths]
data_folder = 'raw'
segmentation_folder = 'segmentation'
flat_field_file = 'flat.npz'
psf_file = 'psf.pkl'
[reference]
round = 'R2_ref'
[calibration]
fov = 'Conv_zscan1_074'
approval_file = 'approved.json'
[cellpose]
channels = [0, 0]
""",
                encoding="utf-8",
            )
            config = load_segmentation_config(config_file)
            fovs = ["Conv_zscan1_074", "Conv_zscan1_075"]
            expected = [root / "074.npz", root / "075.npz"]
            with patch(
                "mermake_pipeline.segmentation_run.segment_fovs",
                return_value=[str(path) for path in expected],
            ) as batch:
                outputs = run_segmentations(config, fovs)
            self.assertEqual(outputs, expected)
            self.assertEqual(batch.call_args.args[0], fovs)
            self.assertFalse(batch.call_args.kwargs["redo"])

    def test_stitched_archive_validation(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "imfsegm.npz"
            files = ["a.npz", "b.npz"]
            np.savez_compressed(
                path,
                coordsf=np.array([[0, 4, 0, 4], [3, 7, 0, 4]]),
                resc=np.array([1.0, 3.0, 3.0]),
                pix_size=0.325,
                segm_fls=np.array(files),
                imfsegm=np.zeros((2, 7, 4), dtype=np.int32),
            )
            metrics = validate_stitched_archive(path, expected_files=files)
            self.assertEqual(metrics["shape"], (2, 7, 4))
            self.assertEqual(metrics["fovs"], 2)

    def test_single_cell_merges_fovs_and_qualifies_shared_genes(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            stitched = root / "imfsegm.npz"
            mosaic = np.zeros((1, 2, 3), dtype=np.int32)
            mosaic[0, 0, :] = 7_000_001
            mosaic[0, 1, :] = 7_000_002
            np.savez_compressed(stitched, imfsegm=mosaic, resc=np.ones(3))
            panel0 = root / "panel0"
            panel1 = root / "panel1"
            panel0.mkdir()
            panel1.mkdir()
            for fov, cell_id in (("fov_a", 7_000_001), ("fov_b", 7_000_002)):
                pd.DataFrame(
                    {"Shared": [1], "Only0": [2]},
                    index=pd.Index([cell_id], name="Cell ID"),
                ).to_csv(panel0 / f"{fov}_RNAs0.csv")
                pd.DataFrame(
                    {"Shared": [3], "Only1": [4]},
                    index=pd.Index([cell_id], name="Cell ID"),
                ).to_csv(panel1 / f"{fov}_RNAs1.csv")
            output = root / "sample.h5ad"
            config = SingleCellConfig(
                source=root / "config.toml",
                stitched_file=stitched,
                output_file=output,
                sample="sample",
                tissue_iset=1,
                fovs=("fov_a", "fov_b"),
                panels=(
                    PanelConfig("RNAs0", panel0, "_RNAs0"),
                    PanelConfig("RNAs1", panel1, "_RNAs1"),
                ),
                raw_pixel_size_zxy=(1.0, 1.0, 1.0),
                n_jobs=1,
                backend="threading",
                verbose=0,
                redo=False,
            )
            build_single_cell(config)
            import anndata as ad

            adata = ad.read_h5ad(output)
            self.assertEqual(adata.shape, (2, 4))
            self.assertEqual(
                adata.var_names.tolist(),
                ["RNAs0__Shared", "Only0", "RNAs1__Shared", "Only1"],
            )
            self.assertEqual(int(adata.X.sum()), 20)
            self.assertEqual(adata.obsm["X_spatial"].shape, (2, 2))


if __name__ == "__main__":
    unittest.main()

