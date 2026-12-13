"""Synthetic regression tests for the public adapter and regional measurements."""
import csv
import json
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

import nibabel as nib
import numpy as np

from demo import phantom
from external import check_readout, reconstruct, separate
from regional import extract


class Workflow(unittest.TestCase):
    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory()
        self.addCleanup(self.scratch.cleanup)
        self.root = Path(self.scratch.name)
        self.data = self.root / "demo"
        phantom(self.data)

    def test_regional_features(self):
        with (self.data/"features/regional.csv").open() as fp:
            rows = {(r["region"], r["map"]): r for r in csv.DictReader(fp)}
        a = rows[("A", "net")]
        self.assertEqual((int(a["atlas_voxels"]), int(a["matched_voxels"])), (800, 700))
        self.assertEqual(float(a["coverage"]), 0.875)
        self.assertAlmostEqual(float(a["mean_ppm"]), .06, places=6)
        self.assertAlmostEqual(float(rows[("B", "net")]["mean_ppm"]), -.025, places=6)
        self.assertAlmostEqual(float(rows[("B", "dia_signed")]["mean_ppm"]), -.05, places=6)
        self.assertEqual(rows[("Absent example", "para")]["mean_ppm"], "")

    def test_wrong_signed_input_and_overwrite(self):
        bundle = self.data/"bundle.json"
        with self.assertRaises(FileExistsError):
            extract(bundle, self.data/"features")
        path = self.data/"dia_magnitude.nii.gz"
        v = nib.load(path)
        nib.save(nib.Nifti1Image(-v.get_fdata(), v.affine, v.header), path)
        with self.assertRaisesRegex(ValueError, "negative values"):
            extract(bundle, self.root/"bad")
        self.assertFalse((self.root/"bad").exists())

    def test_grid_mismatch(self):
        path = self.data/"para.nii.gz"
        v = nib.load(path)
        a = v.affine.copy()
        a[1, 3] += 1
        nib.save(nib.Nifti1Image(v.get_fdata(), a, v.header), path)
        with self.assertRaisesRegex(ValueError, "grid mismatch"):
            extract(self.data/"bundle.json", self.root/"bad")

    def test_qsmbox_input_interface(self):
        v = nib.load(self.data/"para.nii.gz")
        x = np.stack([v.get_fdata() * k for k in [1, 2, 3]], axis=-1)
        nib.save(nib.Nifti1Image(x, v.affine, v.header), self.root/"mag.nii.gz")
        nib.save(nib.Nifti1Image(x*20000-1000, v.affine, v.header), self.root/"phase.nii.gz")
        src = self.root/"acquisition.json"
        src.write_text(json.dumps(dict(magnitude="mag.nii.gz", phase="phase.nii.gz",
                              echo_times_s=[.005, .010, .015], readout="monopolar", b0_dir_voxel=[0,0,1],
                              field_strength_T=3, phase_encoding="Siemens signed 4096")))
        preset = self.root/"ptbs_cme_002_def_msdi2.m"
        preset.write_text("ptb.readout = 'monopolar';\n")
        out = self.root/"prepared"
        reconstruct(SimpleNamespace(manifest=src, preset=preset, output=out, prepare_only=True))
        self.assertEqual(nib.load(out/"magn_orig.nii").shape, x.shape)
        np.testing.assert_allclose(np.loadtxt(out/"ptb_TE.txt"), [.005, .010, .015])
        with self.assertRaisesRegex(ValueError, "alternating"):
            check_readout(dict(readout="bipolar", echo_polarity=[1,1,-1,-1]), 4)

    def test_solver_interface_and_orientation(self):
        # This double checks only the third-party call contract. It does not simulate network inference.
        v = nib.load(self.data/"para.nii.gz")
        a = v.affine.copy()
        a[0,0] *= -1
        data = v.get_fdata()
        for name, x in {"field":data, "r2":data*200., "mask":data>0}.items():
            nib.save(nib.Nifti1Image(x.astype(np.float32), a, v.header), self.root/(name+".nii.gz"))
        module = self.root/"route.py"
        module.write_text("")
        (self.root/"norm.mat").write_bytes(b"test-only")
        def check_route(field, rates, mask, dr, b0, cf, spacing, measured, nets, norm):
            np.testing.assert_allclose(field, data[::-1]*127., rtol=2e-6)
            np.testing.assert_allclose(rates, data[::-1]*200., rtol=2e-6)
            np.testing.assert_allclose(b0, [0,0,1])
            np.testing.assert_allclose(spacing, [1.,1.2,1.5])
            self.assertEqual((dr, cf, measured), (114., 127e6, False))
            p, d = field/127., field/254.
            return p, d, p-d, field, None
        stub = SimpleNamespace(FILES={}, NORM_FILE="norm.mat", toolbox_nets=lambda **kw: None,
                               load_norm=lambda _: {}, route=check_route)
        opts = SimpleNamespace(localfield=self.root/"field.nii.gz", r2star=self.root/"r2.nii.gz",
                               mask=self.root/"mask.nii.gz", center_hz=127e6, b0_dir_voxel=[0,0,1],
                               route=module, models=self.root, threads=1, output=self.root/"separated")
        fake_spec = SimpleNamespace(loader=SimpleNamespace(exec_module=lambda _: None))
        with patch("external.importlib.util.module_from_spec", return_value=stub):
            with patch("external.importlib.util.spec_from_file_location", return_value=fake_spec):
                separate(opts)
        result = nib.load(opts.output/"para.nii.gz")
        np.testing.assert_allclose(result.get_fdata(), data, atol=1e-6)
        np.testing.assert_allclose(result.affine, a)


if __name__ == "__main__":
    unittest.main()
