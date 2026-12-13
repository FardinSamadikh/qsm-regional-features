"""Offline interface check using invented magnitude and ppm echo series."""
import json
import tempfile
import unittest
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy.io import loadmat

from decompose_inputs import prepare


class DecomposeInputs(unittest.TestCase):
    def test_native_mat_and_repeated_echo_rejection(self):
        with tempfile.TemporaryDirectory() as directory:
            d = Path(directory)
            te = np.array([0.005, 0.010, 0.015, 0.020, 0.025])
            ix = np.indices((4, 3, 5))[0]
            mag = (80. + ix[..., None]) * np.exp(-20 * te)
            qsm = 0.005 * ix[..., None] + 0.3 * te
            def put(name, data):
                im = nib.Nifti1Image(np.array(data, dtype=np.float32), np.eye(4))
                im.header.set_xyzt_units("mm")
                nib.save(im, d/name)
            put("m.nii.gz", mag)
            put("q.nii.gz", qsm)
            put("mask.nii.gz", np.ones(ix.shape))
            (d/"acq.json").write_text(json.dumps(dict(echo_times_s=te.tolist(), field_strength_T=3,
                qsm_unit="ppm", qsm_reference="Synthetic susceptibility relative to a fixed zero")))
            inputs = (d/"m.nii.gz", d/"q.nii.gz", d/"mask.nii.gz", d/"acq.json")
            prepare(*inputs, d/"prepared")
            saved = loadmat(d/"prepared/inputs.mat")
            np.testing.assert_allclose(saved["TE_seconds"], te.reshape(1, -1))
            np.testing.assert_allclose(saved["magnitude"], mag)
            np.testing.assert_allclose(saved["qsm_ppm"], qsm)
            np.testing.assert_allclose(saved["affine"], np.eye(4))
            self.assertEqual(float(saved["B0_T"].item()), 3.0)
            put("q.nii.gz", np.repeat(qsm[..., :1], len(te), axis=-1))
            with self.assertRaisesRegex(ValueError, "Repeated echo"):
                prepare(*inputs, d/"invalid")
            self.assertFalse((d/"invalid").exists())
