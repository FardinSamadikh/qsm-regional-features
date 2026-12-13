"""Independent checks for the teaching equations and phantom ROI mask."""
import unittest
import numpy as np
from phantom import CENTER_HZ, ECHO_S, dipole_kernel, fit_echoes, simulate_and_fit


class PhantomTests(unittest.TestCase):
    def test_dipole_orientation_and_null_cone(self):
        d = dipole_kernel((18, 18, 18))
        self.assertEqual(d[0,0,0], 0)
        self.assertAlmostEqual(d[2,0,0], 1/3)
        self.assertAlmostEqual(d[0,0,2], -2/3)
        self.assertAlmostEqual(d[2,2,2], 0)

    def test_wrapped_echoes_with_free_intercept(self):
        te = ECHO_S[None, :]
        f = np.array([-46, 0, 51])[:, None]
        rate = np.array([9, 20, 33])[:, None]
        signal = 0.81 * np.exp(-rate*te + 1j*(0.47 + 2*np.pi*f*te))
        self.assertTrue((np.abs(np.diff(np.angle(signal),axis=-1)) > np.pi).any())
        measured_f, measured_rate = fit_echoes(signal)
        np.testing.assert_allclose(measured_f, f[:,0], atol=1e-11)
        np.testing.assert_allclose(measured_rate, rate[:,0], atol=1e-11)

    def test_reconstruction_and_selective_coverage(self):
        maps = simulate_and_fit()
        tissue = maps["tissue"]
        def err(a, b):
            return np.sqrt(np.mean((maps[a][tissue]-maps[b][tissue])**2))
        self.assertLess(err("local_fit","localfield")*CENTER_HZ*1e-6, 0.06)
        self.assertLess(err("rate_fit","r2star"), 0.25)
        self.assertLess(err("qsm","net")*1000, 6.0)
        self.assertAlmostEqual(maps["qsm"][maps["bath"]].mean(), 0, places=10)
        for region, expected in [(1,(3743,3743)),(2,(2754,4129)),(3,(4487,4487))]:
            roi = maps["atlas"] == region
            self.assertEqual(((roi & maps["common"]).sum(), roi.sum()), expected)
        b = maps["atlas"] == 2
        np.testing.assert_allclose(maps["net"][b], 0.002, atol=1e-9)
        self.assertGreater(maps["para_fit"][b].mean()-maps["para_fit"][b & maps["common"]].mean(), .007)


if __name__ == "__main__":
    unittest.main()
