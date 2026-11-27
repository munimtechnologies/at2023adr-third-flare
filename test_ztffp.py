# SPDX-License-Identifier: Apache-2.0
"""Standard-library tests of the frozen grading rules (synthetic data only)."""
import math
import random
import unittest

import ztffp as Z


def synth(third_amp=0.0, third_t0=60795.0, noise=3.0, offsets=(40.0, -25.0), controls=True, seed=1):
    rng = random.Random(seed)
    eps = []
    keys = ["676_7_4_zg", "1674_16_3_zg"]
    spans = [(58900, 59880), (59900, 60200), (60300, 60560), (60560, 60950)]
    for ki, key in enumerate(keys):
        for lo, hi in spans:
            t = lo + ki
            while t < hi:
                f = offsets[ki]
                if controls:
                    f += 200.0 * Z.template(t, Z.PEAK1)
                    f += 100.0 * Z.template(t, Z.PEAK2)
                f += third_amp * Z.template(t, third_t0)
                eps.append({"mjd": float(t), "filter": "zg", "key": key,
                            "flux": f + rng.gauss(0.0, noise), "err": noise})
                t += 3
    return eps


class TestBasics(unittest.TestCase):
    def test_template(self):
        self.assertAlmostEqual(Z.template(100.0, 100.0), 1.0)
        self.assertAlmostEqual(Z.template(100.0 + Z.TAU_DECAY, 100.0), math.exp(-1.0))
        self.assertAlmostEqual(Z.template(100.0 - Z.TAU_RISE, 100.0), math.exp(-0.5))

    def test_wmean(self):
        m, e, chi2, n = Z.wmean([1.0, 3.0], [1.0, 1.0])
        self.assertAlmostEqual(m, 2.0)
        self.assertAlmostEqual(e, 1.0 / math.sqrt(2.0))
        self.assertAlmostEqual(chi2, 2.0)
        self.assertEqual(n, 2)

    def test_predicted_fluxes(self):
        self.assertAlmostEqual(Z.F_NOMINAL, 6.07, delta=0.02)
        self.assertAlmostEqual(Z.F_FAINT, 4.61, delta=0.02)
        self.assertAlmostEqual(Z.F_BRIGHT, 8.00, delta=0.02)
        self.assertAlmostEqual(Z.PERIODIC_T3, 60802.0)

    def test_template_fit_recovers_amplitude(self):
        pts = [{"mjd": float(t), "flux": 10.0 * Z.template(t, 60800.0), "err": 1.0,
                "key": "k", "berr": 0.0} for t in range(60740, 60950, 2)]
        A, sA, n = Z.template_fit(pts, 60800.0)
        self.assertAlmostEqual(A, 10.0, places=6)
        self.assertGreater(n, 50)


class TestGrading(unittest.TestCase):
    def test_seen(self):
        r = Z.grade(synth(third_amp=20.0))
        self.assertTrue(r["controls_ok"])
        self.assertEqual(r["outcome"], "F3_SEEN")
        self.assertLess(abs(r["best"]["t0"] - 60795.0), 6.0)
        self.assertAlmostEqual(r["best"]["A"], 20.0, delta=4.0)

    def test_absent(self):
        r = Z.grade(synth(third_amp=0.0, noise=2.0))
        self.assertEqual(r["outcome"], "F3_ABSENT_FAINT_END")

    def test_offsets_removed(self):
        r1 = Z.grade(synth(third_amp=20.0, offsets=(0.0, 0.0)))
        r2 = Z.grade(synth(third_amp=20.0, offsets=(300.0, -200.0)))
        self.assertAlmostEqual(r1["best"]["A"], r2["best"]["A"], places=6)

    def test_ungradable_without_controls(self):
        r = Z.grade(synth(controls=False))
        self.assertEqual(r["outcome"], "UNGRADABLE")

    def test_brightness_subclass(self):
        r = Z.grade(synth(third_amp=60.0))
        self.assertEqual(r["outcome"], "F3_SEEN")
        self.assertEqual(r["sub"], "BRIGHTER_THAN_PREDICTED")


if __name__ == "__main__":
    unittest.main()
