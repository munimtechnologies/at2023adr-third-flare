# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Unit tests for trend.py (post-hoc baseline sensitivity). Standard library only."""
import math
import os
import random
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import trend as T  # noqa: E402


def synth(slope_per_day=0.0, level=5.0, amp=0.0, t0=60788.0, err=1.0, seed=1, key="k"):
    rnd = random.Random(seed)
    eps = []
    ts = [60600 + 3 * i for i in range(47)]          # B1: 60600-60738
    ts += [60742 + 2 * i for i in range(100)]        # FIT: 60742-60940
    ts += [60960 + 3 * i for i in range(50)]         # AFTER: 60960-61107
    for t in ts:
        f = level + slope_per_day * (t - 60700.0) + amp * T.template(t, t0) + rnd.gauss(0, err)
        eps.append({"mjd": float(t), "filter": "zg", "key": key, "flux": f, "err": err})
    return eps


class TestPieces(unittest.TestCase):
    def test_template_peak_and_shape(self):
        self.assertAlmostEqual(T.template(100.0, 100.0), 1.0)
        self.assertAlmostEqual(T.template(100.0 + 40.5, 100.0), math.exp(-1.0))
        self.assertAlmostEqual(T.template(100.0 - 16.6, 100.0), math.exp(-0.5))

    def test_solve_and_inverse(self):
        M = [[4.0, 1.0, 0.0], [1.0, 3.0, 1.0], [0.0, 1.0, 2.0]]
        x = T.solve(M, [1.0, 2.0, 3.0])
        for i in range(3):
            self.assertAlmostEqual(sum(M[i][j] * x[j] for j in range(3)), [1.0, 2.0, 3.0][i])
        inv = T.inverse(M)
        for i in range(3):
            for j in range(3):
                v = sum(M[i][k] * inv[k][j] for k in range(3))
                self.assertAlmostEqual(v, 1.0 if i == j else 0.0)

    def test_predicted_fluxes(self):
        self.assertAlmostEqual(T.F_NOMINAL, 6.07, places=2)
        self.assertAlmostEqual(T.F_FAINT, 4.60, places=2)


class TestModels(unittest.TestCase):
    def _summary(self, eps):
        info, rows = T.analyse_key(eps, "k")
        self.assertTrue(info["usable"])
        return info, T.summarise(rows)

    def test_flat_no_flare_all_models_near_zero(self):
        _, s = self._summary(synth())
        for name, m in s.items():
            self.assertLess(abs(m["at_zhong_t0"]["A"]), 4 * m["at_zhong_t0"]["sA"] + 0.5, name)

    def test_fading_baseline_biases_flat_B1_low(self):
        # a fade of 2 uJy per 100 d, no flare: flat B1 must come out negative,
        # the joint linear fit must not.
        _, s = self._summary(synth(slope_per_day=-0.02, err=0.5, seed=3))
        a0 = s["M0_flat_B1"]["at_zhong_t0"]["A"]
        a3 = s["M3_joint_linear"]["at_zhong_t0"]["A"]
        self.assertLess(a0, -1.0)
        self.assertLess(abs(a3), 4 * s["M3_joint_linear"]["at_zhong_t0"]["sA"])

    def test_injected_flare_recovered_on_fading_baseline(self):
        _, s = self._summary(synth(slope_per_day=-0.02, amp=6.0, err=0.5, seed=5))
        for name in ("M2_linear_B1_AFTER", "M3_joint_linear", "M4_joint_quadratic"):
            z = s[name]["at_zhong_t0"]
            self.assertLess(abs(z["A"] - 6.0), 4 * z["sA"] + 0.3, name)
            self.assertFalse(s[name]["faint_end_excluded_all_t0"], name)

    def test_unusable_key(self):
        eps = [e for e in synth() if e["mjd"] < 60950]   # no AFTER points
        info, rows = T.analyse_key(eps, "k")
        self.assertFalse(info["usable"])
        self.assertEqual(rows, [])


if __name__ == "__main__":
    unittest.main()
