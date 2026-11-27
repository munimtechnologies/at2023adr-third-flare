# SPDX-License-Identifier: Apache-2.0
"""Synthetic check of the PSF photometry in job.py (skipped without numpy/astropy/scipy)."""
import os
import tempfile
import unittest

try:
    import numpy as np
    from astropy.io import fits
    import scipy  # noqa: F401
    HAVE = True
except Exception:  # noqa: BLE001
    HAVE = False


@unittest.skipUnless(HAVE, "numpy/astropy/scipy not installed")
class TestPSFPhotometry(unittest.TestCase):
    def test_recovers_injected_flux(self):
        import job
        import ztffp as Z
        n = 50
        sigma = 1.2
        yy, xx = np.indices((25, 25))
        P = np.exp(-((xx - 12) ** 2 + (yy - 12) ** 2) / (2 * sigma ** 2))
        P /= P.sum()
        hdr = fits.Header()
        hdr["CTYPE1"], hdr["CTYPE2"] = "RA---TAN", "DEC--TAN"
        hdr["CRVAL1"], hdr["CRVAL2"] = Z.RA, Z.DEC
        hdr["CRPIX1"], hdr["CRPIX2"] = 25.3, 24.6   # 1-based; target at x=24.3, y=23.6 (0-based)
        hdr["CD1_1"], hdr["CD1_2"] = -1.0 / 3600, 0.0
        hdr["CD2_1"], hdr["CD2_2"] = 0.0, 1.0 / 3600
        hdr["MAGZP"] = 26.0
        x0, y0 = 24.3, 23.6
        yy, xx = np.indices((n, n))
        img = np.exp(-((xx - x0) ** 2 + (yy - y0) ** 2) / (2 * sigma ** 2))
        img /= img.sum()
        flux_dn = 500.0
        rng = np.random.default_rng(3)
        D = flux_dn * img + rng.normal(0, 2.0, (n, n)) + 5.0
        with tempfile.TemporaryDirectory() as d:
            dp = os.path.join(d, "diff.fits")
            pp = os.path.join(d, "psf.fits")
            fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(D.astype("float32"), header=hdr)]).writeto(dp)
            fits.PrimaryHDU(P).writeto(pp)
            fl, er, info = job.psf_photometry(dp, pp)
        conv = 10 ** (-0.4 * (26.0 - 23.9))
        self.assertAlmostEqual(info["x"], x0, places=3)
        self.assertAlmostEqual(fl / conv, flux_dn, delta=0.05 * flux_dn)
        self.assertAlmostEqual(er / conv, 2.0 * np.sqrt(4 * np.pi * sigma ** 2), delta=3.0)


if __name__ == "__main__":
    unittest.main()
