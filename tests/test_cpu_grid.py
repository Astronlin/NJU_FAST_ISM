"""Check spherical CPU support against independent all-pair distances."""
import unittest

from astropy.coordinates import angular_separation
from astropy.wcs import WCS
import numpy as np

from fastfish.processing.pipeline import _gridder


class SphericalCPUGrid(unittest.TestCase):
    def test_support_and_weighted_values_across_frames_and_batches(self):
        rng = np.random.default_rng(896)
        for ctype, lon0 in [(['RA---TAN', 'DEC--TAN'], 359.99),
                            (['GLON-TAN', 'GLAT-TAN'], 42.)]:
            with self.subTest(ctype=ctype):
                wcs = WCS(naxis=2)
                wcs.wcs.ctype = ctype
                wcs.wcs.crval = [lon0, 5.]
                wcs.wcs.crpix = [8.4, 7.3]
                wcs.wcs.cdelt = [-1/60, 1/60]
                header = dict(wcs.to_header(), NAXIS=2, NAXIS1=17, NAXIS2=15)
                y, x = np.indices((15, 17))
                px_lon, px_lat = np.deg2rad(wcs.all_pix2world(x.ravel(), y.ravel(), 0))
                lon, lat = wcs.all_pix2world(rng.uniform(2, 13, 360), rng.uniform(2, 11, 360), 0)
                data = rng.normal(20., 8., (len(lon), 7))
                sigma = np.deg2rad(1.5/60)/np.sqrt(8*np.log(2))
                d = angular_separation(px_lon[:, None], px_lat[:, None],
                                       np.deg2rad(lon)[None, :], np.deg2rad(lat)[None, :])
                weight = np.where(d < 3*sigma, np.exp(-.5*(d/sigma)**2), 0.)
                total_weight = weight.sum(axis=1)
                expected = np.full((len(px_lon), data.shape[1]), np.nan)
                np.divide(weight @ data, total_weight[:, None], out=expected,
                          where=total_weight[:, None] > 0)
                grid = _gridder(header)
                for start in range(0, len(lon), 77):
                    part = slice(start, start+77)
                    grid.grid(lon[part], lat[part], data[part])
                actual = grid.get_datacube().reshape(7, -1).T
                np.testing.assert_array_equal(np.isfinite(actual), np.isfinite(expected))
                np.testing.assert_allclose(actual, expected, atol=1e-10, rtol=0)
                np.testing.assert_allclose(grid.get_weights()[0].ravel(), total_weight,
                                           atol=1e-9, rtol=0)
                self.assertTrue(np.isnan(actual).any())


if __name__ == '__main__':
    unittest.main()
