"""Probe the extension surface with exact small examples, using the same compiled library."""

import unittest
import numpy as np
from topolab_tda import _native as engine


class Geometry(unittest.TestCase):
    def test_both_alpha_outputs_reject_unrepresentable_births(self):
        for keep in (False, True):
            for s in (2.0**-600, 2.0**530):
                coords = np.array([0., 0., 0., 0., s, 0., 0., 0.])
                with self.assertRaisesRegex(ValueError, "squared radius .*rescale the points"):
                    engine.weighted_alpha_pipeline(coords, 1., 2, keep, np.nan)

    def test_near_square(self):
        # Checkerboard heights give a diagonal covariance with small z variance.
        # Projection retains the coordinate axes and recovers the exact unit square.
        h = 2.0**-30
        xyz = np.array([0.0, 0, h, 0, 1, 0, -h, 0, 0, 1, -h, 0, 1, 1, h, 0])
        out = engine.weighted_alpha_pipeline(xyz, np.inf, 2, True, 1.0e-5)
        rank, dist = out["projection_info"]
        self.assertEqual(rank, 2)
        self.assertGreater(dist, 0)
        self.assertEqual(dist, h)
        np.testing.assert_array_equal(
            out["pairs"],
            [0, 0, 0.25, 0, 0, 0.25, 0, 0, 0.25, 0, 0, np.inf, 1, 0.25, 0.5],
        )
        # Raising only one corner instead picks the diagonals. The
        # normalized vector uses q=1/sqrt(2) in binary64. The small tilt
        # contributes O(h^2) to the projected coordinates. The squared half-edge
        # length is q^2/2 and the triangle squared radius is q^2.
        xyz[2::4] = [0, 0, 0, h]
        rotated = engine.weighted_alpha_pipeline(xyz, np.inf, 2, True, 1.0e-5)
        self.assertEqual(rotated["projection_info"][0], 2)
        self.assertGreater(rotated["projection_info"][1], 0)
        self.assertLess(rotated["projection_info"][1], h)
        q = 1.0 / np.sqrt(2.0)
        r = q * q / 2
        np.testing.assert_array_equal(
            rotated["pairs"], [0, 0, r, 0, 0, r, 0, 0, r, 0, 0, np.inf, 1, r, 2 * r]
        )
        xyz[-2] = 0
        exact = engine.weighted_alpha_pipeline(xyz, np.inf, 2, False, 1.0e-5)
        self.assertIsNone(exact["projection_info"])
        np.testing.assert_array_equal(exact["pairs"], out["pairs"])

    def test_empty_order_two_cover(self):
        # Minimum pair separation is 2. Balls at squared radius 0.1
        # are disjoint, with five order-one components and no double cover.
        xyz = np.array([0.0, 0, 0, 2, 0, 0, 0, 2, 0, 0, 0, 2, 3, 3, 3])
        out = engine.order_k_delaunay_mosaic_pipeline(xyz, 2, 0.1, 2, 2, True)
        self.assertIsNone(out["pairs"])
        for arr, expected in zip(out["simplices"], [[], [0], []], strict=True):
            np.testing.assert_array_equal(arr, expected)
        np.testing.assert_array_equal(
            engine.order_k_delaunay_mosaic_pipeline(xyz, 1, 0.1, 2, 2, True)["pairs"],
            [0, 0, np.inf] * 5,
        )

    def test_cloud_scale_and_centre(self):
        xy = np.zeros((1024, 2))
        xy[:, 0] = np.arange(1024)
        for k in (32, 33):
            bad = xy.copy()
            bad[0, 0], bad[-1, 0] = 2.0**530, 2.0**-600
            # Reducing the first to order one loses the second entirely.
            self.assertEqual(bad[-1, 0] * 2.0**-530, 0)
            with self.assertRaisesRegex(
                ValueError,
                "^a nonzero filtration value rounds to zero in double precision; rescale the points$",
            ):
                engine.ellipsoid_geometry(bad.ravel(), 2, k, 4.0)
            fits = engine.ellipsoid_geometry(xy.ravel(), 2, k, 4.0).reshape(1024, 8)
            np.testing.assert_array_equal(fits[:, :2], xy)
            np.testing.assert_array_equal(fits[:, -2:], np.tile([1.0, 0.25], (1024, 1)))


if __name__ == "__main__":
    unittest.main(verbosity=2)
