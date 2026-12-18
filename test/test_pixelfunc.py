from healpy.pixelfunc import *
from healpy._query_disc import boundaries
from healpy._pixelfunc import pix2ring, isnsideok
import numpy as np
import unittest
from healpy._query_disc import query_strip
from healpy.pixelfunc import ring2nest, pix2xyf, xyf2pix


class TestPixelFunc(unittest.TestCase):
    def setUp(self):
        # data fixture
        self.theta0 = [1.52911759, 0.78550497, 1.57079633, 0.05103658, 3.09055608]
        self.phi0 = [0.0, 0.78539816, 1.61988371, 0.78539816, 0.78539816]
        self.lon0 = np.degrees(self.phi0)
        self.lat0 = 90.0 - np.degrees(self.theta0)

    def test_nside2npix(self):
        self.assertEqual(nside2npix(512), 3145728)
        self.assertEqual(nside2npix(1024), 12582912)

    def test_nside2resol(self):
        self.assertAlmostEqual(nside2resol(512, arcmin=True), 6.87097282363)
        self.assertAlmostEqual(nside2resol(1024, arcmin=True), 3.43548641181)

    def test_max_pixrad(self):
        self.assertAlmostEqual(max_pixrad(512), 2.0870552355e-03)
        self.assertAlmostEqual(
            max_pixrad(512, degrees=True), np.rad2deg(2.0870552355e-03)
        )

    def test_nside2pixarea(self):
        self.assertAlmostEqual(nside2pixarea(512), 3.9947416351188569e-06)

    def test_ang2pix_ring(self):
        # ensure nside = 1 << 23 is correctly calculated
        # by comparing the original theta phi are restored.
        # NOTE: nside needs to be sufficiently large!
        id = ang2pix(1048576 * 8, self.theta0, self.phi0, nest=False)
        theta1, phi1 = pix2ang(1048576 * 8, id, nest=False)
        np.testing.assert_array_almost_equal(theta1, self.theta0)
        np.testing.assert_array_almost_equal(phi1, self.phi0)

    def test_ang2pix_ring_outofrange(self):
        # Healpy_Base2 works up to nside = 2**29.
        # Check that a ValueError is raised for nside = 2**30.
        self.assertRaises(
            ValueError, ang2pix, 1 << 30, self.theta0, self.phi0, nest=False
        )

    def test_ang2pix_nest(self):
        # ensure nside = 1 << 23 is correctly calculated
        # by comparing the original theta phi are restored.
        # NOTE: nside needs to be sufficiently large!
        # NOTE: with Healpy_Base this will fail because nside
        #       is limited to 1 << 13 with Healpy_Base.
        id = ang2pix(1048576 * 8, self.theta0, self.phi0, nest=True)
        theta1, phi1 = pix2ang(1048576 * 8, id, nest=True)
        np.testing.assert_array_almost_equal(theta1, self.theta0)
        np.testing.assert_array_almost_equal(phi1, self.phi0)

        self.assertTrue(np.allclose(theta1, self.theta0))
        self.assertTrue(np.allclose(phi1, self.phi0))

    def test_ang2pix_nest_outofrange_doesntcrash(self):
        # Healpy_Base2 works up to nside = 2**29.
        # Check that a ValueError is raised for nside = 2**30.
        self.assertRaises(
            ValueError, ang2pix, 1 << 30, self.theta0, self.phi0, nest=False
        )

    def test_ang2pix_negative_theta(self):
        self.assertRaises(ValueError, ang2pix, 32, -1, 0)

    def test_ang2pix_lonlat(self):
        # Need to decrease the precision of the check because deg not radians
        id = ang2pix(1048576 * 8, self.lon0, self.lat0, nest=False, lonlat=True)
        lon1, lat1 = pix2ang(1048576 * 8, id, nest=False, lonlat=True)
        np.testing.assert_array_almost_equal(lon1, self.lon0, decimal=5)
        np.testing.assert_array_almost_equal(lat1, self.lat0, decimal=5)

        # Now test nested
        id = ang2pix(1048576 * 8, self.theta0, self.phi0, nest=True)
        theta1, phi1 = pix2ang(1048576 * 8, id, nest=True)
        np.testing.assert_array_almost_equal(theta1, self.theta0)
        np.testing.assert_array_almost_equal(phi1, self.phi0)

    def test_vec2pix_lonlat(self):
        # Need to decrease the precision of the check because deg not radians
        vec = ang2vec(self.lon0, self.lat0, lonlat=True)
        lon1, lat1 = vec2ang(vec, lonlat=True)
        np.testing.assert_array_almost_equal(lon1, self.lon0, decimal=5)
        np.testing.assert_array_almost_equal(lat1, self.lat0, decimal=5)

    def test_get_interp_val_lonlat(self):
        m = np.arange(12.0)
        val0 = get_interp_val(m, self.theta0, self.phi0)
        val1 = get_interp_val(m, self.lon0, self.lat0, lonlat=True)
        np.testing.assert_array_almost_equal(val0, val1)

    def test_get_interp_weights(self):
        p0, w0 = (np.array([0, 1, 4, 5]), np.array([1.0, 0.0, 0.0, 0.0]))

        # phi not specified, theta assumed to be pixel
        p1, w1 = get_interp_weights(1, 0)
        np.testing.assert_array_almost_equal(p0, p1)
        np.testing.assert_array_almost_equal(w0, w1)

        # If phi is not specified, lonlat should do nothing
        p1, w1 = get_interp_weights(1, 0, lonlat=True)
        np.testing.assert_array_almost_equal(p0, p1)
        np.testing.assert_array_almost_equal(w0, w1)

        p0, w0 = (np.array([1, 2, 3, 0]), np.array([0.25, 0.25, 0.25, 0.25]))

        p1, w1 = get_interp_weights(1, 0, 0)
        np.testing.assert_array_almost_equal(p0, p1)
        np.testing.assert_array_almost_equal(w0, w1)

        p1, w1 = get_interp_weights(1, 0, 90, lonlat=True)
        np.testing.assert_array_almost_equal(p0, p1)
        np.testing.assert_array_almost_equal(w0, w1)

    def test_get_all_neighbours(self):
        ipix0 = np.array([8, 4, 0, -1, 1, 6, 9, -1])
        ipix1 = get_all_neighbours(1, np.pi / 2, np.pi / 2)
        ipix2 = get_all_neighbours(1, 90, 0, lonlat=True)
        np.testing.assert_array_almost_equal(ipix0, ipix1)
        np.testing.assert_array_almost_equal(ipix0, ipix2)

    def test_fit_dipole(self):
        nside = 32
        npix = nside2npix(nside)
        d = [0.3, 0.5, 0.2]
        vec = np.transpose(pix2vec(nside, np.arange(npix)))
        signal = np.dot(vec, d)
        mono, dipole = fit_dipole(signal)
        self.assertAlmostEqual(mono, 0.0)
        self.assertAlmostEqual(d[0], dipole[0])
        self.assertAlmostEqual(d[1], dipole[1])
        self.assertAlmostEqual(d[2], dipole[2])

    def test_remove_monopole_odd_ring_nside(self):
        nside = 129
        signal = np.ones(12 * nside**2)
        signal[-12:] = 2.0
        residual, mono = remove_monopole(signal, fitval=True)

        # healpy accumulates the monopole over bunches of pixels, while this
        # reference is a single full-map mean; on some platforms (e.g.
        # aarch64) the two reduction orders differ by ~1e-12, so keep atol
        # well above that (the pre-fix regression is ~6e-5)
        expected = signal.mean()
        np.testing.assert_allclose(mono, expected, rtol=0, atol=1e-10)
        np.testing.assert_allclose(residual, signal - expected, rtol=0, atol=1e-10)

    def test_remove_dipole_odd_ring_nside(self):
        nside = 129
        npix = 12 * nside**2
        signal = np.ones(npix)
        signal[-12:] = 2.0
        residual, mono, dipole = remove_dipole(signal, fitval=True)

        design = np.column_stack((np.ones(npix), *pix2vec(nside, np.arange(npix))))
        expected = np.linalg.lstsq(design, signal, rcond=None)[0]
        # healpy accumulates the normal equations in bunches and solves
        # inv(aa) @ v, while this reference uses lstsq on the full design
        # matrix; on aarch64 the two differ by ~1.6e-12, so keep atol well
        # above that (the pre-fix regression is ~6e-5)
        np.testing.assert_allclose(np.r_[mono, dipole], expected, rtol=0, atol=1e-10)
        np.testing.assert_allclose(
            residual, signal - design @ expected, rtol=0, atol=1e-10
        )

    def test_boundaries(self):
        """Test whether the boundary shapes look sane"""
        for lgNside in range(1, 5):
            nside = 1 << lgNside
            for pix in range(nside2npix(nside)):
                for res in range(1, 50, 7):
                    num = 4 * res  # Expected number of points
                    for nest in (True, False):
                        points = boundaries(nside, pix, res, nest=nest)
                        self.assertTrue(points.shape == (3, num))
                        dist = np.linalg.norm(
                            points[:, : num - 1] - points[:, 1:]
                        )  # distance between points
                        self.assertTrue((dist != 0).all())
                        dmin = np.min(dist)
                        dmax = np.max(dist)
                        self.assertTrue(dmax / dmin <= 2.0)

    def test_ring(self):
        for lgNside in range(1, 5):
            nside = 1 << lgNside
            numPix = nside2npix(nside)
            numRings = 4 * nside - 1  # Expected number of rings
            for nest in (True, False):
                pix = np.arange(numPix, dtype=np.int64)
                ring = pix2ring(nside, pix, nest=nest)
                self.assertTrue(pix.shape == ring.shape)
                self.assertTrue(len(set(ring)) == numRings)
                if not nest:
                    first = ring[: numPix - 1]
                    second = ring[1:]
                    self.assertTrue(
                        np.logical_or(first == second, first == second - 1).all()
                    )

    def test_accept_ma_allows_only_keywords(self):
        """Test whether the accept_ma wrapper accepts calls using only keywords."""
        ma = np.zeros(12 * 16 ** 2)
        try:
            ud_grade(map_in=ma, nside_out=32)
        except IndexError:
            self.fail("IndexError raised")

    def test_isnsideok(self):
        """Test the isnsideok."""
        self.assertTrue(isnsideok(nside=1, nest=False))
        self.assertTrue(isnsideok(nside=16, nest=True))

        self.assertTrue(not isnsideok(nside=-16, nest=True))
        self.assertTrue(not isnsideok(nside=-16, nest=False))
        self.assertTrue(not isnsideok(nside=13, nest=True))

    def test_latauto_and_latbounce(self):
        """Test latauto and latbounce features in lonlat2thetaphi."""

        # Test array input
        lat = [-100, -90, 0, 90, 100]
        lon = [0, 60, 90, 0, 180]

        # Test with latauto=False (default)
        theta, phi = lonlat2thetaphi(lon, lat)
        self.assertTrue(
            np.allclose(
                theta,
                [
                    np.pi / 2 - np.deg2rad(-100),
                    np.pi,
                    np.pi / 2,
                    0,
                    np.pi / 2 - np.deg2rad(100),
                ],
            )
        )
        self.assertTrue(
            np.allclose(phi, np.deg2rad([lon[0], lon[1], lon[2], lon[3], lon[4]]))
        )

        # Test with latauto=True and latbounce=True (default)
        theta, phi = lonlat2thetaphi(lon, lat, latauto=True)
        self.assertTrue(
            np.allclose(
                theta,
                [
                    np.pi / 2 + np.deg2rad(80),
                    np.pi,
                    np.pi / 2,
                    0,
                    np.pi / 2 - np.deg2rad(80),
                ],
            )
        )
        self.assertTrue(
            np.allclose(phi, np.deg2rad([lon[0], lon[1], lon[2], lon[3], lon[4]]))
        )

        # Test with latauto=True and latbounce=False
        theta, phi = lonlat2thetaphi(lon, lat, latauto=True, latbounce=False)
        self.assertTrue(
            np.allclose(
                theta,
                [
                    np.pi / 2 + np.deg2rad(80),
                    np.pi / 2 + np.pi / 2,
                    np.pi / 2,
                    0,
                    np.pi / 2 - np.deg2rad(80),
                ],
            )
        )
        self.assertTrue(np.allclose(phi, np.deg2rad([180, 60, 90, 0, 180 + 180])))

        # Test scalar input
        lat_scalar = -100
        lon_scalar = 10

        # Test with latauto=False (default)
        theta_scalar, phi_scalar = lonlat2thetaphi(lon_scalar, lat_scalar)
        self.assertTrue(np.allclose(theta_scalar, np.pi / 2 + np.deg2rad(100)))
        self.assertTrue(np.allclose(phi_scalar, np.deg2rad(lon_scalar)))

        # Test with latauto=True and latbounce=True (default)
        theta_scalar, phi_scalar = lonlat2thetaphi(lon_scalar, lat_scalar, latauto=True)
        self.assertTrue(np.allclose(theta_scalar, np.pi / 2 + np.deg2rad(80)))
        self.assertTrue(np.allclose(phi_scalar, np.radians(lon_scalar)))

        # Test with latauto=True and latbounce=False
        theta_scalar, phi_scalar = lonlat2thetaphi(
            lon_scalar, lat_scalar, latauto=True, latbounce=False
        )
        self.assertTrue(np.allclose(theta_scalar, np.pi / 2 + np.deg2rad(80)))
        self.assertTrue(np.allclose(phi_scalar, np.deg2rad(lon_scalar) + np.pi))

    def test_latauto_leaves_input_arrays_unchanged(self):
        """latauto must fold outputs, not the caller's arrays."""
        for latbounce in (True, False):
            with self.subTest(latbounce=latbounce):
                lat = np.array([-100.0, -90.0, 0.0, 90.0, 100.0])
                lon = np.array([0.0, 60.0, 90.0, 0.0, 180.0])
                lat_before = lat.copy()
                lon_before = lon.copy()

                theta, phi = lonlat2thetaphi(
                    lon, lat, latauto=True, latbounce=latbounce
                )

                np.testing.assert_array_equal(lat, lat_before)
                np.testing.assert_array_equal(lon, lon_before)
                self.assertFalse(np.shares_memory(theta, lat))
                self.assertFalse(np.shares_memory(phi, lon))

                ang2pix(
                    16,
                    lon,
                    lat,
                    lonlat=True,
                    latauto=True,
                    latbounce=latbounce,
                )

                np.testing.assert_array_equal(lat, lat_before)
                np.testing.assert_array_equal(lon, lon_before)

    def test_latauto_accepts_read_only_input(self):
        """latauto must work on read-only arrays and bounce at the poles."""
        lat = np.array([100.0, -100.0])
        lon = np.array([10.0, 20.0])
        lat.flags.writeable = False
        lon.flags.writeable = False

        theta, phi = lonlat2thetaphi(lon, lat, latauto=True)
        np.testing.assert_allclose(theta, np.pi / 2 - np.deg2rad([80.0, -80.0]))
        np.testing.assert_allclose(phi, np.deg2rad([10.0, 20.0]))

        theta, phi = lonlat2thetaphi(lon, lat, latauto=True, latbounce=False)
        np.testing.assert_allclose(theta, np.pi / 2 - np.deg2rad([80.0, -80.0]))
        np.testing.assert_allclose(phi, np.deg2rad([190.0, 200.0]))

    def test_latauto_accepts_read_only_strided_input(self):
        """Folding supports read-only, non-contiguous coordinate views."""
        lat_storage = np.array(
            [-100.0, 999.0, -90.0, 999.0, 0.0, 999.0, 90.0, 999.0, 100.0]
        )
        lon_storage = np.array(
            [0.0, 999.0, 60.0, 999.0, 90.0, 999.0, 0.0, 999.0, 180.0]
        )
        lat_storage.flags.writeable = False
        lon_storage.flags.writeable = False
        lat = lat_storage[::2]
        lon = lon_storage[::2]
        self.assertFalse(lat.flags.writeable)
        self.assertFalse(lon.flags.writeable)

        theta, phi = lonlat2thetaphi(lon, lat, latauto=True, latbounce=False)

        np.testing.assert_allclose(theta, np.deg2rad([170.0, 180.0, 90.0, 0.0, 10.0]))
        np.testing.assert_allclose(phi, np.deg2rad([180.0, 60.0, 90.0, 0.0, 360.0]))
        np.testing.assert_array_equal(
            lat_storage,
            [-100.0, 999.0, -90.0, 999.0, 0.0, 999.0, 90.0, 999.0, 100.0],
        )
        np.testing.assert_array_equal(
            lon_storage,
            [0.0, 999.0, 60.0, 999.0, 90.0, 999.0, 0.0, 999.0, 180.0],
        )

    def test_latauto_preserves_array_output_dtype(self):
        """Output buffers use the dtype selected by NumPy's radians ufunc."""
        for dtype in (np.int16, np.float32, np.float64):
            with self.subTest(dtype=dtype):
                lat = np.array([-100, 100], dtype=dtype)
                lon = np.array([10, 20], dtype=dtype)

                theta, phi = lonlat2thetaphi(lon, lat, latauto=True, latbounce=False)

                self.assertEqual(theta.dtype, np.radians(lat).dtype)
                self.assertEqual(phi.dtype, np.radians(lon).dtype)
                np.testing.assert_allclose(
                    theta,
                    np.deg2rad([170.0, 10.0]),
                    rtol=1e-6,
                    atol=1e-6,
                )
                np.testing.assert_allclose(
                    phi,
                    np.deg2rad([190.0, 200.0]),
                    rtol=1e-6,
                    atol=1e-6,
                )

    def test_latauto_scalar_returns_scalars(self):
        """Using zero-dimensional work buffers must not change scalar returns."""
        for dtype in (int, np.float32, np.float64):
            with self.subTest(dtype=dtype):
                theta, phi = lonlat2thetaphi(
                    dtype(10),
                    dtype(-100),
                    latauto=True,
                    latbounce=False,
                )

                self.assertTrue(np.isscalar(theta))
                self.assertTrue(np.isscalar(phi))
                self.assertAlmostEqual(theta, np.deg2rad(170.0), places=6)
                self.assertAlmostEqual(phi, np.deg2rad(190.0), places=6)

    def test_latauto_avoids_integer_overflow_when_adjusting_longitude(self):
        """Longitude adjustment takes place in the floating output buffer."""
        lat = np.array([100], dtype=np.int16)
        lon = np.array([32700], dtype=np.int16)

        _, phi = lonlat2thetaphi(lon, lat, latauto=True, latbounce=False)

        np.testing.assert_allclose(phi, np.deg2rad([32880.0]), rtol=1e-6)
        np.testing.assert_array_equal(lon, [32700])

    def test_query_strip_nest(self):
        # Test query_strip with nest=True, which was previously crashing
        nside = 2
        theta1 = 1
        theta2 = 2

        # Expected result using the workaround from the issue description
        expected_result = ring2nest(
            nside, query_strip(nside, theta1, theta2, nest=False)
        )

        # Actual result with nest=True
        actual_result = query_strip(nside, theta1, theta2, nest=True)

        np.testing.assert_array_equal(actual_result, expected_result)

    def test_xyf2pix_pix2xyf_int64_roundtrip(self):
        """Regression for cross-platform int64 ufunc behavior and xyf2pix round-trip."""
        nside = 16
        ipix = np.array([0, 427, 1440, 1520, 3068], dtype=np.int64)

        for nest in (True, False):
            x, y, face = pix2xyf(nside, ipix, nest=nest)
            self.assertEqual(x.dtype, np.int64)
            self.assertEqual(y.dtype, np.int64)
            self.assertEqual(face.dtype, np.int64)

            roundtrip = xyf2pix(nside, x, y, face, nest=nest)
            self.assertEqual(roundtrip.dtype, np.int64)
            np.testing.assert_array_equal(roundtrip, ipix)

    def test_ud_grade_upgrade_power_preserves_unseen(self):
        """Regression test: upgrading with ``power`` must not scale UNSEEN.

        The children of a missing pixel stay UNSEEN (still recognized by
        ``mask_bad``), while good pixels are scaled by
        ``(nside_out/nside_in)**power``.
        """
        for dtype in (np.float64, np.float32):
            for power, expected in ((-2, 2.0), (2, 32.0)):
                with self.subTest(dtype=dtype, power=power):
                    m = np.full(12, 8.0, dtype=dtype)
                    m[0] = UNSEEN
                    out = ud_grade(m, 2, order_out="NEST", power=power)
                    np.testing.assert_array_equal(
                        out[:4], np.full(4, UNSEEN, dtype=dtype)
                    )
                    np.testing.assert_allclose(out[4:], expected)
                    self.assertEqual(int(mask_bad(out).sum()), 4)

    def test_ud_grade_upgrade_power_minus2_sum_invariant(self):
        """power=-2 upgrades keep the sum over good pixels invariant (hitmaps)."""
        m = np.ones(12 * 16)
        m[3] = UNSEEN
        out = ud_grade(m, 8, order_out="NEST", power=-2)
        self.assertTrue(np.isclose(out[~mask_bad(out)].sum(), m[m != UNSEEN].sum()))

    def test_ud_grade_downgrade_power_preserves_unseen(self):
        """Downgrading with ``power`` keeps UNSEEN and scales good pixels."""
        # fully masked superpixel (NEST children 0-3) stays UNSEEN
        m = np.full(48, 8.0)
        m[0:4] = UNSEEN
        out = ud_grade(m, 1, order_in="NEST", order_out="NEST", power=-2)
        self.assertTrue(mask_bad(out)[0])
        self.assertEqual(int(mask_bad(out).sum()), 1)
        np.testing.assert_allclose(out[1:], np.full(11, 32.0))
        # partially masked superpixel: mean of good children scaled by power
        m_part = np.full(48, 8.0)
        m_part[0] = UNSEEN
        out_part = ud_grade(m_part, 1, order_in="NEST", order_out="NEST", power=-2)
        np.testing.assert_allclose(out_part, np.full(12, 32.0))
