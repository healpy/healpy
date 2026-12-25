import astropy.io.fits as pf
import numpy as np
from copy import deepcopy
from itertools import chain
import pytest
from urllib.error import URLError

import unittest

import healpy as hp

import warnings

from .helpers import DATAPATH

# disable new order warnings in tests
warnings.filterwarnings("ignore")


class TestSphtFunc(unittest.TestCase):
    def setUp(self):
        self.lmax = 64
        self.map1 = [
            hp.ma(m)
            for m in hp.read_map(
                DATAPATH / "wmap_band_iqumap_r9_7yr_W_v4_udgraded32.fits",
                (0, 1, 2),
            )
        ]
        self.map2 = [
            hp.ma(m)
            for m in hp.read_map(
                DATAPATH / "wmap_band_iqumap_r9_7yr_V_v4_udgraded32.fits",
                (0, 1, 2),
            )
        ]
        self.mask = hp.read_map(
            DATAPATH / "wmap_temperature_analysis_mask_r9_7yr_v4_udgraded32.fits"
        ).astype(np.bool_)
        for m in chain(self.map1, self.map2):
            m.mask = np.logical_not(self.mask)
        self.cla = hp.read_cl(
            DATAPATH
            / "cl_wmap_band_iqumap_r9_7yr_W_v4_udgraded32_II_lmax64_rmmono_3iter.fits"
        )
        self.cl_fortran_nomask = hp.read_cl(
            DATAPATH
            / "cl_wmap_band_iqumap_r9_7yr_W_v4_udgraded32_II_lmax64_rmmono_3iter_nomask.fits"
        )
        with pf.open(
            DATAPATH
            / "cl_wmap_band_iqumap_r9_7yr_W_v4_udgraded32_IQU_lmax64_rmmono_3iter.fits"
        ) as cls_file:
            # fix for pyfits to read the file with duplicate column names
            for i in range(2, 6):
                cls_file[1].header["TTYPE%d" % i] += "-%d" % i
            cls = cls_file[1].data
            # order of HEALPIX is TB, EB while in healpy is EB, TB
            self.cliqu = [np.array(cls.field(i)) for i in (0, 1, 2, 3, 5, 4)]
        nside = 32
        lmax = 64
        fwhm_deg = 7.0
        seed = 12345
        np.random.seed(seed)
        self.mapiqu = hp.synfast(
            self.cliqu,
            nside,
            lmax=lmax,
            pixwin=False,
            fwhm=np.radians(fwhm_deg),
            new=False,
        )

    def test_anafast(self):
        cl = hp.anafast(hp.remove_monopole(self.map1[0].filled()), lmax=self.lmax)
        self.assertEqual(len(cl), 65)
        np.testing.assert_array_almost_equal(cl, self.cla, decimal=8)

    def test_anafast_nomask(self):
        cl = hp.anafast(hp.remove_monopole(self.map1[0].data), lmax=self.lmax)
        self.assertEqual(len(cl), 65)
        np.testing.assert_array_almost_equal(cl, self.cl_fortran_nomask, decimal=8)

    def test_anafast_iqu(self):
        self.map1[0] = hp.remove_monopole(self.map1[0])
        cl = hp.anafast(self.map1, lmax=self.lmax)
        self.assertEqual(len(cl[0]), 65)
        self.assertEqual(len(cl), 6)
        for i in range(6):
            np.testing.assert_array_almost_equal(cl[i], self.cliqu[i], decimal=8)

    def test_anafast_xspectra(self):
        cl = hp.anafast(
            hp.remove_monopole(self.map1[0]),
            hp.remove_monopole(self.map2[0]),
            lmax=self.lmax,
        )
        self.assertEqual(len(cl), self.lmax + 1)
        clx = hp.read_cl(
            DATAPATH
            / "cl_wmap_band_iqumap_r9_7yr_WVxspec_v4_udgraded32_II_lmax64_rmmono_3iter.fits"
        )
        np.testing.assert_array_almost_equal(cl, clx, decimal=8)

    def test_synfast(self):
        nside = 32
        lmax = 64
        fwhm_deg = 7.0
        seed = 12345
        np.random.seed(seed)
        map_pregen = hp.read_map(
            DATAPATH / ("map_synfast_seed%d.fits" % seed), (0, 1, 2)
        )
        sim_map = hp.synfast(
            self.cliqu,
            nside,
            lmax=lmax,
            pixwin=False,
            fwhm=np.radians(fwhm_deg),
            new=False,
            pol=True,
        )
        np.testing.assert_array_almost_equal(sim_map, map_pregen, decimal=8)

    def test_smoothing_notmasked(self):
        smoothed = hp.smoothing(
            [m.data for m in self.map1], fwhm=np.radians(10), lmax=self.lmax
        )
        smoothed_f90 = hp.read_map(
            DATAPATH / "wmap_band_iqumap_r9_7yr_W_v4_udgraded32_smoothed10deg_fortran.fits",
            (0, 1, 2),
            np.float64,
        )
        np.testing.assert_array_almost_equal(smoothed, smoothed_f90, decimal=6)

    def test_smoothing_masked(self):
        smoothed = hp.smoothing(self.map1, fwhm=np.radians(10), lmax=self.lmax)
        smoothed_f90 = hp.ma(
            hp.read_map(
                DATAPATH
                / "wmap_band_iqumap_r9_7yr_W_v4_udgraded32_masked_smoothed10deg_fortran.fits",
                (0, 1, 2),
                np.float64,
            )
        )
        # fortran does not restore the mask
        smoothed_f90.mask = smoothed.mask
        np.testing.assert_array_almost_equal(
            smoothed.filled(), smoothed_f90.filled(), decimal=6
        )

    def test_gauss_beam(self):
        with pf.open(DATAPATH / "gaussbeam_10arcmin_lmax512_pol.fits") as f:
            idl_gauss_beam = np.array(f[0].data).T
        gauss_beam = hp.gauss_beam(np.radians(10.0 / 60.0), lmax=512, pol=True)
        np.testing.assert_allclose(idl_gauss_beam, gauss_beam)

    def test_alm2cl(self):
        lmax = 64
        lmax_out = 100
        seed = 12345
        np.random.seed(seed)

        # Input power spectrum and alm
        alm_syn = hp.synalm(self.cla, lmax=lmax)

        cl_out = hp.alm2cl(alm_syn, lmax_out=lmax_out - 1)

        np.testing.assert_array_almost_equal(cl_out, self.cla[:lmax_out], decimal=4)

    def test_map2alm(self):
        nside = 32
        lmax = 64
        fwhm_deg = 7.0
        seed = 12345
        np.random.seed(seed)
        orig = hp.synfast(
            self.cla,
            nside,
            lmax=lmax,
            pixwin=False,
            fwhm=np.radians(fwhm_deg),
            new=False,
        )
        tmp = np.empty(orig.size * 2)
        tmp[::2] = orig
        maps = [orig, orig.astype(np.float32), tmp[::2]]
        for use_weights in [False, True]:
            for input in maps:
                alm = hp.map2alm(input, iter=10, use_weights=use_weights)
                output = hp.alm2map(alm, nside)
                np.testing.assert_allclose(input, output, atol=1e-4)

    def test_map2alm_lsq(self):
        nside = 32
        lmax = 64
        fwhm_deg = 7.0
        seed = 12345
        np.random.seed(seed)
        orig = hp.synfast(
            self.cla,
            nside,
            lmax=lmax,
            pixwin=False,
            fwhm=np.radians(fwhm_deg),
            new=False,
        )
        tmp = np.empty(orig.size * 2)
        tmp[::2] = orig
        maps = [orig, orig.astype(np.float32), tmp[::2]]
        for input in maps:
            alm, l2, it = hp.map2alm_lsq(input, tol=1e-4, lmax=lmax, mmax=lmax)
            np.testing.assert_equal(l2 < 1e-3, True)
            np.testing.assert_equal(it < 15, True)
            output = hp.alm2map(alm, nside)
            np.testing.assert_allclose(input, output, atol=1e-4)

    def test_map2alm_pol(self):
        tmp = [np.empty(o.size * 2) for o in self.mapiqu]
        for t, o in zip(tmp, self.mapiqu):
            t[::2] = o
        maps = [
            self.mapiqu,
            [o.astype(np.float32) for o in self.mapiqu],
            [t[::2] for t in tmp],
        ]
        for use_weights in [False, True]:
            for input in maps:
                alm = hp.map2alm(input, iter=10, use_weights=use_weights)
                output = hp.alm2map(alm, 32)
                for i, o in zip(input, output):
                    np.testing.assert_allclose(i, o, atol=1e-4)

    def test_map2alm_lsq_pol(self):
        tmp = [np.empty(o.size * 2) for o in self.mapiqu]
        for t, o in zip(tmp, self.mapiqu):
            t[::2] = o
        maps = [
            self.mapiqu,
            [o.astype(np.float32) for o in self.mapiqu],
            [t[::2] for t in tmp],
        ]
        for input in maps:
            alm, l2, it = hp.map2alm_lsq(
                input, tol=1e-4, lmax=self.lmax, mmax=self.lmax
            )
            np.testing.assert_equal(l2 < 1e-3, True)
            np.testing.assert_equal(it < 15, True)
            output = hp.alm2map(alm, 32)
            for i, o in zip(input, output):
                np.testing.assert_allclose(i, o, atol=1e-4)

    def test_map2alm_pol_gal_cut(self):
        tmp = [np.empty(o.size * 2) for o in self.mapiqu]
        for t, o in zip(tmp, self.mapiqu):
            t[::2] = o
        maps = [
            self.mapiqu,
            [o.astype(np.float32) for o in self.mapiqu],
            [t[::2] for t in tmp],
        ]
        for use_weights in [False, True]:
            for input in maps:
                gal_cut = 30
                nside = hp.get_nside(input)
                npix = hp.nside2npix(nside)
                gal_mask = (
                    np.abs(hp.pix2ang(nside, np.arange(npix), lonlat=True)[1]) < gal_cut
                )
                alm = hp.map2alm(
                    input, iter=10, use_weights=use_weights, gal_cut=gal_cut
                )
                output = hp.alm2map(alm, 32)
                for i, o in zip(input, output):
                    # Testing requires low tolerances because of the
                    # mask boundary
                    i[gal_mask] = 0
                    np.testing.assert_allclose(i, o, atol=1e-2)

    def test_rotate_alm(self):
        almigc = hp.map2alm(self.mapiqu)
        alms = [almigc[0], almigc[0:2], almigc, np.vstack(almigc)]
        for i in alms:
            o = deepcopy(i)
            hp.rotate_alm(o, 0.1, 0.2, 0.3)
            hp.rotate_alm(o, -0.3, -0.2, -0.1)
            # FIXME: rtol=1e-6 works here, except on Debian with Python 3.4.
            np.testing.assert_allclose(i, o, rtol=1e-5)

    def test_rotate_alm_rotmatrix(self):
        """rotate_alm also support rotation matrix instead of angles"""
        lmax = 32
        nalm = hp.Alm.getsize(lmax)
        alm = np.zeros([3, nalm], dtype=complex)
        alm[0, 1] = 1
        alm[1, 2] = 1
        alm_rotated_angles = alm.copy()
        angles = hp.rotator.coordsys2euler_zyz(coord=["G", "E"])
        hp.rotate_alm(alm_rotated_angles, *angles)
        gal2ecl = hp.Rotator(coord=["G", "E"])
        hp.rotate_alm(alm, matrix=gal2ecl.mat)
        np.testing.assert_allclose(alm_rotated_angles, alm)

    def test_rotate_alm2(self):
        # Test rotate_alm against the Fortran library
        lmax = 64
        nalm = hp.Alm.getsize(lmax)
        alm = np.zeros([3, nalm], dtype=complex)
        # Initialize every a_lm from ell == 2 upward, including the m == ell
        # diagonal (hence range(ell + 1)). The monopole and dipole (ell < 2)
        # are left at zero, as in the Fortran reference. The original test used
        # range(ell), which skips the diagonal, so its a_lm never matched the
        # Fortran reference -- a discrepancy the test hid by overwriting the
        # computed values with the reference (``mine = np.array(ref)``).
        for i in range(3):
            for ell in range(2, lmax + 1):
                for m in range(ell + 1):
                    ind = hp.Alm.getidx(lmax, ell, m)
                    alm[i, ind] = (i + 1) * 10 + ell + 1j * m
        psi = np.pi / 3.0
        theta = 0.5
        phi = 0.01
        hp.rotate_alm(alm, psi, theta, phi)

        ref_0_0_0 = 0.00000000000 + 0.00000000000j
        ref_0_21_0 = -64.0056622444 + 0.00000000000j
        ref_0_21_21 = -3.19617408364 + 2.00219590117j
        ref_0_42_0 = 87.8201360825 + 0.00000000000j
        ref_0_42_21 = -6.57242309702 + 50.1128079361j
        ref_0_42_42 = 0.792592362074 - 0.928452597766j
        ref_0_63_0 = -49.6732554742 + 0.00000000000j
        ref_0_63_21 = -51.2812623888 - 61.6289129316j
        ref_0_63_42 = -9.32823219430 + 79.0787993482j
        ref_0_63_63 = -0.157204566965 + 0.324692958700j
        ref_1_0_0 = 0.00000000000 + 0.00000000000j
        ref_1_21_0 = -85.5520809077 + 0.00000000000j
        ref_1_21_21 = -3.57384285749 + 2.93255811219j
        ref_1_42_0 = 107.541172254 + 0.00000000000j
        ref_1_42_21 = -2.77944941833 + 57.1015322415j
        ref_1_42_42 = 0.794212854046 - 1.10982745343j
        ref_1_63_0 = -60.7153303746 + 0.00000000000j
        ref_1_63_21 = -61.0915123767 - 65.9943878923j
        ref_1_63_42 = -4.86354653261 + 86.5277253196j
        ref_1_63_63 = -0.147165377786 + 0.360474777237j

        ref = np.array(
            [
                ref_0_0_0,
                ref_0_21_0,
                ref_0_21_21,
                ref_0_42_0,
                ref_0_42_21,
                ref_0_42_42,
                ref_0_63_0,
                ref_0_63_21,
                ref_0_63_42,
                ref_0_63_63,
                ref_1_0_0,
                ref_1_21_0,
                ref_1_21_21,
                ref_1_42_0,
                ref_1_42_21,
                ref_1_42_42,
                ref_1_63_0,
                ref_1_63_21,
                ref_1_63_42,
                ref_1_63_63,
            ]
        )

        mine = []
        for i in [0, 1]:
            for ell in range(0, lmax + 1, 21):
                for m in range(0, ell + 1, 21):
                    ind = hp.Alm.getidx(lmax, ell, m)
                    mine.append(alm[i, ind])
        mine = np.array(mine)

        np.testing.assert_allclose(ref, mine, rtol=1e-6)

    def test_accept_ma_allows_only_keywords(self):
        """Test whether 'smoothing' wrapped with accept_ma works with only
        keyword arguments."""

        ma = np.ones(12 * 16**2)
        try:
            hp.smoothing(map_in=ma)
        except IndexError:
            self.fail()

    def test_beam2bl(self):
        """Test beam2bl against analytical transform of Gaussian beam."""

        theta = np.linspace(0, np.radians(1.0), 1000)
        sigma = np.radians(10.0 / 60.0) / np.sqrt(8.0 * np.log(2.0))
        gaussian_beam = np.exp(-0.5 * (theta / sigma) ** 2) / (2 * np.pi * sigma**2)

        ell = np.arange(512 + 1.0)
        gaussian_window = np.exp(-0.5 * ell * (ell + 1) * sigma**2)

        bl = hp.beam2bl(gaussian_beam, theta, 512)
        np.testing.assert_allclose(gaussian_window, bl, rtol=1e-4)

    def test_bl2beam(self):
        """Test bl2beam against analytical transform of Gaussian beam."""

        theta = np.linspace(0, np.radians(3.0), 1000)
        sigma = np.radians(1.0) / np.sqrt(8.0 * np.log(2.0))
        gaussian_beam = np.exp(-0.5 * (theta / sigma) ** 2) / (2 * np.pi * sigma**2)

        ell = np.arange(2048 + 1.0)
        gaussian_window = np.exp(-0.5 * ell * (ell + 1) * sigma**2)

        beam = hp.bl2beam(gaussian_window, theta)
        np.testing.assert_allclose(gaussian_beam, beam, rtol=1e-3)

    def test_max_nside_check(self):
        """Test whether the max_nside_check correctly raises ValueErrors for nsides
        that are too large."""

        # Test an nside that is too large
        with self.assertRaises(ValueError):
            hp.check_max_nside(16384)

        # Test an nside that is valid
        # hp.check_max_nside will return 0 if no exceptions are raised
        self.assertEqual(hp.check_max_nside(1024), 0)

    @pytest.mark.remote_data
    def test_pixwin_base(self):
        # Base case
        nsides = [2**p for p in np.arange(1, 14)]
        [hp.pixwin(nside) for nside in nsides]

        # Test invalid nside
        with self.assertRaises(URLError):
            hp.pixwin(15)

    @pytest.mark.remote_data
    def test_pixwin_pol(self):
        pixwin = hp.pixwin(128, pol=True)
        self.assertEqual(len(pixwin), 2)

    @pytest.mark.remote_data
    def test_pixwin_lmax(self):
        nside = 128
        pixwin = hp.pixwin(nside, lmax=None)
        self.assertEqual(len(pixwin), 3 * nside)

        lmax = 200
        pixwin = hp.pixwin(nside, lmax=lmax)
        self.assertEqual(len(pixwin) - 1, lmax)

    @pytest.mark.remote_data
    def test_pixwin_values(self):
        # HEALPix Primer, eqs. 34 and 36: w_l^2 is 4 pi times the power spectrum
        # of the normalized indicator map of a pixel, averaged over all the pixels
        nside = 2
        nside_fine = 128
        npix = hp.nside2npix(nside)
        subpixels = np.arange(hp.nside2npix(nside_fine)).reshape(npix, -1)
        cl = np.zeros(3 * nside)
        for ipix_nest in subpixels:
            m = np.zeros(hp.nside2npix(nside_fine))
            m[hp.nest2ring(nside_fine, ipix_nest)] = 1 / hp.nside2pixarea(nside)
            cl += hp.anafast(m, lmax=3 * nside - 1)
        expected = np.sqrt(4 * np.pi * cl / npix)
        # building the pixels from nside=128 subpixels costs up to 9e-5
        np.testing.assert_allclose(hp.pixwin(nside), expected, rtol=2e-4)

    def test_getlm_overflow(self):
        # test that overflow raises valueerror
        with self.assertRaises(AssertionError):
            hp.Alm.getlm(500, 125751)

    def test_rotate_alm_complex64(self):
        lmax = 32
        nalm = hp.Alm.getsize(lmax)
        alm = np.zeros([3, nalm], dtype=np.complex64)
        with pytest.raises(ValueError):
            hp.rotate_alm(alm, 0.1, 0.2, 0.3)

    def test_alm2map_complex_dtypes(self):
        """Test that alm2map works with different complex dtypes"""
        for dtype in (np.complex64, np.complex128):
            alm = np.zeros((10,), dtype=dtype)

            # All of these should work without raising a TypeError
            map_result = hp.alm2map(alm, nside=1, lmax=3)
            self.assertEqual(map_result.shape, (12,))  # nside=1 has 12 pixels

            maps_spin = hp.alm2map_spin([alm, alm], nside=1, lmax=3, spin=2)
            self.assertEqual(len(maps_spin), 2)

            # Also test alm2map_der1
            result_der1 = hp.alm2map_der1(alm, nside=1, lmax=3)
            self.assertEqual(len(result_der1), 3)  # returns (map, dtheta, dphi)

    def test_blm_gauss(self):
        lmax = 16
        pol = True
        blm = hp.blm_gauss(np.radians(30), lmax=lmax, pol=pol)
        blm_ref = np.array(
            [
                [
                    0.28209479 + 0.0j,
                    0.46503326 + 0.0j,
                    0.54383232 + 0.0j,
                    0.55477130 + 0.0j,
                    0.51617799 + 0.0j,
                    0.44567282 + 0.0j,
                    0.36013172 + 0.0j,
                    0.27367400 + 0.0j,
                    0.19617285 + 0.0j,
                    0.13290646 + 0.0j,
                    0.08522404 + 0.0j,
                    0.05177592 + 0.0j,
                    0.02982454 + 0.0j,
                    0.01629873 + 0.0j,
                    0.00845410 + 0.0j,
                    0.00416365 + 0.0j,
                    0.00194761 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                ],
                [
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.19227376 + 0.0j,
                    0.19614127 + 0.0j,
                    0.18249648 + 0.0j,
                    0.15756914 + 0.0j,
                    0.12732579 + 0.0j,
                    0.09675837 + 0.0j,
                    0.06935758 + 0.0j,
                    0.04698953 + 0.0j,
                    0.03013125 + 0.0j,
                    0.01830555 + 0.0j,
                    0.01054457 + 0.0j,
                    0.00576247 + 0.0j,
                    0.00298897 + 0.0j,
                    0.00147207 + 0.0j,
                    0.00068859 + 0.0j,
                ],
                [
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.0j,
                    0.0 + 0.19227376j,
                    0.0 + 0.19614127j,
                    0.0 + 0.18249648j,
                    0.0 + 0.15756914j,
                    0.0 + 0.12732579j,
                    0.0 + 0.09675837j,
                    0.0 + 0.06935758j,
                    0.0 + 0.04698953j,
                    0.0 + 0.03013125j,
                    0.0 + 0.01830555j,
                    0.0 + 0.01054457j,
                    0.0 + 0.00576247j,
                    0.0 + 0.00298897j,
                    0.0 + 0.00147207j,
                    0.0 + 0.00068859j,
                ],
            ]
        )

        np.testing.assert_allclose(blm, blm_ref, atol=1e-7)

    def test_blm_gauss_consistency_with_gauss_beam(self):
        """Test that blm_gauss is consistent with gauss_beam.
        
        This test verifies that the blm_gauss function uses the same l(l+1) 
        formula as gauss_beam, as specified in Challinor et al. 2000 
        (astro-ph/0008228).
        """
        fwhm = np.radians(10.0 / 60.0)  # 10 arcmin in radians
        lmax = 128
        
        # Get the beam window function from gauss_beam
        beam_window = hp.gauss_beam(fwhm, lmax=lmax, pol=False)
        
        # Get the beam a_lm from blm_gauss (temperature only)
        blm = hp.blm_gauss(fwhm, lmax=lmax, pol=False)
        
        # Extract the m=0 coefficients from blm and compute the corresponding
        # beam window function. For m=0, the relationship is:
        # B_l = sqrt(4π/(2l+1)) * a_{l0}
        # where a_{l0} is the spherical harmonic coefficient
        beam_from_blm = np.zeros(lmax + 1)
        for l in range(lmax + 1):
            idx = hp.Alm.getidx(lmax, l, 0)
            beam_from_blm[l] = np.sqrt(4.0 * np.pi / (2 * l + 1)) * blm[0, idx].real
        
        # They should be identical (within numerical precision)
        np.testing.assert_allclose(beam_window, beam_from_blm, rtol=1e-10, atol=1e-15,
                                   err_msg="blm_gauss should be consistent with gauss_beam")



@pytest.mark.parametrize(
    "lmax, mmax, lmax_out, mmax_out", [(5, 5, 10, 10), (5, 5, 3, 3), (8, 5, 7, 6)]
)
def test_resize_alm(lmax, mmax, lmax_out, mmax_out):
    alm = np.random.uniform(size=hp.Alm.getsize(lmax, mmax)).astype(np.complex128)
    alm_out = hp.resize_alm(alm, lmax, mmax, lmax_out, mmax_out)
    for m in range(0, mmax + 1):
        for l in range(m, lmax + 1):
            idx1 = hp.Alm.getidx(lmax, l, m)
            if l <= lmax_out and m <= mmax_out:
                idx2 = hp.Alm.getidx(lmax_out, l, m)
                assert alm[idx1] == alm_out[idx2]
    for m in range(0, mmax_out + 1):
        for l in range(m, lmax_out + 1):
            idx2 = hp.Alm.getidx(lmax_out, l, m)
            if l <= lmax and m <= mmax:
                idx1 = hp.Alm.getidx(lmax, l, m)
                assert alm[idx1] == alm_out[idx2]
            else:
                assert alm_out[idx2] == 0
    alm_out2 = hp.resize_alm([alm, 2 * alm], lmax, mmax, lmax_out, mmax_out)
    np.testing.assert_allclose(alm_out, alm_out2[0])
    np.testing.assert_allclose(2 * alm_out, alm_out2[1])


def test_synfast_lmax_with_none():
    """Test that synfast defaults to correct lmax when one C_ell is None.
    
    This is a regression test for the bug where lmax defaulted to 3 
    (the number of array elements) instead of 3*nside-1 when one of the 
    power spectra was set to None.
    """
    # Create power spectra arrays
    lmax_cls = 10000
    c_ee = np.linspace(0, 3e-6, lmax_cls)
    c_ne = np.linspace(0, 1e-6, lmax_cls)
    c_nn = np.linspace(0, 3e-5, lmax_cls)
    
    # Test with None as last element (original bug report case)
    c_ell = [c_nn, c_ne, c_ee, None]
    nside = 256
    expected_lmax = 3 * nside - 1
    
    # Set seed for reproducibility
    np.random.seed(42)
    maps1 = hp.sphtfunc.synfast(c_ell, nside, lmax=expected_lmax, verbose=False)
    
    # Reset seed to get same random numbers
    np.random.seed(42)
    maps2 = hp.sphtfunc.synfast(c_ell, nside, verbose=False)
    
    # Both should produce the same maps since lmax should default correctly
    np.testing.assert_array_equal(maps1, maps2, 
        err_msg="synfast should default to lmax=3*nside-1 when C_ell contains None")
    
    # Also verify that the maps are not degenerate (would happen if lmax=3)
    # With proper lmax, maps should have meaningful structure
    assert maps1.shape == (3, 12*nside**2), "Output should have correct shape"
    
    # Test with None in different positions
    c_ell_first_none = [None, c_ne, c_ee, c_nn]
    np.random.seed(42)
    maps_first_none = hp.sphtfunc.synfast(c_ell_first_none, nside, verbose=False)
    assert maps_first_none.shape == (3, 12*nside**2), "Should work with None as first element"
    
    # Test with zeros array vs None should give similar structure (not identical due to randomness)
    c_ell_zeros = [c_nn, c_ne, c_ee, np.zeros(lmax_cls)]
    np.random.seed(42)
    maps_zeros = hp.sphtfunc.synfast(c_ell_zeros, nside, verbose=False)
    assert maps_zeros.shape == (3, 12*nside**2), "Should work with zeros array"


def test_synalm_truncated_cl_uses_zero_beyond_end():
    lmax = 16
    cl_storage = np.full(lmax + 1, 1e-5, dtype=np.float64)
    cl_storage[lmax] = 1e6
    cl_truncated = cl_storage[:-1]

    np.random.seed(42)
    alm_truncated = hp.synalm(cl_truncated, lmax=lmax)

    np.random.seed(42)
    alm_zero_padded = hp.synalm(np.concatenate((cl_truncated, [0.0])), lmax=lmax)

    np.testing.assert_allclose(alm_truncated, alm_zero_padded)


def test_alm2map_local_datapath_missing(tmp_path):
    rng = np.random.default_rng(seed=42)
    alm_size = 78
    nside = 4
    alm = rng.standard_normal(alm_size) + 1j * rng.standard_normal(alm_size)
    with pytest.raises(ValueError, match="Pixel window file not found"):
        hp.alm2map(alm, nside, pixwin=True, datapath=tmp_path)
