Unreleased
|

* Fixed ``query_disc`` with ``inclusive=True`` aborting the Python process when ``fact * nside`` is larger than 2**29: ``query_disc`` and ``query_polygon`` now raise a ``ValueError`` for such an oversampling factor (``query_polygon`` raised ``RuntimeError: Unknown exception``), and C++ errors from ``query_disc`` are translated into Python exceptions https://github.com/healpy/healpy/issues/1184
* Updated bundled ``cfitsio`` to 4.8.0, a security release https://github.com/HEASARC/cfitsio/releases/tag/cfitsio-4.8.0 https://github.com/healpy/healpy/pull/1182
* Fixed ``fit_dipole``, ``remove_dipole``, ``fit_monopole`` and ``remove_monopole`` dropping the final 12 pixels of the map for odd (non-power-of-two) ``nside`` larger than 128: the last partial bunch is now included in both the fit and the subtraction https://github.com/healpy/healpy/pull/1173
* Dev: Mark the tests that download pixel-window functions or pixel weights with the standard ``remote_data`` marker, so that a plain ``pytest test/`` run is offline-friendly; CI passes ``--remote-data`` so coverage is unchanged https://github.com/healpy/healpy/pull/1177
* Docs: added a machine readable ``CITATION.cff``, which records the concept DOI ``10.5281/zenodo.2605425`` and the JOSS and HEALPix papers, pointed the README acknowledgements and the documentation citing section at it, and removed the legacy plain text ``CITATION`` file, which duplicated the acknowledgement statement in the README and the paper records in ``CITATION.cff``. The new ``Citation metadata`` workflow validates it against the CFF schema on pull requests and on every tag https://github.com/healpy/healpy/pull/1168
* Dev: Removed the unmaintained root ``Dockerfile``, which still used end-of-life Python 3.7, and the orphaned ``requirements.txt`` that only the Dockerfile used https://github.com/healpy/healpy/pull/1155
* Fixed ``ud_grade`` scaling the ``UNSEEN`` sentinel value when upgrading a map with a non-zero ``power``: pixels marked as ``UNSEEN`` now stay ``UNSEEN`` in the output instead of being multiplied by ``(nside_out/nside_in)**power``, so missing pixels remain recognized by ``mask_bad`` https://github.com/healpy/healpy/issues/1142
* Fixed ``projplot``, ``projscatter`` and ``projtext`` silently doing nothing on figures created by ``projview``: they now draw on the matplotlib axes created by ``projview``, interpreting input coordinates in the frame of the displayed map (the ``rot``/``coord`` transformation of the view is applied automatically), and warn instead of silently returning ``None`` when the current axes is not a healpy map https://github.com/healpy/healpy/issues/1132
* ``newprojplot`` now applies the ``rot``/``coord`` transformation of the ``projview`` figure automatically, wraps longitudes into [-180, 180) degrees and splits paths at the 180 deg meridian so they do not draw spurious lines across the map
* Fixed writing full-sky RING maps whose pixel count is greater than 1024 and is not divisible by 1024.
* Fixed ``projview`` with ``projection_type='lambert'`` displaying the sky upside-down: the temporary vertical flip of the map introduced for #869 is not needed, matplotlib's Lambert axes already renders latitude increasing upwards https://github.com/healpy/healpy/issues/1132
* Fixed ``write_map`` with ``partial=True`` failing for maps whose largest valid pixel is below 128, and silently corrupting pixel indices above 32767, which were stored as negative numbers and read back at the wrong locations: the PIXEL column now uses the smallest FITS integer type (``I``, ``J`` or ``K``) that holds the largest observed pixel https://github.com/healpy/healpy/issues/416
* Added a new ``datapath`` parameter to ``alm2map`` which exposes the pixwin ``datapath`` functionality, thus allowing the use of a local copy of ``healpy-data`` https://github.com/healpy/healpy/pull/1128
* Declare support for Python 3.15 in packaging, tests, and wheels
* Fixed ``harmonic_ud_grade`` ignoring its ``datapath`` argument when reading the pixel-window functions (``pixwin=True``, the default): ``datapath`` is now threaded through to ``pixwin``, so ``harmonic_ud_grade`` works on systems without internet access https://github.com/healpy/healpy/issues/1133
* **BREAKING**: All macOS wheels require macOS 15 or later. https://github.com/healpy/healpy/pull/1129, https://github.com/healpy/healpy/pull/1149
* Docs: fixed ``pixwin`` ``datapath`` docstring, which incorrectly claimed a download fallback when ``datapath`` is given: the file must exist at ``datapath`` or a ``ValueError`` is raised; download and caching via astropy only happens when ``datapath`` is ``None``. Also fixed ``test_pixwin_local_datapath``, which always skipped because it downloaded the pixel window file without setting healpy's ``DATAURL``, and added a test asserting the ``ValueError`` for a missing file at ``datapath`` https://github.com/healpy/healpy/issues/1138
* **BREAKING**: Drop support for Python 3.10, which is past end-of-life. https://github.com/healpy/healpy/pull/1151
* Wheels are now built for Windows. https://github.com/healpy/healpy/pull/1156
* Wheels are now built against the `Python limited API <https://docs.python.org/3/c-api/stable.html>`_, and should be forward compatible with future versions of Python. https://github.com/healpy/healpy/pull/1147

Release 1.20.1 3 Oct 2026

* Dev: Centralize the test data directory in a ``DATAPATH`` constant (`test/helpers.py`), replacing repeated ``os.path.dirname(os.path.realpath(__file__))`` boilerplate in the test suite https://github.com/healpy/healpy/issues/504
* Fixed ``rotate_alm`` in-place update when the input is ``complex128`` but not C-contiguous: copy rotated coefficients back if ``np.ascontiguousarray`` made a copy https://github.com/healpy/healpy/issues/702
* Fixed ``lonlat2thetaphi(..., latauto=True)`` modifying caller-owned coordinate arrays and rejecting read-only arrays. Latitude folding now reuses the newly allocated result buffers instead of making full-size input copies. https://github.com/healpy/healpy/pull/1123
* Added ``column_units`` argument to ``write_cl`` to store units in the FITS ``TUNITn`` keywords, as a single string applied to all columns or per-column list. ``write_cl`` now also raises a ``ValueError`` when the number of ``column_names`` does not match the number of ``cl`` arrays (previously, with a 1-D ``cl``, extra names were silently ignored) https://github.com/healpy/healpy/pull/828
* **Note**: this is the last release providing macOS 14 arm64 wheels (``macosx_14_0_arm64``). GitHub retires its macOS 14 hosted runner on 2 Nov 2026 and the Homebrew OpenMP runtime used to build wheels now requires macOS 15, so from the next release arm64 wheels target macOS 15 (see https://github.com/healpy/healpy/issues/1130 and https://github.com/healpy/healpy/pull/1129). macOS x86_64 wheels continue to support macOS 13.6+.

Release 1.20.0 22 Jul 2026

* Fixed ``test_rotate_alm2``: the ``a_lm`` initialization now includes the ``m == ell`` diagonal, matching the Fortran reference (the test previously compared the reference to itself) https://github.com/healpy/healpy/pull/1118
* **Performance**: Optimized ``almxfl`` for better cache locality by swapping the loop order (m outer, l inner), giving a ~2-3x speedup for large datasets https://github.com/healpy/healpy/issues/964
* Docs: comprehensive documentation fixes — consistent HEALPix/healpy capitalization, corrected default values, missing parameter docs, broken RST formatting, dead Google Code URLs replaced with GitHub, typos, and grammar https://github.com/healpy/healpy/pull/1113
* CI: Added test workflow (`.github/workflows/tests.yml`) running the full test suite on Python 3.10–3.13 with ccache, plus an astropy pre-release job https://github.com/healpy/healpy/pull/1109
* Fix off-by-one in ``synalm`` Cℓ boundary check that caused out-of-bounds reads when ``l == len(cl)`` https://github.com/healpy/healpy/pull/1108
* Fix scalar boolean array indexing in ``projector.py`` projection functions (``mollview``, ``gnomview``, ``azeqview``) that caused corrupted masked output and ``"must not happen"`` assertion errors with NumPy 2.2.x + Python 3.14 https://github.com/healpy/healpy/pull/1112
* **BREAKING**: Bump minimum NumPy version to 2.0.0 and compile extensions against the NumPy 2.0 ABI. The last stable release supporting NumPy 1.x is 1.19.0. https://github.com/healpy/healpy/pull/1106

Release 1.20.0b1 29 May 2026

* Added ``harmonic_ud_grade`` to change map NSIDE via spherical-harmonic transforms, providing an artifact-resistant alternative to pixel-space ``ud_grade`` for diffuse signals. The new API supports pixel-window and beam transfer corrections, direct :math:`a_{\\ell m}` input, API cross-links from ``ud_grade``, and a tutorial notebook comparing downgrade workflows https://github.com/healpy/healpy/pull/1081
* Added `return_ranges` parameter to `query_disc`, `query_polygon`, and `query_strip` functions to return pixel ranges instead of individual pixel indices, reducing memory usage from O(N) to O(√N) for large queries https://github.com/healpy/healpy/pull/1077
* CI: build Linux wheels with manylinux_2_28 for x86_64/aarch64 to avoid SciPy source builds failing on missing OpenBLAS https://github.com/healpy/healpy/pull/1075
* Docs: clarify pkg-config fallback guidance and remove pykg-config reference https://github.com/healpy/healpy/pull/1074
* Fix `uv pip install -e .` editable builds by recomputing pkg-config environment paths in `setup.py`, and add CI coverage for the uv editable install path https://github.com/healpy/healpy/pull/1085
* Fix `mollview`/`projview` handling of matplotlib colormap objects so `badcolor` and `bgcolor` are applied consistently, and ensure `projview` masks `UNSEEN` pixels correctly https://github.com/healpy/healpy/issues/1084

Release 1.19.0 1 Dec 2025

* Fixed Lambert projection displaying lower half of sky incorrectly in `projview` https://github.com/healpy/healpy/issues/869
* Pin Sphinx < 9 for docs to avoid numpydoc autodoc crashes on Read the Docs https://github.com/healpy/healpy/pull/1067
* Fixed DPI and font size issues in visufunc and newvisufunc: replaced hard-coded font sizes with relative values ('large', 'medium') that scale with DPI, and added DPI parameter support to projview function https://github.com/healpy/healpy/pull/1058
* **BREAKING**: Fixed `blm_gauss()` to use `l(l+1)` formula consistent with `gauss_beam()` and Challinor et al. 2000 (astro-ph/0008228). Previously used `l²` formula from LevelS Beam package. This affects the computed spherical harmonic coefficients for Gaussian beams.
* Fixed `projscatter`, `projplot`, and `projtext` to only draw on current axes instead of all subplots https://github.com/healpy/healpy/issues/637
* Added half-sky plotting support for Lambert projection via `latra` parameter in `projview` https://github.com/healpy/healpy/pull/1048
* added support for automatically adjusting latitudes within [-90, 90] range in ang2pix https://github.com/healpy/healpy/pull/1026
* Implemented NESTED support in query_strip https://github.com/healpy/healpy/pull/1025
* Declare support for Python 3.14 in packaging and wheels
* Add support for arbitrary columns and extra_header to write_cl https://github.com/healpy/healpy/pull/1038
* Allow ignoring small mask holes in `dist2holes` via pixel- and area-based thresholds https://github.com/healpy/healpy/pull/1008
* `pixwin` now loads pixel window functions from a local datapath or downloads and caches them using astropy, similar to pixel weights. Added tests for both local and remote data access. https://github.com/healpy/healpy/pull/1005
* Updated CFITSIO to 4.6.3 https://github.com/healpy/healpy/pull/1042
* Fix TypeError in `alm2map` and `alm2map_der1` when using complex64 input arrays https://github.com/healpy/healpy/issues/827
* CI: use Matplotlib's bundled freetype when testing Linux wheels so musllinux Python 3.14 jobs no longer need external downloads https://github.com/healpy/healpy/pull/1061

Release 1.18.1 26 Mar 2025

* Updated CFITSIO to 4.6.2 https://github.com/healpy/healpy/pull/1000
* Fix for `map2alm_lsq` shape error with Scipy 1.15 https://github.com/healpy/healpy/pull/991
* Fix overflow for `map2alm_lsq` with Nside 8192 https://github.com/healpy/healpy/pull/976
* Improvements to `projview` https://github.com/healpy/healpy/pull/984

Release 1.18.0 2 Nov 2024

* Update C++ sources to 3.83 https://github.com/healpy/healpy/pull/973
* Drop support for Python 3.9 https://github.com/healpy/healpy/pull/967
* Added `lonlat` parameter to `newprojplot` https://github.com/healpy/healpy/pull/963
* Fix `query_disc` missing pixels near poles, fixed in C++ https://github.com/healpy/healpy/issues/968
* Warn users about `ud_grade` effect on spectra in docstring https://github.com/healpy/healpy/pull/960
* Update CFITSIO to 4.5.0 and ensure we build it as shared lib https://github.com/healpy/healpy/pull/942

Release 1.17.3 15 July 2024

* Rename `trapz` function to support latest `scipy` version https://github.com/healpy/healpy/pull/953

Release 1.17.1 25 May 2024

Just fixing an issue in the PyPI publish action

Release 1.17.0 22 May 2024

The most important modification is that now `scipy` and `matplotlib` are optional dependencies,
install them with `pip install healpy[all]`.
Also includes a lot of packaging fixes, see below.

* Optional dependencies by @swyatt7 in https://github.com/healpy/healpy/pull/910
* Fix errors with Matplotlib 3.9 by @QuLogic in https://github.com/healpy/healpy/pull/944
* [doc] pull docstrings from dist2holes and hotspots cython functions by @zonca in https://github.com/healpy/healpy/pull/920
* Improve docs of read_alm by @zonca in https://github.com/healpy/healpy/pull/930
* update C++ sources to SVN commit 1238 by @zonca in https://github.com/healpy/healpy/pull/917
* update healpix sources to r1239 by @zonca in https://github.com/healpy/healpy/pull/941
* Use alice3 from libhealpix_cxx by @lpsinger in https://github.com/healpy/healpy/pull/939
* Fix pytest-cython errors by requiring pytest<8 by @lpsinger in https://github.com/healpy/healpy/pull/913

Packaging fixes:

* Exclude C, C++, and Cython sources from wheels by @lpsinger in https://github.com/healpy/healpy/pull/915
* Remove deleted file from MANIFEST.in by @lpsinger in https://github.com/healpy/healpy/pull/940
* Update build-system.requires settings by @lpsinger in https://github.com/healpy/healpy/pull/934
* Remove unused imports by @lpsinger in https://github.com/healpy/healpy/pull/918
* Unpin pytest by @lpsinger in https://github.com/healpy/healpy/pull/932
* Update bundled cfitsio to 4.3.1, use official GH mirror by @lpsinger in https://github.com/healpy/healpy/pull/908
* Guide devs toward `pip install -e`, not `python setup.py` by @lpsinger in https://github.com/healpy/healpy/pull/926
* Build wheels for macOS arm64 by @lpsinger in https://github.com/healpy/healpy/pull/896
* Move cibuildwheel conf to pyproject.toml, fix OpenMP for macOS by @lpsinger in https://github.com/healpy/healpy/pull/898
* Remove wheel from build-system requires by @lpsinger in https://github.com/healpy/healpy/pull/901
* Move packages, package data, and scripts to pyproject.toml by @lpsinger in https://github.com/healpy/healpy/pull/902
* Remove obsolete files from MANIFEST.in by @lpsinger in https://github.com/healpy/healpy/pull/903
* Shrink wheels by building dependencies as shared libraries by @lpsinger in https://github.com/healpy/healpy/pull/905
* Shrink wheels by not linking against libcurl by @lpsinger in https://github.com/healpy/healpy/pull/906
* Move vendored sources to cextern directory by @lpsinger in https://github.com/healpy/healpy/pull/923
* Declare support for Python 3.12 in classifiers by @lpsinger in https://github.com/healpy/healpy/pull/935
* Build against Numpy>=2.0.0rc1 by @lpsinger in https://github.com/healpy/healpy/pull/933
* Exclude tests from installation by @lpsinger in https://github.com/healpy/healpy/pull/921

Release 1.16.6 3 October 2023

* Release to generate packages for Python 3.12 https://github.com/healpy/healpy/issues/890

Release 1.16.5 16 August 2023

* Fixed more packaging issues https://github.com/healpy/healpy/issues/870

Release 1.16.4 11 August 2023

* Updated HEALPix C++ to fix compilation issue, no actual changes to the library https://github.com/healpy/healpy/pull/875
* Fix support for latest Cython https://github.com/healpy/healpy/pull/862
* Minor changes to packaging and actions https://github.com/healpy/healpy/pull/872 https://github.com/healpy/healpy/pull/865 https://github.com/healpy/healpy/pull/864 https://github.com/healpy/healpy/pull/863

Release 1.16.3 4 July 2023

* Drop support for Python 3.7 https://github.com/healpy/healpy/pull/821
* Added wheels for `aarch64` under emulation in Github Actions https://github.com/healpy/healpy/pull/819
* Allow pixelfunc.get_interp_val to operate on multiple maps https://github.com/healpy/healpy/pull/816
* Add `healpy`-specific `HealpyDeprecationWarning` instead of using `astropy`'s https://github.com/healpy/healpy/pull/822
* Bugfix in `Rotator` in `rmul` https://github.com/healpy/healpy/pull/810

Release 1.16.2 26 October 2022

* Add `resize_alm` function to change a Alm array to a different ell max https://github.com/healpy/healpy/pull/803
* Build wheels for Python 3.11 https://github.com/healpy/healpy/pull/793
* Instructions on how to build an optimized package for healpy https://github.com/healpy/healpy/pull/779

Release 1.16.1 22 July 2022, included in HEALPix 3.8.2

* Updated CFITSIO included in `healpy` to 4.1.0, necessary for compatibility with Apple ARM chips https://github.com/healpy/healpy/pull/776

Release 1.16.0 17 July 2022

* Update HEALPix C++ sources to revision 1206 (just maintenance commits) https://github.com/healpy/healpy/pull/772
* Do not normalize binary arrays https://github.com/healpy/healpy/pull/767
* Fix unncessary log warning message in plots https://github.com/healpy/healpy/pull/763
* Fixed double application of `margins` in visualization functions when using subplot syntax and implemented `margins` parameter for `mollview`, `orthview`, and `azeqview` when subplot syntax is not used https://github.com/healpy/healpy/pull/757
* Fixed `reuse_axes=True` for `cartview` and `gnomview` https://github.com/healpy/healpy/pull/755
* New features in `projview`: subplots, remove monopole-dipole, labels, tickmarks, graticule, Planck and WMAP colormaps https://github.com/healpy/healpy/pull/752
* Fixed the CFITSIO version mismatch warning https://github.com/healpy/healpy/pull/764
* Added colorbar ticks and normalization https://github.com/healpy/healpy/pull/751
* New `map2alm_lsq` function to iteratively estimate Alm from a map and assess residual error https://github.com/healpy/healpy/pull/734

Release 1.15.2 24 January 2022, included in HEALPix 3.8.1

* Fix the ABI version signature of the C++ sources https://github.com/healpy/healpy/pull/746

Release 1.15.1 20 January 2022

* new function `hp.blm_gauss` to generate alm of a gaussian beam https://github.com/healpy/healpy/pull/735
* implement rotation in the graticule of projview https://github.com/healpy/healpy/pull/732
* explain how to create a local datapath for pixel weights https://github.com/healpy/healpy/pull/720
* improvement on `is_seq` to avoid `synalm` breaking on JAX input arrays, added unit tests https://github.com/healpy/healpy/pull/716
* upgraded HEALPix C++ sources to HEALPix 3.8.1, fixing incompatibility with CFITSIO 4 https://github.com/healpy/healpy/pull/727 and https://github.com/healpy/healpy/pull/743

Release 1.15.0 22 June 2021, included in HEALPix 3.8.0

* `write_map` keeps dtype of input map array instead of float32 https://github.com/healpy/healpy/pull/688
* `read_map` keeps dtype of FITS file instead of upcasting to float64 https://github.com/healpy/healpy/pull/688
* `write_cl` uses dtype of input cl instead of float64 https://github.com/healpy/healpy/pull/688
* Changed all warnings to using the `logging` module, deprecated all `verbose` keywords https://github.com/healpy/healpy/pull/693
* Experimental `projview` function to plot maps using projections from `matplotlib` https://github.com/healpy/healpy/pull/695
* Flip sign for spin-0 `alm2map_spin` and `map2alm_spin` https://github.com/healpy/healpy/issues/707
* Support transparency in plotting with the `alpha` parameter https://github.com/healpy/healpy/pull/696
* Removed the note that we will change order of cl in `synfast` and `synalm`, we will leave `new=False` default https://github.com/healpy/healpy/pull/687
* Added convenice functions `order2npix` and `npix2order` https://github.com/healpy/healpy/pull/685
* Support nested maps `hp.smoothing` https://github.com/healpy/healpy/pull/678
* Improvements of the build system https://github.com/healpy/healpy/pull/660 https://github.com/healpy/healpy/pull/661
* Automatically build wheels for Linux/MacOS on Github actions https://github.com/healpy/healpy/pull/656
* Drop support for Python 2.7-3.5 https://github.com/healpy/healpy/pull/658
* Allow OBJECT FITS header not to be a string https://github.com/healpy/healpy/pull/665
* Fixed indexing issue in `bl2beam` https://github.com/healpy/healpy/pull/667
* Fixed `map2alm_spin` bug for masked input https://github.com/healpy/healpy/pull/651
* Minor bugfixes: Accept None for cls in `synalm` https://github.com/healpy/healpy/pull/711, Get nside from length of array in `read_map` https://github.com/healpy/healpy/pull/710, Fix spin 0 transforms in `alm2map_spin` https://github.com/healpy/healpy/pull/708, Raise exception for `rotate_alm` with `complex64` inputs https://github.com/healpy/healpy/pull/704, Replace deprecated numpy aliases https://github.com/healpy/healpy/pull/698

Release 1.14.0 22 July 2020, included in HEALPix 3.70, Last release with Python 2 support

* Fixed FITS files that were left open https://github.com/healpy/healpy/pull/631
* Line Integral Convolution plots to plot polarization https://github.com/healpy/healpy/pull/617
* reworked verbose, see `hp.disable_warnings` https://github.com/healpy/healpy/pull/630
* increased precision in coordinate transforms https://github.com/healpy/healpy/pull/633
* colormaps now are not overwritten by plotting functions https://github.com/healpy/healpy/pull/627
* fix propagation on `mmax` in smoothing https://github.com/healpy/healpy/pull/612
* updated HEALPix C++ to 3.70 https://github.com/healpy/healpy/pull/632
* Updated to cfitsio 3.48 (used only if missing) https://github.com/healpy/healpy/pull/597
* Local datapath for pixel weights https://github.com/healpy/healpy/pull/611
* Support pixel weights for NSIDE 8192 https://github.com/healpy/healpy/pull/595
* Minor bugfixes https://github.com/healpy/healpy/pull/626, https://github.com/healpy/healpy/pull/624, https://github.com/healpy/healpy/pull/618, https://github.com/healpy/healpy/pull/614

Release 1.13.0 3 Dec 2019, included in HEALPix 3.60

* updated HEALPix C++ to 3.60 https://github.com/healpy/healpy/pull/589
* different handling of default dtype in `read_cl`, `write_cl` and `read_map` https://github.com/healpy/healpy/pull/586
* implemented `dist2holes`, distance from pixel center to closest invalid pixel https://github.com/healpy/healpy/pull/581
* allow not-power-of-2 NSIDE for RING https://github.com/healpy/healpy/pull/584

Release 1.12.10 9 Sep 2019

* fix overflow in nside2npix at NSIDE8192 https://github.com/healpy/healpy/pull/573
* option to set UNSEEN color in plots https://github.com/healpy/healpy/pull/551
* option to rotate alms in place https://github.com/healpy/healpy/pull/555
* option to keep the FITS dtype in `read_map` https://github.com/healpy/healpy/pull/554
* fix compatibility with matplotlib 3 https://github.com/healpy/healpy/pull/563 and https://github.com/healpy/healpy/pull/566

Release 1.12.9 21 Mar 2019, related to the `healpy` JOSS paper

* `lmax` support in `hp.pixwin` https://github.com/healpy/healpy/pull/544
* `use_pixel_weights` support in `hp.smoothing` https://github.com/healpy/healpy/pull/545
* improved test coverage https://github.com/healpy/healpy/pull/541
* tutorial as a Jupyter Notebook https://github.com/healpy/healpy/blob/master/doc/healpy_tutorial.ipynb

Release 1.12.8 7 Dec 2018, included in HEALPix 3.5.0

* Update HEALPix C++ to latest 3.5.0 commits

Release 1.12.7 6 Dec 2018

* Rebuild of broken release 1.12.6, it was built with Cython 0.26 instead of a newer version needed for Python 3.7 support

Release 1.12.6 5 Dec 2018

* Broken release due to a packaging issue
* Important bugfix that affected only 1.12.5, synfast had a fixed seed https://github.com/healpy/healpy/pull/510
* Updated HEALPix C++ to 3.5.0, dynamic AVX support https://github.com/healpy/healpy/pull/514

Release 1.12.5 13 Nov 2018

* Explicitely set Numpy version requirement to = 1.13 https://github.com/healpy/healpy/pull/506
* Implemented `hp.Rotator.rotate_map_alms` and `hp.Rotator.rotate_map_pixel` to rotate maps in spherical harmonics and pixel domain https://github.com/healpy/healpy/pull/489

Release 1.12.4, 25 Ago 2018

* Support for Python 3.7 on PyPi
* Update minimum `healpix-cxx` version required https://github.com/healpy/healpy/pull/478

Release 1.12.3, 30 Giu 2018

* No changes, just fixed Unicode Error on README.rst

Release 1.12.2, 29 Giu 2018

* No changes, just fixed upload issue to PyPI

Release 1.12.1, 29 Giu 2018

* Fixed bug in polarization rotation in `hp.Rotator.rotate_map` https://github.com/healpy/healpy/pull/459
* Fixed packaging issue: Add six to `setup_requires` https://github.com/healpy/healpy/pull/457

Release 1.12.0, 12 Giu 2018

* New `hp.Rotator.rotate_map` function to change reference frame of a full map https://github.com/healpy/healpy/pull/450
* Implementation of pixel weights for map2alm that makes transform exact https://github.com/healpy/healpy/pull/442
* Change default output FITS column names to agree with other HEALPix packages https://github.com/healpy/healpy/pull/446
* Reformatted the Python code with black, this made a huge changeset  https://github.com/healpy/healpy/pull/454

Release 1.11.0, 8 Aug 2017

* Remove NSIDE restriction to be a power of 2 for RING https://github.com/healpy/healpy/pull/377
* Implement Coordsys2euler zyz https://github.com/healpy/healpy/pull/399
* Return multiple maps as a single 2D array instead of a tuple of 1D arrays https://github.com/healpy/healpy/pull/400
* Support for galactic cut in anafast and map2alm https://github.com/healpy/healpy/pull/406
* Change in write_map default behavior: https://github.com/healpy/healpy/pull/379 and https://github.com/healpy/healpy/pull/386

Release 1.10.1, 8 Nov 2016

* Removed support for Python 2.6
* Implemented Lambert azimuthal equal-area projection https://github.com/healpy/healpy/pull/354
* Bugfix: write multiple alms https://github.com/healpy/healpy/pull/342
* Depend on `astropy` instead of `pyfits` https://github.com/healpy/healpy/pull/337

Release 1.9.1, 17 Nov 2015, Last version to support Python 2.6

* Remove C++ 11 features https://github.com/healpy/healpy/pull/297
* Streamlined setup.py https://github.com/healpy/healpy/pull/298
* Plotting fixes for Python 3 https://github.com/healpy/healpy/pull/303, https://github.com/healpy/healpy/pull/304
* Numpy 1.10 fix https://github.com/healpy/healpy/pull/305

Release 1.9.0, 17 Sep 2015

* updated healpix CXX to 786 (trunk) https://github.com/healpy/healpy/pull/280
* drop support for Python 2.6 https://github.com/healpy/healpy/pull/268
* option to read all fields with `read_map` https://github.com/healpy/healpy/pull/258
* `write_map` and `read_map` support for partial sky maps https://github.com/healpy/healpy/pull/254
* Allow `read_map` to also take an HDUList or HDU instance https://github.com/healpy/healpy/issues/249

Release 1.8.6, 23 Apr 2015

* Renamed `get_neighbours` to `get_interp_weights` https://github.com/healpy/healpy/issues/240
* Updated HEALPix C++ to fix bug in `query_disc` https://github.com/healpy/healpy/issues/229

Release 1.8.4, 16 Jan 2015

* Fixed another permission issue on install-sh

Release 1.8.3, 16 Jan 2015

* Fix permission issue in the release tarball https://github.com/healpy/healpy/issues/220

Release 1.8.2, 13 Jan 2015

* Several fixes in the build process
* Support for `astropy.fits` https://github.com/healpy/healpy/pull/213

Release 1.8.1, 22 Jun 2014 

* Added `common.pxd` to source tarball
* Check that nside is less than 2^30 https://github.com/healpy/healpy/pull/193

Release 1.8.0, 21 Jun 2014 

* Python 3 support https://github.com/healpy/healpy/pull/186
* Fixed bug in `get_interpol_ring`: https://github.com/healpy/healpy/pull/189
* Performance improvements in `_query_disc.pyx`: https://github.com/healpy/healpy/pull/184

Release 1.7.4, 26 Feb 2014 

* Fix bug for MAC OS X build https://github.com/healpy/healpy/pull/159

Release 1.7.3, 28 Jan 2014 

* Minor cleanup for submitting debian package

Release 1.7.2, 27 Jan 2014 

* now package does not require autotools, fixes #155

Release 1.7.1, 23 Jan 2014 

* bugfix for Anaconda/Canopy on MAC OSX #152, #153
* fixed packaging issue #154

Release 1.7.0, 14 Jan 2014 

* rewritten spherical harmonics unit tests, now it uses low res maps included in the repository
* fix in HEALPix C++ build flags allows easier install on MAC-OSX and other python environments (e.g. anaconda)
* orthview: orthografic projection
* fixed bug in monopole removal in anafast

Release 1.6.3, 26 Aug 2013:

* updated C++ sources to 3.11
* verbose=True default for most functions

Release 1.6.2, 11 Jun 2013:

* ez_setup, switch from distribute to the new setuptools

Release 1.6.0, 15th March 2013:

* support for NSIDE8192, this broke compatibility with 32bit systems
* using the new autotools based build system of healpix_cxx
* pkg-config based install for cfitsio and healpix_cxx
* common definition file for cython modules
* test build script
* new matplotlib based mollview in healpy.newvisufunc

Release 1.5.0, 16th January 2013:

* Healpix C++ sources and cython compiled files removed from the repository,
they are however added for the release tarballs
* Added back support for CFITSIO_EXT_INC and CFITSIO_EXT_LIB, but with
same definition of HealPix
* gauss_beam: gaussian beam transfer function

Release 1.4.1, 5th November 2012:

* Removed support for CFITSIO_EXT_INC and CFITSIO_EXT_LIB
* Support for linking with libcfitsio.so or libcfitsio.dyn

Release 1.4, 4th September 2012:

* Support for building using an external HealPix library, by Leo Singer
* fixes on masked array maps

Release 1.3, 21th August 2012:

* all functions covered with unit testing or doctests
* rewrote setup.py using distutils, by Leo Singer
* all functions accept and return masked arrays created with `hp.ma`
* `read_cl` and `write_cl` support polarization
* matplotlib imported only after first plotting function is called
