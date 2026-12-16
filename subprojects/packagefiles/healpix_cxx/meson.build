project(
    'healpix_cxx',
    'cpp',
    version: '3.83.0',
    default_options: ['cpp_std=c++11'],
)
inc = include_directories('cxxsupport', 'Healpix_cxx')

# On Emscripten, it's better to link statically
static = host_machine.system() == 'emscripten'

meson.override_dependency(
    'healpix_cxx',
    declare_dependency(
        link_with: build_target(
            'healpix_cxx',
            'cxxsupport/announce.cc',
            'cxxsupport/error_handling.cc',
            'cxxsupport/fitshandle.cc',
            'cxxsupport/geom_utils.cc',
            'cxxsupport/ls_image.cc',
            'cxxsupport/paramfile.cc',
            'cxxsupport/pointing.cc',
            'cxxsupport/rotmatrix.cc',
            'cxxsupport/string_utils.cc',
            'cxxsupport/trafos.cc',
            'cxxsupport/walltimer.cc',
            'cxxsupport/wigner.cc',
            'Healpix_cxx/alice3.cc',
            'Healpix_cxx/alm_fitsio.cc',
            'Healpix_cxx/alm_healpix_tools.cc',
            'Healpix_cxx/alm_powspec_tools.cc',
            'Healpix_cxx/alm.cc',
            'Healpix_cxx/healpix_base.cc',
            'Healpix_cxx/healpix_data_io.cc',
            'Healpix_cxx/healpix_map_fitsio.cc',
            'Healpix_cxx/healpix_map.cc',
            'Healpix_cxx/healpix_tables.cc',
            'Healpix_cxx/mask_tools.cc',
            'Healpix_cxx/moc_fitsio.cc',
            'Healpix_cxx/moc_query.cc',
            'Healpix_cxx/powspec_fitsio.cc',
            'Healpix_cxx/powspec.cc',
            'Healpix_cxx/weight_utils.cc',
            include_directories: inc,
            dependencies: [
                dependency('cfitsio'),
                dependency('libsharp'),
                dependency('zlib'),
                dependency('openmp'),
            ],
            target_type: static ? 'static_library' : 'shared_library',
            install: not static,
        ),
        include_directories: inc,
    ),
)
