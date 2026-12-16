project('cfitsio', 'c')
inc = include_directories('.')

c_args = [
    '-D_LARGEFILE_SOURCE=1',
    '-D_FILE_OFFSET_BITS=64',
    '-DHAVE_FTRUNCATE=1',
    '-DHAVE_LONGLONG=1',
    '-Wno-implicit-function-declaration',
]

# HACK: fitsio2.h does not know wasm bytes order. Make fitsio2.h's own detection
# pick its "generic 32-bit little-endian PC" branch: BYTESWAPPED TRUE, LONGSIZE 32.
# __EMX__ is a macro that selects that branch and is not looked at by clang,
# musl or anything else in the Emscripten sysroot.
#
# TODO: remove this once we bring in the changes from
# https://github.com/heasarc/cfitsio/pull/204.
if host_machine.system() == 'emscripten'
    c_args += '-D__EMX__'
endif

# On Emscripten, it's better to link statically
static = host_machine.system() == 'emscripten'

meson.override_dependency(
    'cfitsio',
    declare_dependency(
        link_with: build_target(
            'cfitsio',
            'buffers.c',
            'cfileio.c',
            'checksum.c',
            'drvrfile.c',
            'drvrmem.c',
            'drvrnet.c',
            'drvrsmem.c',
            'editcol.c',
            'edithdu.c',
            'eval_l.c',
            'eval_y.c',
            'eval_f.c',
            'fitscore.c',
            'getcol.c',
            'getcolb.c',
            'getcold.c',
            'getcole.c',
            'getcoli.c',
            'getcolj.c',
            'getcolk.c',
            'getcoll.c',
            'getcols.c',
            'getcolsb.c',
            'getcoluk.c',
            'getcolui.c',
            'getcoluj.c',
            'getkey.c',
            'group.c',
            'grparser.c',
            'histo.c',
            'iraffits.c',
            'modkey.c',
            'putcol.c',
            'putcolb.c',
            'putcold.c',
            'putcole.c',
            'putcoli.c',
            'putcolj.c',
            'putcolk.c',
            'putcoluk.c',
            'putcoll.c',
            'putcols.c',
            'putcolsb.c',
            'putcolu.c',
            'putcolui.c',
            'putcoluj.c',
            'putkey.c',
            'region.c',
            'scalnull.c',
            'wcssub.c',
            'wcsutil.c',
            'imcompress.c',
            'quantize.c',
            'ricecomp.c',
            'pliocomp.c',
            'fits_hcompress.c',
            'fits_hdecompress.c',
            'simplerng.c',
            'zcompress.c',
            'zuncompress.c',
            'swapproc.c',
            c_args: c_args,
            dependencies: [
                meson.get_compiler('c').find_library('m'),
                dependency('zlib'),
            ],
            target_type: static ? 'static_library' : 'shared_library',
            install: not static,
        ),
        include_directories: inc,
    ),
)
