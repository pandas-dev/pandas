pxi = {}
foreach name : [
    'algos_common_helper',
    'algos_take_helper',
    'hashtable_class_helper',
    'hashtable_func_helper',
    'index_class_helper',
    'intervaltree',
    'khash_for_primitive_helper',
    'sparse_op_helper',
]
    pxi += {
        name: custom_target(
            name + '_pxi',
            output: name + '.pxi',
            input: name + '.pxi.in',
            command: [py, tempita, '@INPUT@', '-o', '@OUTDIR@'],
        ),
    }
endforeach
_khash_primitive_helper_dep = declare_dependency(
    sources: pxi['khash_for_primitive_helper'],
)

# Extra UBSan checks for the hand-written C/C++ sources. These cannot be turned
# on globally: Cython's generated code trips `function` on every cdef-class
# vtable dispatch and narrows integers freely, so the results would be pure
# noise. The targets below contain no Cython output, so they can be held to a
# stricter standard than the default `undefined` set.
strict_c_args = []
if get_option('strict_c_sanitize')
    strict_c_args = cc.get_supported_arguments(
        '-fsanitize=implicit-integer-truncation',
        '-fsanitize=implicit-integer-sign-change',
        '-fsanitize=local-bounds',
    )
endif

m_dep = cc.find_library('m', required: false)
fast_float = subproject('fast_float')
fast_float_dep = fast_float.get_variable('fast_float_dep')
dragonbox = subproject('dragonbox')
dragonbox_dep = dragonbox.get_variable('dragonbox_dep')
yyjson = subproject(
    'yyjson',
    default_options: [
        'default_library=static',
        'writer=disabled',
        'incr-reader=disabled',
        'utils=disabled',
        # disabling features leaves unused tables, which --werror rejects
        'werror=false',
    ],
)
yyjson_dep = yyjson.get_variable('yyjson_dep')

subdir('simd')

# Compile the CSV tokenizer once into a static library shared by every
# extension that needs it, rather than recompiling it per-extension. This
# also keeps simd_config_inc (needed only by tokenizer.cpp) off the include
# search path of unrelated extensions.
tokenizer_lib = static_library(
    'pandas_tokenizer',
    'src/parser/fast_float_wrappers.cpp',
    'src/parser/tokenizer.cpp',
    include_directories: [inc_pd, simd_config_inc],
    dependencies: [fast_float_dep, py.dependency()],
    c_args: strict_c_args,
    cpp_args: strict_c_args,
)

tokenizer_dep = declare_dependency(
    link_with: tokenizer_lib,
    include_directories: [inc_pd],
)

subdir('tslibs')

libs_sources = {
    # Dict of extension name -> dict of {sources, include_dirs, and deps}
    # numpy include dir is implicitly included
    'algos': {
        'sources': [
            'algos.pyx',
            pxi['algos_common_helper'],
            pxi['algos_take_helper'],
        ],
        'deps': [_khash_primitive_helper_dep, m_dep, moments_simd_dep],
    },
    'arrays': {'sources': ['arrays.pyx']},
    'groupby': {'sources': ['groupby.pyx'], 'deps': [m_dep]},
    'hashing': {'sources': ['hashing.pyx']},
    'hashtable': {
        'sources': [
            'hashtable.pyx',
            pxi['hashtable_class_helper'],
            pxi['hashtable_func_helper'],
        ],
        'deps': _khash_primitive_helper_dep,
    },
    'index': {
        'sources': ['index.pyx', pxi['index_class_helper']],
        'deps': _khash_primitive_helper_dep,
    },
    'indexing': {'sources': ['indexing.pyx']},
    'internals': {'sources': ['internals.pyx']},
    'interval': {
        'sources': ['interval.pyx', pxi['intervaltree']],
        'deps': _khash_primitive_helper_dep,
    },
    'json_writer': {
        'sources': ['json_writer.pyx', 'src/dragonbox_wrappers.cpp'],
        'deps': [dragonbox_dep],
    },
    'json_reader': {
        'sources': ['json_reader.pyx'],
        'deps': [yyjson_dep],
    },
    'join': {
        'sources': ['join.pyx'],
        'deps': _khash_primitive_helper_dep,
    },
    'lib': {
        'sources': ['lib.pyx'],
        'deps': [tokenizer_dep],
    },
    'missing': {'sources': ['missing.pyx']},
    'pandas_datetime': {
        'sources': [
            'src/vendored/numpy/datetime/np_datetime.c',
            'src/vendored/numpy/datetime/np_datetime_strings.c',
            'src/datetime/date_conversions.c',
            'src/datetime/pd_datetime.c',
        ],
        'c_args': strict_c_args,
    },
    'pandas_parser': {
        'sources': [
            'src/parser/io.c',
            'src/parser/pd_parser.c',
        ],
        'deps': [tokenizer_dep],
        'c_args': strict_c_args,
    },
    'parsers': {
        'sources': [
            'parsers.pyx',
            'src/parser/io.c',
        ],
        'deps': [tokenizer_dep, _khash_primitive_helper_dep],
    },
    '_ujson': {
        'sources': [
            'src/vendored/ujson/python/ujson.c',
            'src/vendored/ujson/python/objToJSON.c',
            'src/vendored/ujson/python/JSONtoObj.c',
            'src/vendored/ujson/lib/ultrajsonenc.c',
            'src/vendored/ujson/lib/ultrajsondec.c',
            'src/dragonbox_wrappers.cpp',
        ],
        'deps': [m_dep, tokenizer_dep, dragonbox_dep],
        'c_args': strict_c_args,
    },
    'ops': {'sources': ['ops.pyx']},
    'ops_dispatch': {'sources': ['ops_dispatch.pyx']},
    'properties': {'sources': ['properties.pyx']},
    'reshape': {'sources': ['reshape.pyx']},
    'sas': {'sources': ['sas.pyx']},
    'byteswap': {'sources': ['byteswap.pyx']},
    'sparse': {
        'sources': ['sparse.pyx', pxi['sparse_op_helper']],
        'deps': [m_dep],
    },
    'tslib': {'sources': ['tslib.pyx']},
    'testing': {'sources': ['testing.pyx']},
    'writers': {'sources': ['writers.pyx']},
}

cython_args = ['--include-dir', meson.current_build_dir()]

foreach ext_name, ext_dict : libs_sources
    py.extension_module(
        ext_name,
        ext_dict.get('sources'),
        cython_args: cython_args,
        c_args: ext_dict.get('c_args', []),
        include_directories: [inc_pd],
        dependencies: ext_dict.get('deps', []),
        subdir: 'pandas/_libs',
        install: true,
    )
endforeach

# Basically just __init__.py and the .pyi files
sources_to_install = [
    '__init__.py',
    'algos.pyi',
    'arrays.pyi',
    'byteswap.pyi',
    'groupby.pyi',
    'hashing.pyi',
    'hashtable.pyi',
    'index.pyi',
    'indexing.pyi',
    'internals.pyi',
    'interval.pyi',
    'join.pyi',
    'json_reader.pyi',
    'json_writer.pyi',
    '_ujson.pyi',
    'lib.pyi',
    'missing.pyi',
    'ops.pyi',
    'ops_dispatch.pyi',
    'parsers.pyi',
    'properties.pyi',
    'reshape.pyi',
    'sas.pyi',
    'sparse.pyi',
    'testing.pyi',
    'tslib.pyi',
    'writers.pyi',
]

foreach source : sources_to_install
    py.install_sources(source, subdir: 'pandas/_libs')
endforeach

subdir('window')
