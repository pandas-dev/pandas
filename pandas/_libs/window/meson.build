py.extension_module(
    'aggregations',
    ['aggregations.pyx'],
    cpp_args: cython_cpp_args,
    include_directories: [inc_np, inc_pd],
    subdir: 'pandas/_libs/window',
    override_options: ['cython_language=cpp'],
    install: true,
)

py.extension_module(
    'indexers',
    ['indexers.pyx'],
    include_directories: [inc_np, inc_pd],
    subdir: 'pandas/_libs/window',
    install: true,
)

sources_to_install = ['__init__.py', 'aggregations.pyi', 'indexers.pyi']

foreach source : sources_to_install
    py.install_sources(source, subdir: 'pandas/_libs/window')
endforeach
