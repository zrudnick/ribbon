project('snowdrop', 'cpp', default_options : ['cpp_std=c++17'])

cc = meson.get_compiler('cpp')

# Compiler and linker options
base_flags = [
  '-Wall', '-Wextra', '-fsigned-char',
  '-D_FILE_OFFSET_BITS=64', '-D_LARGEFILE_SOURCE',
  '-fno-strict-aliasing',
  '-Wno-implicit-fallthrough', '-Wno-class-memaccess'
]

if get_option('buildtype') == 'debug'
  base_flags += ['-DDEBUG', '-D_DEBUG', '-DGDEBUG']
endif

add_project_arguments(base_flags, language: 'cpp')

# External static libraries
# htslib: by default the bundled static copy (subprojects/htslib.wrap); with
# -Dsystem_htslib=true the installed one, found with pkg-config (as for Bioconda)
if get_option('system_htslib')
  htslib_dep = dependency('htslib', version: '>=1.22')
  htslib_inc = []
  htslib_lib = []
else
  htslib_dep = dependency('', fallback: ['htslib', 'htslib_dep'])
  htslib_inc = [subproject('htslib').get_variable('htslib_inc')]
  htslib_lib = [subproject('htslib').get_variable('htslib_lib')]
endif
quill_dep = dependency('quill', fallback: ['quill', 'quill_dep'])
zlib_dep = dependency('zlib', fallback: ['zlib', 'zlib_dep'])
bz2_dep = dependency('bzip2', required: false)
if not bz2_dep.found()
  bz2_dep = cc.find_library('bz2', required: true)
endif
lzma_dep = dependency('liblzma', required: true)
libdeflate_dep = dependency('libdeflate', fallback: ['libdeflate', 'libdeflate_dep'], required: true)

libs = [libdeflate_dep, zlib_dep, bz2_dep, lzma_dep,
        cc.find_library('m', required: false), cc.find_library('stdc++fs', required: false)]

unordered_dense_dep = subproject('unordered_dense').get_variable('unordered_dense_dep')

gclib_dir = 'gclib'
gclib_dep = declare_dependency(
  include_directories: gclib_dir,
  dependencies: [htslib_dep]
)

gclib_target = custom_target(
  'gclib-target',
  output: 'gclib.stat',
  command: ['sh', '-c', 'touch gclib.stat'],
  depends: htslib_lib
)

# Include directories
inc_dirs = htslib_inc + [include_directories('include', gclib_dir)]

# Source files
gclib_srcs = files(
  'gclib/GBase.cpp', 'gclib/GArgs.cpp', 'gclib/GStr.cpp', 'gclib/GSam.cpp',
  'gclib/gdna.cpp', 'gclib/codons.cpp', 'gclib/GFastaIndex.cpp',
  'gclib/GFaSeqGet.cpp', 'gclib/gff.cpp', 'gclib/GThreads.cpp'
)

main_srcs = files('src/snowdrop.cpp', 'src/options.cpp', 'src/read_input.cpp',
  'src/core.cpp', 'src/path_bits.cpp',
  'src/coverage.cpp', 'src/junctions.cpp', 'src/grouping.cpp',
  'src/pre_graphs.cpp', 'src/graph_pruning.cpp', 'src/splice_graph.cpp',
  'src/low_coverage.cpp', 'src/path_flow.cpp',
  'src/path_extender.cpp', 'src/flow.cpp', 'src/transfrag.cpp', 'src/guides.cpp',
  'src/out.cpp', 'src/predictions.cpp', 'src/threads.cpp', 'src/utils.cpp',
  'src/messages.cpp')

# Optional sanitizers
if get_option('memcheck')
  add_project_arguments([
    '-fsanitize=address',
    '-fsanitize=undefined',
    '-fno-omit-frame-pointer'
  ], language: 'cpp')
  libs += [cc.find_library('asan', required: false), cc.find_library('ubsan', required: false)]
endif

if get_option('tsan')
  add_project_arguments([
    '-fsanitize=thread',
    '-fsanitize=undefined',
    '-fno-omit-frame-pointer'
  ], language: 'cpp')
  libs += [cc.find_library('tsan', required: false), cc.find_library('ubsan', required: false)]
endif

# Optional: disable threads
if get_option('nothreads')
  add_project_arguments('-DNOTHREADS', language: 'cpp')
else
  libs += [dependency('threads')]
endif

# Optional: statically link libstdc++
if get_option('static_cpp')
  add_project_link_arguments(['-static-libstdc++', '-static-libgcc'], language: 'cpp')
endif

executable('snowdrop', gclib_srcs + main_srcs + gclib_target,
  include_directories: inc_dirs,
  dependencies: [htslib_dep, quill_dep, gclib_dep, unordered_dense_dep] + libs,
)
