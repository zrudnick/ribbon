# Third-party licenses

snowdrop is MIT licensed (see `../LICENSE`). It includes code from these
projects, each under its own license:

| Code in snowdrop | Project | License | File |
|---|---|---|---|
| `gclib/` | [gclib](https://github.com/gpertea/gclib) by Geo Pertea | Artistic License 2.0 | `gclib-LICENSE.txt` |
| `gclib/GThreads.h`, `gclib/GThreads.cpp` | TinyThread++ 1.0 by Marcus Geelnard (adapted in gclib) | zlib-style | `tinythread-LICENSE.txt` |
| `gclib/khashl.hh` | [khashl](https://github.com/attractivechaos/khashl) | MIT | `khashl-LICENSE.txt` |
| `gclib/xxhash.h` | [xxHash](https://github.com/Cyan4973/xxHash) | BSD 2-Clause | `xxhash-LICENSE.txt` |
| `gclib/wyhash.h` | [wyhash](https://github.com/wangyi-fudan/wyhash) | The Unlicense | `wyhash-LICENSE.txt` |
| `include/CLI/CLI11.hpp` | [CLI11](https://github.com/CLIUtils/CLI11) | BSD 3-Clause | `CLI11-LICENSE.txt` |

The copy of gclib in `gclib/` is modified for snowdrop; the changes are in this
repository's git history.

The build downloads htslib, quill and unordered_dense (see `../subprojects/`);
they are not part of this repository and come with their own licenses.
