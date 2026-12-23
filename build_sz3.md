# Building the optional SZ3 backend

`songbird_layer.py` runs on ZFP and fpzip with no compilation (`pip install zfpy fpzip`).
SZ3 is the third backend and has no PyPI package, so it needs a small build. It is
optional — the layer skips it if it isn't there.

Each step is one command. Run them in order, from the repo directory.

**1. Check you have a compiler and git.** This prints the paths to both; if either is
missing, install `g++` and `git` from your package manager first.

```
which g++ git
```

**2. Fetch SZ3** into a scratch directory next to the repo. `--depth 1` grabs only the
latest commit, which is all that's needed.

```
git clone --depth 1 https://github.com/szcompressor/SZ3.git /tmp/SZ3
```

**3. Generate the version header.** SZ3 normally produces this with CMake; since we're
compiling one file by hand, we fill in the template directly. This writes
`version.hpp` from `version.hpp.in` with the project name and version numbers.

```
sed -e 's/@PROJECT_NAME@/SZ3/' -e 's/@PROJECT_VERSION@/3.19/' -e 's/@PROJECT_VERSION_MAJOR@/3/' -e 's/@PROJECT_VERSION_MINOR@/19/' -e 's/@PROJECT_VERSION_PATCH@/0/' -e 's/@PROJECT_VERSION_TWEAK@/0/' -e 's/@SZ3_DATA_VERSION@/3.4.0/' /tmp/SZ3/include/SZ3/version.hpp.in > /tmp/SZ3/include/SZ3/version.hpp
```

If SZ3's version has moved on since this was written, read it off their CMakeLists first
with `grep -m1 VERSION /tmp/SZ3/CMakeLists.txt` and substitute the numbers above.

**4. Compile the wrapper** into a shared library. SZ3 is header-only, so this is the only
compile step. `-l:libzstd.so.1` links the zstd that SZ3 uses internally; if your system
names it differently, `ldconfig -p | grep zstd` will show you.

```
g++ -O2 -std=c++17 -fPIC -shared -I/tmp/SZ3/include szwrap/sz3wrap.cpp -o szwrap/libsz3wrap.so -l:libzstd.so.1
```

**5. Check it loads and round-trips.** This compresses a small test array at a 1e-3 error
bound and prints the achieved maximum error, which should be at or just under the bound.

```
python -c "import numpy as np, sz3py; a=np.sin(np.indices((64,64)).sum(0)/8.0); c,_=sz3py.compress(a,1e-3); d=sz3py.decompress(c,a.shape); print('max error', abs(d-a).max())"
```

**6. Run the layer** over all three codecs.

```
python songbird_layer.py
```

If step 5 fails with `undefined symbol: ZSTD_decompress`, the zstd link in step 4 didn't
take — check the library name as noted there and redo step 4.
