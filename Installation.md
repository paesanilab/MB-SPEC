# MB-SPEC installation and configuration

For the default Ubuntu build and a runnable IR example, see the
[README](README.md).

## Requirements

MB-SPEC requires a C++17 or newer compiler with OpenMP support and a LAPACKE
implementation with LP64 (32-bit integer) headers and libraries. The default
backend is generic LAPACKE. Intel MKL is available as an option. `ir-dipole` is
the only installed program that links LAPACKE.

Bootstrapping from a Git checkout requires Autoconf 2.69 or newer and Automake
1.16 or newer. Required macros from the GNU Autoconf Archive and pkgconf are
[bundled in `m4/`](m4/README.md). Release tarballs include `configure`.

## Compiler and build options

Set `CXX` to choose a compiler and `CXXFLAGS` to supply your own flags. GCC
typically defaults to `-g -O2`. The configure script preserves user flags,
enables C++17 if needed, and detects the required OpenMP flags. To use a newer
C++ mode, specify it in `CXXFLAGS`.

```bash
./configure CXX=g++ CXXFLAGS="-O2 -std=c++20"
```

GCC-compatible compilers (GCC, Clang, and `icpx`) use `-Wall` automatically.

- `--enable-werror` treats compiler warnings as errors on GCC-compatible compilers.
- `--enable-sanitizers` enables AddressSanitizer and UndefinedBehaviorSanitizer.
  Findings abort the program and fail `make check`. The generated polynomial
  library is excluded from instrumentation. See the [tools guide](src/tools/README.md).

Use `make -jN` to set the number of parallel build jobs. Before changing the
compiler or build flags, run `make clean`. Then rerun `configure`, rebuild, and
reinstall. Rerun `autoreconf -fi` after editing `configure.ac`, `Makefile.am`,
or files in `m4/`.

## LAPACKE backends

### Generic LAPACKE

The default `--with-lapack=generic` uses `<lapacke.h>`. Configuration tries the
`lapacke` pkg-config module if available, then `-llapacke`, then
`-llapacke -llapack -lblas`. For a custom installation or library combination,
pass the include and linker flags explicitly.

```bash
./configure \
    LAPACKE_CFLAGS="-I/path/to/lapack/include" \
    LAPACKE_LIBS="-L/path/to/lapack/lib -llapacke -llapack -lblas"
```

OpenBLAS can provide LAPACKE itself or serve as the backend for a separate
LAPACKE library. When using OpenBLAS directly, check that it was built with
LAPACKE and provides the required header and routines.

### Intel MKL

Select MKL with `--with-lapack=mkl`, which uses `<mkl_lapacke.h>`. On Linux,
initialize your oneAPI environment so `MKLROOT` is set and the MKL shared
libraries are on the runtime search path. For a sequential LP64 build, run
`./configure --with-lapack=mkl` and follow with the usual `make` and
`make install`. To use the Intel oneAPI C++ compiler, configure with
`./configure CXX=icpx --with-lapack=mkl`.

When `LAPACKE_LIBS` is unset, MKL detection tries these candidates in order.

1. The compiler's own MKL support, for example `CXXFLAGS="-O2 -qmkl=sequential"` with `icpx`
2. The `mkl-dynamic-lp64-seq` pkg-config module
3. The headers and sequential LP64 libraries under `MKLROOT`

For a different threading layer or library layout, pass the flags explicitly.

```bash
./configure --with-lapack=mkl \
    LAPACKE_CFLAGS="-I${MKLROOT}/include" \
    LAPACKE_LIBS="-L${MKLROOT}/lib -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -lm -ldl"
```

When updating a legacy MKL build command, replace `MKL_CFLAGS` and `MKL_LIBS`
with `LAPACKE_CFLAGS` and `LAPACKE_LIBS`. Replace `--enable-mkl` and `--with-mkl-*`
with `--with-lapack=mkl`, or use `--with-lapack=generic` in place of `--disable-mkl`.

### Library validation

An explicit `LAPACKE_LIBS` value takes precedence over automatic detection,
even when it is empty. Both backends require matching LP64 headers and
libraries. Make shared libraries available on the runtime search path during
configuration and when running MB-SPEC. Native builds run a numerical ABI
probe during configuration. Cross-builds check linkage at configuration time
and need `make check` on the target to verify the runtime ABI.

## Install paths and out-of-tree builds

The default install prefix is the directory where you ran `configure`.
Use `./configure --prefix=/absolute/path/to/install` to choose another prefix.
To build out of tree, run `autoreconf -fi` from the Git checkout or start with
an extracted release tarball. Then run `/absolute/path/to/source/configure`
from a separate directory and run `make`, `make check`, and `make install`
there. Run `make uninstall` from the same build directory to remove the
installed files.

Programs are installed in `$prefix/bin/`. You can also run the executables
directly from the build tree under `src/infrared/`, `src/raman/`, `src/sfg/`, and
`src/power/`.

For an out-of-tree build or a custom prefix, replace the first two lines of
the [IR quickstart](README.md#quickstart) with the paths to your installed
programs and source tree. With the default prefix, use the build directory as
the install path.

```bash
export PATH="/absolute/path/to/install/bin:$PATH"
example="/absolute/path/to/source/src/unittests/inputs"
```

## Verify the build and installation

Run `make check` from the top-level build directory. It runs matrix checks,
including singular-matrix failure, polynomial and input validation checks, and
the [trajectory regression suites](src/unittests/README.md). After `make install`,
run `make installcheck` to verify the installed programs, shared data, and
IR quickstart.

## Configure a workflow

Add `$prefix/bin` to `PATH`, then copy the matching template from
`$prefix/share/mb-spec/json_template/` into your working directory and adjust
it for your trajectory. A JSON file can contain several sections and must
include the section for each executable that uses it. Use the matching
template for recognized keys and pass `--help` to any executable for its
arguments. Set `OMP_NUM_THREADS` to control parallelism in stages that
support it. See the [workflow guides](README.md#workflows) for program-specific
options and input formats.

The IR, Raman, and Power spectrum readers stop at the first time at or above
`int_max`. Nonblank rows below the cutoff require exactly two finite numbers
and strictly increasing, evenly spaced times.

For [Fresnel post-processing](src/sfg/README.md#fresnel-post-processing), copy
`fresnel.json` and the `fresnel_factors/` directory from `$prefix/share/mb-spec/sfg/`
into your working directory. The JSON file refers to the refractive-index
tables by relative path.

Example LAMMPS and XYZ trajectories are available in the
[test fixtures](src/unittests/inputs/). The
[TTM4-Ind model guide](src/tools/README-ind-dip-pol.md) explains how MB-SPEC
calculates induction contributions to the dipole moment and polarizability of
water. Use the `1b` or `1b+2b` polarizability surfaces for periodic bulk
simulations. See the [Raman scientific limitations](src/raman/README.md#scientific-limitations).
