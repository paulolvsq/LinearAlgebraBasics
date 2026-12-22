# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

A C shared library (`LinearAlgebraBasics.so`) of basic linear algebra routines: matrix/vector operations, sequential and OpenMP-parallel products, and LU, QR, Cholesky, and LDLᵀ decompositions. The public API is a single header, `functions/LinearAlgebraBasics.h`.

## Build, test, benchmark

```sh
make            # builds functions/, then builds and runs tests/
make perf       # builds functions/, then builds and runs performances/ (slow)
make debug      # like make, with -g and AddressSanitizer/UBSan (DEBUG=1)
make docs       # regenerates docs/html from scratch with doxygen
make clean
```

- `functions/Makefile` builds `LinearAlgebraBasics.so` and **copies the `.so` and the header into the repo root, `tests/`, and `performances/`**. The tests and benchmarks link against these local copies, so after changing library code you have to rebuild `functions/` before you rebuild or rerun the tests. The library's install name is `@rpath/LinearAlgebraBasics.so` (`-soname` on Linux) and executables carry an rpath to their own directory, so they run from any working directory.
- Run a single test: `make -C functions && make -C tests TEST_LU_decomposition && (cd tests && ./TEST_LU_decomposition)` (raw output), or `cd tests && ./run_tests.sh TEST_LU_decomposition` (compared to its reference).
- `cd tests && make` builds and runs every `TEST_*` binary; `cd performances && make` does the same for the `PERF_*` timing programs (these are slow; the vector benchmark needs about 3.2 GB of RAM). Each benchmark times with `omp_get_wtime()`, prints the speedup, and exits non-zero if the parallel result differs from the sequential one by more than `TOLERANCE` (relative).
- `TEST_error_handling` (every error path), `TEST_properties` (LU/QR/Cholesky/LDLT/inverse identities and parallel = sequential, on seeded random matrices) `TEST_LU_pivoting` (matrices that need row swaps, singular matrices), `TEST_QR_householder` (rank-deficient, small-scale and ill-conditioned matrices, sign of R, parallel = sequential bit for bit) and `TEST_eigenvalues` (known eigenvalues: singular, ±λ, non-symmetric, Q D Qᵀ and S D S⁻¹) check their own results and exit with the number of failed checks; the other tests have no assertions and only print results. Comparison helpers must treat NaN/infinity as a failure: `fmax` silently ignores NaN, which once hid a broken LU. `tests/run_tests.sh` (called by `make` in `tests/`) runs each test, captures stdout+stderr into `tests/results/TEST_x.out`, and compares it byte-for-byte with the reference `tests/expected/TEST_x.txt`. It prints one status line per test, a final report (`N/N tests run, M/N passed`) and a diff for each mismatch, and exits non-zero on any failure, which stops the top-level build.
- `make -C tests references` re-records the references from the current outputs. Only do this when the new output has been verified as correct, since it redefines what "correct" means.
- Each test is killed after `TEST_TIMEOUT` seconds (default 60) and reported as timed out.
- Tests listed in `NO_REFERENCE` (`tests/Makefile`, currently `TEST_generate_matrix`, whose output is random) are checked on exit code only.
- `functions/`, `tests/` and `performances/` compile with `-Wall -Wextra -Werror`, so any warning breaks the build.
- Compiler and flags are set once in the root `config.mk`, which each sub-Makefile includes. On macOS it picks the newest Homebrew `gcc-N` from `/opt/homebrew/bin` (Apple clang has no `-fopenmp`) and passes `-isysroot $(xcrun --show-sdk-path)`. The top-level make passes `-j` to sub-makes; use `make JOBS=` to build serially.
- No optimisation flag on purpose (the user wants the benchmarks to measure unoptimised code): don't add `-O2`.
- `make DEBUG=1` / `make debug`: `functions/Makefile` keeps a `.build-normal` or `.build-debug` stamp, so switching modes rebuilds the library. On macOS, `ASAN_OPTIONS=detect_leaks=0` is exported (LeakSanitizer hangs at exit).
- Docs: `make docs` regenerates `docs/html/` from `functions/` (Doxygen must report no warnings). The generated HTML is committed.

## Architecture and conventions

- **Matrices are flat row-major `double*` arrays**: element (i, j) is `A[i * columns + j]`. Dimensions are always passed alongside the array as separate `int` arguments (`rows, columns`, or `dimension`/`size`/`n`/`d` for square matrices and vectors).
- **Functions return newly `malloc`'d results**, and the caller owns and frees them (see the README: freeing memory is the library user's responsibility). On invalid input or a failed allocation, functions print `Error: ...` to `stderr` and return `NULL`. Functions returning a `double` signal errors with `NAN` when `-1.0` is a valid result (`dot_product`, `matrix_trace`, `matrix_determinant`; callers test with `isnan()`), and with `-1.0` for norms, which are never negative. A singular matrix gives a determinant of `0.0`, not an error. Every message starts with `Error: `, and a library function prints nothing on success. Decompositions and `matrix_eigenvalues` reject NaN/infinite entries with `lab_all_finite` from the private header `functions/lab_internal.h` (included instead of the public header by the files that need it; not copied, not part of the API).
- **Decompositions follow one pattern**: a struct in the header (`LU`, `QR`, `Cholesky`, `LDLT`) that holds a copy of `A` and the factor matrices, plus three functions: `create_X` (allocates and validates), `X_decomposition` (computes), and `X_free` (`LU_free`, `QR_free`, `Cholesky_free`, `LDLT_free`; new structures follow the same `X_free` naming). The decomposition must leave `X->A` unchanged (QR works on a private copy `W`); `TEST_properties` checks it bit for bit. LU and QR also have `*_parallel` variants.
- Zero tests (pivots, diagonals, squared column norms) all use `LAB_EPSILON` from the header (default `1e-10`, absolute). Don't hard-code a new epsilon. Symmetry checks (Cholesky, LDLT) use `LAB_NOT_EQUAL(a, b)`, which is relative to the values' magnitude.
- `generate_matrix_double` seeds `rand()` once, on its first call: from the `LAB_SEED` environment variable if set (reproducible runs, e.g. `LAB_SEED=42 ./PERF_LU_decomposition`), otherwise from the time.
- Library functions must not print to stdout, which is the caller's output (and the tests' compared output); diagnostics go to stderr.
- LU (`create_LU`) accepts only square matrices and uses **partial pivoting**: `P * A = L * U`, with `int *P` (row `i` of `P * A` is row `P[i]` of `A`) and `int sign` (±1) in the struct. Anything using `L`/`U` must apply `P` to `A` or `b` (`solve_LU_system` permutes `b`, `matrix_inverse` permutes the identity, `matrix_determinant` multiplies by `sign`). A singular matrix is still decomposed (a column with no pivot above `LAB_EPSILON` is skipped, leaving a near-zero `U[k][k]`); only a NaN/infinite entry or overflow returns `NULL`. Sequential and parallel share one static function (`LU_factorise`, `omp parallel for if(parallel)` over the rows below the pivot), so their results are bit-identical.
- Parallel code uses OpenMP pragmas (`#pragma omp parallel for`, reductions). Accumulators must be declared inside the parallel loop (a shared `value` declared outside once caused a data race in the parallel products). Put the parallel loop as far out as possible (an old parallel QR opened a region per column pair and was 4.6x slower than sequential). It lives in `parallel_*.c`, in `LU_decomposition.c` and in `lab_internal.h` (compiled with `-fopenmp`, like everything else). LU and QR each have one static worker (`LU_factorise`, `QR_factorise`) called with `parallel = 0` or `1` (`#pragma omp ... if(parallel)`), and every sum is computed in the same order either way, so sequential and parallel results are bit-identical; keep it that way.
- `matrix_operations.c` also holds the solvers and higher-level routines: forward and backward substitution, `solve_LU_system`, `matrix_inverse`, determinant, and eigenvalues (QR algorithm with Wilkinson shift and deflation, in static helpers `shifted_QR_step`/`wilkinson_shift`; it does not call `QR_decomposition` or `has_converged`, which stay public).
- **Householder reflections live in `lab_internal.h`** (`lab_householder_vector`, `lab_reflect_rows` from the left, `lab_reflect_columns` from the right, with the math explained there) and are shared by `QR_decomposition.c` and `matrix_eigenvalues`: reuse them rather than writing new reflection code. `lab_reflect_rows` works on blocks of `LAB_BLOCK` (16) columns, reading rows contiguously; 16 balanced the threads best on the 2000 x 2000 benchmark (64 was 20% slower in parallel). QR rejects `rows < columns` in `create_QR` and accepts rank-deficient matrices (zero on the diagonal of `R`), making the diagonal of `R` non-negative. `vector_operations.c` has `dot_product` (returns a `double`) and `vectors_hadamard_product` (element-wise; it was misnamed `scalar_product`).
- Every public function has a Doxygen comment (`@brief`, `@param`, `@return`) in both the header and the `.c` file. Keep both up to date.

## Adding a new source file or test

The Makefiles use pattern rules but list files explicitly:
- A new library file: add its `.o` to `OBJECTS` in `functions/Makefile` and its prototypes to `LinearAlgebraBasics.h`.
- A new test: add `TEST_name` to `TESTS` in `tests/Makefile` (it's built and run in list order), then record its reference with `make -C tests references`. Benchmarks: add to `PERFS` in `performances/Makefile`.
