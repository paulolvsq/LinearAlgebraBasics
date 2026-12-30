# LinearAlgebraBasics

A small C library of linear algebra routines, with OpenMP-parallel variants:

- vector and matrix operations: addition, subtraction, dot product, element-wise (Hadamard) product, cross product, multiplication by a scalar, transpose, trace, norms, determinant;
- sequential and parallel matrix-matrix and matrix-vector products;
- decompositions: LU with partial pivoting, QR (Householder reflections), Cholesky, LDLᵀ with Bunch-Kaufman pivoting, SVD (QR followed by one-sided Jacobi rotations) for matrices of any shape and rank;
- solvers: forward and backward substitution, `Ax = b` through LU, matrix inverse;
- solvers that reuse a decomposition for several right-hand sides: `LU_solve`, `Cholesky_solve`, `LDLT_solve`, `QR_solve`;
- through the SVD, for matrices of any shape and rank: least squares, pseudo-inverse, rank, condition number;
- eigenvalues and eigenvectors of a **symmetric** matrix (Jacobi rotations);
- real eigenvalues, without eigenvectors, of any square matrix (Hessenberg reduction, then the QR algorithm with Wilkinson shift and deflation, O(n³)); `TEST_eigenvalues` goes up to 200 x 200.

The whole API is declared in `functions/LinearAlgebraBasics.h`, which can be included from C or C++.

## Requirements

- `make` and a gcc with OpenMP support. On macOS, Apple clang has no `-fopenmp`: install gcc with Homebrew (`brew install gcc`); the newest `gcc-N` in `/opt/homebrew/bin` is picked automatically. On an Intel Mac, Homebrew installs it in `/usr/local/bin` instead: name it on the command line, with the version you have (`make CC=/usr/local/bin/gcc-15`).
- For the documentation only: `doxygen` and `graphviz`.

## Build and test

| Command | What it does |
|---|---|
| `make` | Builds the library, then builds and runs the tests. |
| `make perf` | Builds and runs the benchmarks (slow; the vector benchmark needs about 3.2 GB of RAM). |
| `make debug` | Same as `make`, with debug symbols, AddressSanitizer and UBSan. A later `make` rebuilds without them. |
| `make docs` | Regenerates the HTML documentation in `docs/html`. |
| `make clean` | Removes everything that was built. |

Builds run in parallel by default; `make JOBS=` builds serially.

The build produces `LinearAlgebraBasics.so` and copies it, with `LinearAlgebraBasics.h`, to the repository root. To use it in a program:

```sh
gcc -fopenmp main.c -I/path/to/LinearAlgebraBasics /path/to/LinearAlgebraBasics/LinearAlgebraBasics.so -lm \
    -Wl,-rpath,/path/to/LinearAlgebraBasics
```

The library is compiled without optimisation flags on purpose, so that the benchmarks measure the code as written.

### Tests

Every test checks its own results and fails if a check fails. `make` also compares every output (stdout and stderr) with its reference in `tests/expected/` and prints one line per test and a final report such as `25/25 tests run, 25/25 passed`. On a mismatch it shows the differing lines and the full output is kept in `tests/results/`.

- `TEST_error_handling` checks how every function reports invalid input (failed allocations are not tested), and `TEST_properties` checks mathematical identities (PA = LU, QᵀQ = I, A·A⁻¹ = I, parallel = sequential…) on random matrices with a fixed seed. `TEST_LU_pivoting`, `TEST_LDLT_pivoting`, `TEST_QR_householder` and `TEST_eigenvalues` check LU and LDLᵀ pivoting, QR and eigenvalues on matrices with known results (row swaps, zero or tiny diagonals, singular and rank-deficient matrices, an ill-conditioned matrix, eigenvalues of opposite signs…). `TEST_SVD` checks the definition of the SVD on every matrix it decomposes, and compares the singular values with known values and with the eigenvalues, determinant and norm given by the rest of the library. `TEST_SVD_applications` checks the rank, the condition number, the pseudo-inverse (Penrose conditions) and least squares (the residual is orthogonal to the columns of A, and the solution is the shortest one). `TEST_symmetric_eigen` checks the eigenvectors of symmetric matrices, and that any other matrix is refused. `TEST_solve` solves systems built from a known `x` with each `*_solve` function. `TEST_const_inputs` passes read-only data to every function. `TEST_cplusplus` uses the library from C++ (it is left out if there is no C++ compiler). The other tests compare each function with results computed by hand.
- `TEST_large_matrix` checks a 50000 x 50000 matrix, of which only the diagonal is used: it needs about 0.8 GB of RAM on macOS (0.2 GB with 4 KB memory pages), not 20 GB. It is skipped on Windows and by `make debug`.
- After a change that legitimately alters an output, check the new output, then record it with `make -C tests references`.
- `.github/workflows/tests.yml` runs the tests on GitHub at every push, on Linux, macOS and Windows (MSYS2).
- A test is stopped after 60 seconds; set `TEST_TIMEOUT` to change this.

### Benchmarks

Each benchmark times the sequential and parallel versions with `omp_get_wtime()`, prints the speedup and fails if the two results disagree (for LU, if either factorisation does not reproduce PA).

## Conventions

- Matrices are flat row-major `double` arrays: element (i, j) of a `rows x columns` matrix is `A[i * columns + j]`.
- Input arrays are `const double *`: no function modifies its inputs.
- Functions return newly allocated results: freeing them is the caller's responsibility (`LU_free`, `QR_free`, `Cholesky_free`, `LDLT_free`, `SVD_free`, `SymmetricEigen_free` for the decomposition structures). Each decomposition structure keeps an unchanged copy of the input matrix in its `A` field.
- On invalid input, functions print an `Error: ...` message on stderr and return `NULL`. Functions returning a number return `NAN` when `-1` would be a valid result (`dot_product`, `matrix_trace`, `matrix_determinant`; test with `isnan()`) and `-1` for norms. The determinant of a singular matrix is `0`. The determinant of a large matrix is often out of the range of a `double`: it is then infinite, or `0` even though the matrix is invertible (`0.1 * I` in dimension 400), so use `matrix_rank` rather than the determinant to test whether a matrix is singular. The norms of a matrix with a NaN entry are NaN. A NaN or infinite entry in the input of a decomposition or of `matrix_eigenvalues` is an error (`NULL`), and so is one in the right-hand side `b` of `solve_LU_system`, `solve_least_squares` and the `*_solve` functions.
- LU works on square matrices only and uses partial pivoting: it computes `P * A = L * U`, where `P` is stored as an array of row indexes (row `i` of `P * A` is row `P[i]` of `A`) and `sign` is its determinant (±1). Every square matrix with finite entries can be decomposed (unless a value overflows). A singular matrix, or one that counts as singular for `LAB_EPSILON` (see below), has a zero on the diagonal of `U` (determinant 0, and `solve_LU_system`/`matrix_inverse` return `NULL`). Known limit: in very rare matrices the entries of `U` double at every step of the elimination, and `LU_solve`, `solve_LU_system` and `matrix_inverse` then report an invertible matrix as singular from about 35 x 35. The classic example (Wilkinson) has ones on the diagonal and in the last column, and -1 below the diagonal; `QR_solve` solves it. `TEST_LU_pivoting` checks this on matrices that need row swaps.
- LDLT accepts any symmetric matrix, including indefinite and singular ones, and uses Bunch-Kaufman pivoting: it computes `P * A * Pᵀ = L * D * Lᵀ`, where `L` is unit lower triangular, `D` is block diagonal with 1 x 1 and 2 x 2 blocks (a 2 x 2 block starts at `k` when `D[k+1][k] != 0`), and `P` is stored like the LU permutation (`(P * A * Pᵀ)[i][j] = A[P[i]][P[j]]`). A 2 x 2 block handles a pivot that would be zero or tiny, such as `[[0, 1], [1, 0]]`. A singular matrix gives zero 1 x 1 blocks in `D`. `D` has as many positive, negative and zero eigenvalues as `A` (Sylvester's law of inertia), and `det(A) = det(D)`. `TEST_LDLT_pivoting` checks this.
- QR needs `rows >= columns` and computes the thin decomposition `A = Q * R` (`Q` is `rows x columns` with orthonormal columns, `R` is `columns x columns` upper triangular with a non-negative diagonal). It uses Householder reflections, so `Q` stays orthonormal to machine precision even for ill-conditioned matrices. A rank-deficient matrix is not an error: the matching diagonal entries of `R` are zero (or close to it).
- SVD accepts any matrix, of any shape and rank, and computes the thin decomposition `A = U * diag(S) * V_t`. With `size = min(rows, columns)`, `U` is `rows x size` with orthonormal columns, `V_t` (the transpose of V) is `size x columns` with orthonormal rows, and `S` is a vector of `size` singular values, non-negative and in decreasing order. The singular values of a singular matrix are zero or of the order of the rounding errors (about `1e-16 * S[0]`): `matrix_rank` counts those greater than `LAB_EPSILON * S[0]`. `S[0]` is the 2-norm of `A`. Singular vectors are unique only up to their signs. `SVD_decomposition_parallel` gives bit-identical results.
- To solve `A * x = b`, `solve_LU_system` does everything in one call. To solve several systems with the same `A`, decompose it once (O(n³)), then call the matching function for each `b` (O(n²)):

  | Function | Matrix |
  |---|---|
  | `Cholesky_solve` | symmetric positive definite |
  | `LDLT_solve` | symmetric, invertible |
  | `LU_solve` | square, invertible |
  | `QR_solve` | independent columns, `rows >= columns`; least squares solution if `rows > columns` |

  ```c
  LU *lu = LU_decomposition(A, n, n);
  double *x1 = LU_solve(lu, b1);
  double *x2 = LU_solve(lu, b2);
  /* ... */
  free(x1);
  free(x2);
  LU_free(lu);
  ```

  They apply the permutation `P` themselves, and return `NULL` if the matrix is singular. For dependent columns or `rows < columns`, use `solve_least_squares`.
- `solve_least_squares` finds the `x` that minimises the 2-norm of `A * x - b`, for `A` of any shape and rank: the best fit when there are more equations than unknowns, the solution when `A` is invertible (`solve_LU_system` is then faster), and the shortest solution when there are several. `matrix_pseudo_inverse` returns the `columns x rows` matrix that gives this `x` for any `b`. Both treat singular values at most `LAB_EPSILON * S[0]` as zero, so directions beyond a condition number of `1 / LAB_EPSILON` are ignored.
- `matrix_rank` returns `-1` on error. `matrix_condition_number` returns `S[0] / S[size - 1]` (`-1` on error): with `10^k`, about `k` of the 16 digits of a double are lost when solving a system. It applies no threshold: a singular matrix gives `INFINITY` or, because of rounding errors, a huge number (about `1e16`).
- `SymmetricEigen_decomposition` is for **symmetric matrices only** (any other matrix gives `NULL`) and computes `A = V * diag(values) * Vᵀ`: `values` is a vector of real eigenvalues in decreasing order, and column `k` of `V` is the eigenvector of `values[k]`. The eigenvectors have a norm of 1, are orthogonal, and are unique only up to their signs. There is no function for the eigenvectors of a non-symmetric matrix, which may be complex or too few.
- `matrix_eigenvalues` finds real eigenvalues only: a matrix with complex eigenvalues (a rotation, for instance) does not converge and gives `NULL`. The same can happen to a non-symmetric matrix whose eigenvalues are real but repeated, because rounding errors can make them slightly complex. The eigenvalues are returned in diagonal order, not sorted. Its `tol` argument is relative too: an entry counts as zero when it is at most `tol` times the largest absolute value of the matrix (e.g. `1e-12`).
- `LAB_EPSILON` (default `1e-10`) is a relative tolerance: a pivot or a diagonal entry counts as zero when its absolute value is at most `LAB_EPSILON` times the largest absolute value of the matrix, and Cholesky, LDLT and `SymmetricEigen_decomposition` consider a matrix symmetric when `A[i][j]` and `A[j][i]` differ by at most that much. So multiplying a matrix by any nonzero factor (changing its units) does not change whether it is singular, symmetric or decomposable. The default is strict: an invertible matrix that is badly scaled or very ill-conditioned is treated as singular, such as the diagonal matrix `(1, 1e-11)` or the Hilbert matrix from 9 x 9. To change it, rebuild the library with `make -C functions LAB_EPSILON=1e-12` (a later `make` goes back to the default). The tests assume the default value.
- Size: `rows` and `columns` are `int`, but the position of an entry is computed as a `size_t`, so `rows * columns` may exceed `INT_MAX` (46340 x 46340 for a square matrix). Only the memory limits the size (`8 * rows * columns` bytes). Write `A[(size_t)i * columns + j]` in your own code too: with `int` variables, `i * columns + j` overflows beyond `INT_MAX`.
- Range of values: results are reliable when the nonzero entries have absolute values roughly between `1e-150` and `1e150`. QR, `matrix_eigenvalues`, LDLT (2 x 2 blocks), `vector_norm` and `frobenius_norm` multiply two entries together (sums of squares, `a * c - b * b`), and such a product overflows to infinity beyond about `1e308` or underflows to zero below about `1e-308`. Out of this range these functions may return wrong values (NaN, infinity, a zero norm, the diagonal instead of the eigenvalues) without an error message. LU, Cholesky, `LU_solve`, `Cholesky_solve` and `solve_LU_system` are not affected, but `QR_solve` and `LDLT_solve` are, since they use the factors of QR and LDLT. The SVD divides the matrix by its largest entry first, so the scale of the whole matrix does not matter, but the ratio between its entries does: with nonzero entries more than about `1e150` times smaller than the largest one, the columns of `U` (or the rows of `V_t` for a wide matrix) may not be orthonormal. The usual fix, not implemented, is to divide each vector by its largest entry before squaring (as LAPACK does).
- `generate_matrix_double` draws values in `[0, 100)` from a generator private to the library (SplitMix64), so it never touches your program's `rand()`. It is seeded once from the time, or from the `LAB_SEED` environment variable for reproducible runs (`LAB_SEED=42 ./program`; the same seed gives the same matrices on every platform). Do not call it from several threads at once.

## Documentation

Open `docs/html/index.html` in a browser (regenerate it with `make docs`).

## License

MIT, see [LICENSE](LICENSE).
