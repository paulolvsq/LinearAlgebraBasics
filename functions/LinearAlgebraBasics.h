/**
 * @file LinearAlgebraBasics.h
 * @brief Public API of the library: matrix and vector operations, products,
 * solvers, least squares, pseudo-inverse, rank, eigenvalues, eigenvectors of
 * symmetric matrices, and the LU, QR, Cholesky, LDLT and SVD decompositions.
 *
 * Inputs are declared const: the library never modifies them. Results are newly
 * allocated and must be freed by the caller. The header can be included in C++.
 *
 * Size of a matrix: rows and columns are int, but the position of an entry is
 * computed as a size_t, so rows * columns may exceed INT_MAX (46340 x 46340 for a
 * square matrix). Only the memory limits the size: 8 * rows * columns bytes. Write
 * A[(size_t)i * columns + j] in your own code too: with int variables,
 * i * columns + j overflows beyond INT_MAX.
 */

#ifndef LINEAR_ALGEBRA_BASICS_H
#define LINEAR_ALGEBRA_BASICS_H

#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include <math.h>

/* The library is compiled as C: a C++ program must not mangle the names of its functions. */
#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Relative tolerance of every zero test in the library.
 *
 * A pivot or a diagonal entry x of a matrix M counts as zero when
 * |x| <= LAB_EPSILON * (largest |M[i][j]|): LU pivots (and so the determinant,
 * solve_LU_system and matrix_inverse), the diagonals in forward_substitution,
 * backward_substitution, Cholesky and LDLT. Two entries a and b of M are
 * different when LAB_NOT_EQUAL(a, b, largest |M[i][j]|) is true (symmetry
 * checks of Cholesky, LDLT and SymmetricEigen). Because the tests are relative, multiplying a
 * matrix by any nonzero factor does not change which matrices are accepted.
 *
 * Range of values: results are reliable when the nonzero entries have absolute
 * values roughly between 1e-150 and 1e150. Some computations multiply two
 * entries together (the sums of squares of the Householder vectors in QR and
 * matrix_eigenvalues, the determinant a * c - b * b of a 2 x 2 block in LDLT,
 * vector_norm and frobenius_norm), and a double cannot hold such a product
 * beyond about 1e308 or below about 1e-308: it becomes infinite or zero. Out of
 * this range these functions may return wrong values (NaN, infinity, a zero
 * norm, the diagonal instead of the eigenvalues) without an error message.
 * LU, Cholesky, LU_solve, Cholesky_solve and solve_LU_system are not affected, but
 * QR_solve and LDLT_solve are, since they use the factors of QR and LDLT. The SVD
 * divides the matrix by its largest entry first, so the scale of the whole matrix
 * does not matter, but the ratio between its entries does: with nonzero entries
 * more than about 1e150 times smaller than the largest one, the columns of U (or
 * the rows of V_t for a wide matrix) may not be orthonormal.
 *
 * The default value is strict: an invertible matrix whose rows or columns have very
 * different sizes, or that is very ill-conditioned, is treated as singular. Examples: the
 * diagonal matrix (1, 1e-11), although it is easy to solve by hand, and the Hilbert
 * matrix (entries 1 / (i + j + 1)) from 9 x 9. Such systems are refused rather than
 * solved with an unknown accuracy. Bring the rows to similar sizes, or lower LAB_EPSILON.
 *
 * The library must be rebuilt for a new value to take effect:
 * make -C functions LAB_EPSILON=1e-12
 * (a later make without LAB_EPSILON goes back to the default). The tests assume the
 * default value.
 */

#ifndef LAB_EPSILON
#define LAB_EPSILON 1e-10
#endif

/**
 * @brief Non-zero when a and b differ by more than LAB_EPSILON times scale, the
 * largest absolute value of the matrix they belong to. Used for symmetry checks:
 * rounding errors do not break them, and the result does not depend on the units.
 */

#define LAB_NOT_EQUAL(a, b, scale) (fabs((a) - (b)) > LAB_EPSILON * (scale))

/**
 * @brief Represents the LU decomposition with partial pivoting of a matrix: P * A = L * U.
 *
 * This structure stores the components of an LU decomposition, where:
 * - A is the original matrix,
 * - L is the unit lower triangular matrix,
 * - U is the upper triangular matrix,
 * - P is the row permutation: row i of P * A is row P[i] of A.
 *
 * @struct LU
 * @var LU::rows
 * Number of rows in the matrix.
 * @var LU::columns
 * Number of columns in the matrix.
 * @var LU::A
 * Pointer to a copy of the original matrix, unchanged by the decomposition (size: rows x columns).
 * @var LU::L
 * Pointer to the lower triangular matrix (size: rows x columns).
 * @var LU::U
 * Pointer to the upper triangular matrix (size: rows x columns).
 * @var LU::P
 * Row permutation (size: rows): row i of P * A is row P[i] of A.
 * @var LU::sign
 * Determinant of the permutation: +1 for an even number of row swaps, -1 for an odd number.
 */

typedef struct LU {

    int rows, columns;

    double *A;
    double *L;
    double *U;
    int *P;
    int sign;

} LU;

/**
 * @brief Represents the (thin) QR decomposition of a matrix: A = Q * R.
 *
 * This structure stores the components of a QR decomposition, where:
 * - A is the original matrix (rows >= columns),
 * - Q has orthonormal columns (Q^T * Q = I),
 * - R is upper triangular with a non-negative diagonal.
 *
 * @struct QR
 * @var QR::rows
 * Number of rows in the matrix.
 * @var QR::columns
 * Number of columns in the matrix.
 * @var QR::A
 * Pointer to a copy of the original matrix, unchanged by the decomposition (size: rows x columns).
 * @var QR::Q
 * Pointer to the matrix with orthonormal columns (size: rows x columns).
 * @var QR::R
 * Pointer to the upper triangular matrix (size: columns x columns).
 */

typedef struct QR {

    int rows, columns;

    double *A;
    double *Q;
    double *R;

} QR;

/**
 * @brief Represents the Cholesky decomposition of a matrix.
 *
 * This structure stores the components of a Cholesky decomposition, where:
 * - A is the original square matrix,
 * - L is the lower triangular matrix resulting from the decomposition,
 * - Lᵀ is the transpose of the lower triangular matrix.
 *
 * @struct Cholesky
 * @var Cholesky::size
 * Dimension of the square matrix A (size x size).
 * @var Cholesky::A
 * Pointer to a copy of the original square matrix, unchanged by the decomposition (size: size x size).
 * @var Cholesky::L
 * Pointer to the lower triangular matrix resulting from the decomposition (size: size x size).
 * @var Cholesky::L_t
 * Pointer to the transpose of the lower triangular matrix (size: size x size).
 */

typedef struct Cholesky {

    int size;

    double *A;
    double *L;
    double *L_t;

} Cholesky;

/**
 * @brief Represents the LDLT decomposition with Bunch-Kaufman pivoting of a
 * symmetric square matrix: P * A * Pᵀ = L * D * Lᵀ.
 *
 * This structure stores the components of an LDLT decomposition, where:
 * - A is the original square matrix,
 * - L is the lower triangular matrix with unit diagonal entries,
 * - D is symmetric block diagonal, with 1 x 1 and 2 x 2 blocks (a 2 x 2 block
 *   starts at k exactly when D[k + 1][k] != 0),
 * - Lᵀ is the transpose of the lower triangular matrix,
 * - P is the symmetric permutation: row i of P * A * Pᵀ is row P[i] of A, with
 *   its columns reordered the same way, i.e. (P A Pᵀ)[i][j] = A[P[i]][P[j]].
 *
 * @struct LDLT
 * @var LDLT::size
 * Dimension of the square matrix A (size x size).
 * @var LDLT::A
 * Pointer to a copy of the original square matrix, unchanged by the decomposition (size: size x size).
 * @var LDLT::L
 * Pointer to the lower triangular matrix resulting from the decomposition (size: size x size).
 * @var LDLT::D
 * Pointer to the symmetric block diagonal matrix (size: size x size).
 * @var LDLT::L_t
 * Pointer to the transpose of the lower triangular matrix (size: size x size).
 * @var LDLT::P
 * Symmetric permutation (size: size): (P A Pᵀ)[i][j] = A[P[i]][P[j]].
 */

typedef struct LDLT {

    int size;

    double *A;
    double *L;
    double *D;
    double *L_t;
    int *P;

} LDLT;

/**
 * @brief Represents the (thin) singular value decomposition of a matrix:
 * A = U * diag(S) * V_t.
 *
 * This structure stores the components of an SVD, where:
 * - A is the original matrix, of any shape,
 * - U has orthonormal columns (U^T * U = I), the left singular vectors,
 * - S holds the singular values, non-negative and in decreasing order,
 * - V_t is the transpose of V and has orthonormal rows (V_t * V_t^T = I), the
 *   right singular vectors.
 *
 * @struct SVD
 * @var SVD::rows
 * Number of rows in the matrix.
 * @var SVD::columns
 * Number of columns in the matrix.
 * @var SVD::size
 * Number of singular values: min(rows, columns).
 * @var SVD::A
 * Pointer to a copy of the original matrix, unchanged by the decomposition (size: rows x columns).
 * @var SVD::U
 * Pointer to the matrix of left singular vectors, one per column (size: rows x size).
 * @var SVD::S
 * Pointer to the singular values (a vector of size values, not a matrix).
 * @var SVD::V_t
 * Pointer to the matrix of right singular vectors, one per row (size: size x columns).
 */

typedef struct SVD {

    int rows, columns, size;

    double *A;
    double *U;
    double *S;
    double *V_t;

} SVD;

/**
 * @brief Represents the eigenvalues and eigenvectors of a SYMMETRIC matrix:
 * A = V * diag(values) * V^T.
 *
 * This structure stores the components of the decomposition, where:
 * - A is the original matrix, which must be symmetric,
 * - values holds the eigenvalues, real and in decreasing order,
 * - V is orthogonal (V^T * V = I): column k is the eigenvector of values[k].
 *
 * @struct SymmetricEigen
 * @var SymmetricEigen::size
 * Dimension of the matrix.
 * @var SymmetricEigen::A
 * Pointer to a copy of the original matrix, unchanged by the decomposition (size: size x size).
 * @var SymmetricEigen::values
 * Pointer to the eigenvalues (a vector of size values, not a matrix).
 * @var SymmetricEigen::V
 * Pointer to the matrix of eigenvectors, one per column (size: size x size).
 */

typedef struct SymmetricEigen {

    int size;

    double *A;
    double *values;
    double *V;

} SymmetricEigen;

/* LDLT_decomposition.c */

/**
 * @brief Allocates and initializes an LDLT decomposition structure.
 *
 * This function creates an LDLT decomposition structure for a given matrix A
 * and initializes its components (A, L, D, Lᵀ and P). The input matrix A is copied
 * into the structure, the matrices L, D, and Lᵀ are initialized to zero, and P to
 * the identity permutation.
 *
 * @param A Pointer to the input square matrix (size: size x size).
 * @param size Dimension of the square matrix A (must be positive).
 *
 * @return Pointer to the LDLT structure on success, or NULL on failure due to
 *         invalid dimensions or memory allocation errors.
 */

LDLT *create_LDLT(const double *A, int size);

/**
 * @brief Performs LDLT decomposition with Bunch-Kaufman pivoting: P * A * Pᵀ = L * D * Lᵀ.
 *
 * This function decomposes a symmetric square matrix A into:
 * - P: a symmetric permutation (row i of P * A * Pᵀ is row P[i] of A, with its
 *   columns reordered the same way),
 * - L: a lower triangular matrix with unit diagonal,
 * - D: a symmetric block diagonal matrix with 1 x 1 and 2 x 2 blocks (a 2 x 2
 *   block starts at k exactly when D[k + 1][k] != 0),
 * - Lᵀ: the transpose of L.
 *
 * Rows and columns are swapped together, and 2 x 2 pivots are used when no
 * diagonal entry is large enough, so the decomposition is stable for every
 * symmetric matrix, definite or not (e.g. [[0, 1], [1, 0]]). det(A) = det(D).
 * A singular matrix is decomposed too: D then has a zero 1 x 1 block for each
 * column found negligible (at most LAB_EPSILON times the largest |A[i][j]|).
 *
 * The function checks that the input matrix is symmetric (LAB_NOT_EQUAL, relative
 * to the largest |A[i][j]|) before performing the decomposition.
 *
 * @param A Pointer to the input square matrix (size: size x size).
 * @param size Dimension of the square matrix A (must be positive).
 *
 * @return Pointer to the LDLT structure containing A, L, D, Lᵀ and P on success,
 *         or NULL on failure due to invalid dimensions, a NaN or infinite entry,
 *         non-symmetric matrix, or memory allocation errors.
 */

LDLT *LDLT_decomposition(const double *A, int size);

/**
 * @brief Solves A * x = b with an LDLT decomposition already computed:
 * P * A * P^T = L * D * L^T.
 *
 * The factors are not modified: decompose A once, then call this function for each b.
 * It costs O(n^2) operations, against O(n^3) for the decomposition.
 * A is symmetric, not necessarily positive definite.
 *
 * With y = P * x, A * x = b becomes L * D * L^T * y = P * b. So, in this order: solve
 * L * z = P * b, then D * w = z (one or two unknowns at a time, since D is made of 1 x 1
 * and 2 x 2 blocks), then L^T * y = w, and put the entries back in place: x[P[i]] = y[i].
 *
 * @param factors Pointer to a structure returned by LDLT_decomposition
 *                (not by create_LDLT, which does not compute the factors).
 * @param b Pointer to the right-hand side (size: size).
 *
 * @return Pointer to the solution x (size: size), to be freed by the caller, or NULL on
 *         failure due to a null pointer, a NaN or infinite entry in b, a singular matrix
 *         (a zero block in D), a result too large for a double, or memory allocation errors.
 */

double *LDLT_solve(const LDLT *factors, const double *b);

/**
 * @brief Frees all memory associated with an LDLT decomposition structure.
 *
 * This function releases the memory allocated for the matrices A, L, D, Lᵀ and
 * the permutation P, as well as the LDLT structure itself.
 *
 * @param LDLT_decomposition Pointer to the LDLT structure to free.
 */

void LDLT_free(LDLT *LDLT_decomposition);

/* Cholesky_decomposition.c */

/**
 * @brief Allocates and initializes a Cholesky decomposition structure.
 *
 * This function creates a Cholesky decomposition structure for a given matrix A
 * and initializes its components (A, L, and Lᵀ). The input matrix A is copied into
 * the structure, and the matrices L and Lᵀ are initialized to zero.
 *
 * @param A Pointer to the input square matrix (size: size x size).
 * @param size Dimension of the square matrix A (must be positive).
 *
 * @return Pointer to the Cholesky structure on success, or NULL on failure due to
 *         invalid dimensions or memory allocation errors.
 */

Cholesky *create_Cholesky(const double *A, int size);

/**
 * @brief Performs Cholesky decomposition on a symmetric positive-definite matrix.
 *
 * This function decomposes a symmetric positive-definite matrix A into a lower triangular matrix L
 * such that A = L * Lᵀ. The resulting matrices L and Lᵀ are stored in the Cholesky structure.
 *
 * The function checks if the input matrix is symmetric (up to LAB_NOT_EQUAL) and positive definite before performing the decomposition.
 *
 * @param A Pointer to the input square matrix (size: size x size).
 * @param size Dimension of the square matrix A (must be positive).
 *
 * @return Pointer to the Cholesky structure containing matrices A, L, and Lᵀ on success,
 *         or NULL on failure due to invalid dimensions, a NaN or infinite entry, non-symmetric matrix,
 *         non-positive definite matrix, or memory allocation errors.
 */

Cholesky *Cholesky_decomposition(const double *A, int size);

/**
 * @brief Solves A * x = b with a Cholesky decomposition already computed: A = L * L^T.
 *
 * The factors are not modified: decompose A once, then call this function for each b.
 * It costs O(n^2) operations, against O(n^3) for the decomposition.
 * A is symmetric positive definite, so it is never singular.
 *
 * A * x = b becomes L * (L^T * x) = b: solve L * y = b, then L^T * x = y.
 *
 * @param factors Pointer to a structure returned by Cholesky_decomposition
 *                (not by create_Cholesky, which does not compute the factors).
 * @param b Pointer to the right-hand side (size: size).
 *
 * @return Pointer to the solution x (size: size), to be freed by the caller, or NULL on
 *         failure due to a null pointer, a NaN or infinite entry in b, a
 *         result too large for a double, or memory allocation errors.
 */

double *Cholesky_solve(const Cholesky *factors, const double *b);

/**
 * @brief Frees all memory associated with a Cholesky decomposition structure.
 *
 * This function releases the memory allocated for the matrices A, L, and Lᵀ,
 * as well as the Cholesky structure itself.
 *
 * @param Cholesky_decomposition Pointer to the Cholesky structure to free.
 */

void Cholesky_free(Cholesky *Cholesky_decomposition);
    
/* generate_matrix.c */

/**
 * @brief Generates a matrix with random double values in [0, 100).
 *
 * This function creates a matrix of size rows x columns, where each element
 * is a uniformly distributed random double value in the range [0, 100).
 *
 * The values come from a generator private to the library (SplitMix64): the C
 * library's rand() is neither seeded nor consumed, so a program that uses
 * srand()/rand() itself keeps its own random sequence. The generator is seeded
 * once, on the first call: with the LAB_SEED environment variable if it is set
 * (reproducible runs, e.g. LAB_SEED=42 ./program; the same seed gives the same
 * matrices on every platform), otherwise with the current time. Later calls
 * continue the same sequence, so two matrices generated in a row are different.
 * The generator state is shared: do not call this function from several threads
 * at once.
 *
 * @param rows Number of rows in the matrix (must be positive).
 * @param columns Number of columns in the matrix (must be positive).
 *
 * @return Pointer to the generated matrix on success, or NULL on failure due to invalid dimensions
 *         or memory allocation errors.
 */

double *generate_matrix_double (int rows, int columns);

/**
 * @brief Generates an identity matrix of given dimension.
 *
 * This function creates a square identity matrix of size dimension x dimension,
 * where all diagonal elements are 1.0 and all off-diagonal elements are 0.0.
 *
 * @param dimension Dimension of the identity matrix (must be positive).
 *
 * @return Pointer to the generated identity matrix on success, or NULL on failure due to invalid dimension
 *         or memory allocation errors.
 */

double *generate_identity_matrix (int dimension);

/* sequential_matrix_product.c */

/**
 * @brief Computes the product of two matrices P and Q sequentially.
 *
 * This function calculates the matrix product C = P * Q, where P is of size
 * P_rows x P_columns and Q is of size Q_rows x Q_columns. The computation is
 * performed sequentially without parallelization.
 *
 * @param P Pointer to the first input matrix (size: P_rows x P_columns).
 * @param P_rows Number of rows in matrix P (must be positive).
 * @param P_columns Number of columns in matrix P (must equal Q_rows).
 * @param Q Pointer to the second input matrix (size: Q_rows x Q_columns).
 * @param Q_rows Number of rows in matrix Q (must equal P_columns).
 * @param Q_columns Number of columns in matrix Q (must be positive).
 *
 * @return Pointer to the resulting matrix (size: P_rows x Q_columns) on success,
 *         or NULL on failure due to invalid dimensions, null pointers, or memory allocation errors.
 */

double *sequential_matrix_product(const double *P, int P_rows, int P_columns, const double *Q, int Q_rows, int Q_columns);

/* sequential_vector_matrix_product.c */

/**
 * @brief Computes the product of a matrix A and a vector X sequentially.
 *
 * This function calculates the vector result = A * X, where A is a matrix
 * and X is a vector. The computation is performed sequentially without parallelization.
 *
 * @param A Pointer to the input matrix (size: A_rows x A_columns).
 * @param A_rows Number of rows in the matrix A (must be positive).
 * @param A_columns Number of columns in the matrix A (must equal dimension).
 * @param X Pointer to the input vector (size: dimension).
 * @param dimension Dimension of the vector X (must equal A_columns).
 *
 * @return Pointer to the resulting vector (size: A_rows) on success,
 *         or NULL on failure due to invalid dimensions, null pointers, or memory allocation errors.
 */

double *sequential_vector_matrix_product(const double *A, int A_rows, int A_columns, const double *X, int dimension);

/* parallel_vector_matrix_product.c */

/**
 * @brief Computes the product of a matrix A and a vector X in parallel using OpenMP.
 *
 * This function calculates the vector result = A * X, where A is a matrix
 * and X is a vector. The computation is parallelized using OpenMP to improve performance.
 *
 * @param A Pointer to the input matrix (size: A_rows x A_columns).
 * @param A_rows Number of rows in the matrix A (must be positive).
 * @param A_columns Number of columns in the matrix A (must equal dimension).
 * @param X Pointer to the input vector (size: dimension).
 * @param dimension Dimension of the vector X (must equal A_columns).
 *
 * @return Pointer to the resulting vector (size: A_rows) on success,
 *         or NULL on failure due to invalid dimensions, null pointers, or memory allocation errors.
 */

double *parallel_vector_matrix_product(const double *A, int A_rows, int A_columns, const double *X, int dimension);

/* parallel_matrix_product.c */

/**
 * @brief Computes the product of two matrices P and Q in parallel using OpenMP.
 *
 * This function calculates the matrix product C = P * Q using parallelization
 * to improve performance. Each element of the resulting matrix is computed
 * by summing the products of corresponding elements from rows of P and columns of Q.
 *
 * @param P Pointer to the first input matrix (size: P_rows x P_columns).
 * @param P_rows Number of rows in matrix P (must be positive).
 * @param P_columns Number of columns in matrix P (must equal Q_rows).
 * @param Q Pointer to the second input matrix (size: Q_rows x Q_columns).
 * @param Q_rows Number of rows in matrix Q (must equal P_columns).
 * @param Q_columns Number of columns in matrix Q (must be positive).
 *
 * @return Pointer to the resulting matrix (size: P_rows x Q_columns) on success,
 *         or NULL on failure due to invalid dimensions, null pointers, or memory allocation errors.
 */

double *parallel_matrix_product(const double *P, int P_rows, int P_columns, const double *Q, int Q_rows, int Q_columns);

/* vector_operations.c */

/**
 * @brief Computes the element-wise addition of two vectors X and Y.
 *
 * This function calculates the vector result = X + Y, where X and Y are vectors
 * of the same dimension.
 *
 * @param X Pointer to the first input vector (size: dimension).
 * @param Y Pointer to the second input vector (size: dimension).
 * @param dimension Dimension of the vectors (must be positive).
 *
 * @return Pointer to the resulting vector on success, or NULL on failure due to invalid dimension,
 *         null pointers, or memory allocation errors.
 */

double *vectors_addition(const double *X, const double *Y, int dimension);

/**
 * @brief Computes the element-wise subtraction of two vectors, X - Y.
 *
 * This function calculates the vector result = X - Y, where X and Y are vectors
 * of the same dimension.
 *
 * @param X Pointer to the first input vector (size: dimension).
 * @param Y Pointer to the second input vector (size: dimension).
 * @param dimension Dimension of the vectors (must be positive).
 *
 * @return Pointer to the resulting vector on success, or NULL on failure due to invalid dimension,
 *         null pointers, or memory allocation errors.
 */

double *vectors_subtraction(const double *X, const double *Y, int dimension);

/**
 * @brief Multiplies a vector X by a scalar value.
 *
 * This function calculates the vector result = scalar * X.
 *
 * @param X Pointer to the input vector (size: dimension).
 * @param dimension Dimension of the vector (must be positive).
 * @param scalar Scalar value to multiply each element by.
 *
 * @return Pointer to the resulting vector on success, or NULL on failure due to invalid dimension,
 *         a null pointer, or memory allocation errors.
 */

double *vector_scalar_multiplication(const double *X, int dimension, double scalar);

/**
 * @brief Computes the element-wise (Hadamard) product of two vectors X and Y.
 *
 * This function calculates the vector result = X .* Y, where .* denotes
 * element-wise multiplication: result[i] = X[i] * Y[i]. For the scalar
 * (dot) product, which returns a number, see dot_product.
 *
 * @param X Pointer to the first input vector (size: dimension).
 * @param Y Pointer to the second input vector (size: dimension).
 * @param dimension Dimension of the vectors (must be positive).
 *
 * @return Pointer to the resulting vector on success, or NULL on failure due to invalid dimension,
 *         null pointers, or memory allocation errors.
 */

double *vectors_hadamard_product(const double *X, const double *Y, int dimension);

/**
 * @brief Computes the scalar (dot) product of two vectors X and Y.
 *
 * This function calculates X . Y = sum of X[i] * Y[i] for i = 0 .. dimension - 1.
 *
 * @param X Pointer to the first input vector (size: dimension).
 * @param Y Pointer to the second input vector (size: dimension).
 * @param dimension Dimension of the vectors (must be positive).
 *
 * @return The dot product on success, or NAN on failure due to invalid dimension
 *         or null pointers (a dot product can be negative, so -1 is not an error value).
 *         Test with isnan().
 */

double dot_product(const double *X, const double *Y, int dimension);

/**
 * @brief Computes the cross product of two 3-dimensional vectors X and Y.
 *
 * This function calculates the vector result = X x Y, where x denotes
 * the cross product. It assumes that both input vectors are 3-dimensional.
 *
 * @param X Pointer to the first input vector (size: 3).
 * @param Y Pointer to the second input vector (size: 3).
 *
 * @return Pointer to the resulting vector (size: 3) on success, or NULL on failure due to null pointers
 *         or memory allocation errors.
 */

double *vector_product(const double *X, const double *Y);

/**
 * @brief Computes the Euclidean norm (length) of a given vector X.
 *
 * This function calculates the norm ||X|| = sqrt(X_1^2 + X_2^2 + ... + X_n^2),
 * where n is the dimension of the vector.
 *
 * @param X Pointer to the input vector (size: dimension).
 * @param dimension Dimension of the vector (must be positive).
 *
 * @return The Euclidean norm of the vector on success, or -1.0 on failure due to invalid dimension
 *         or null pointers.
 */

double vector_norm(const double *X, int dimension);

/* matrix_operations.c */

/**
 * @brief Adds two matrices A and B of the same size (rows x columns).
 *
 * This function computes the element-wise sum of two matrices A and B
 * and stores the result in a new matrix.
 *
 * @param A Pointer to the first input matrix (size: rows x columns).
 * @param B Pointer to the second input matrix (size: rows x columns).
 * @param rows Number of rows in the matrices (must be positive).
 * @param columns Number of columns in the matrices (must be positive).
 *
 * @return Pointer to the resulting matrix on success, or NULL on failure due to invalid dimensions,
 *         null pointers, or memory allocation errors.
 */

double *matrices_addition(const double *A, const double *B, int rows, int columns);

/**
 * @brief Subtracts matrix B from matrix A (A - B), both of the same size (rows x columns).
 *
 * This function computes the element-wise difference A - B of two matrices
 * and stores the result in a new matrix.
 *
 * @param A Pointer to the first input matrix (size: rows x columns).
 * @param B Pointer to the second input matrix (size: rows x columns).
 * @param rows Number of rows in the matrices (must be positive).
 * @param columns Number of columns in the matrices (must be positive).
 *
 * @return Pointer to the resulting matrix on success, or NULL on failure due to invalid dimensions,
 *         null pointers, or memory allocation errors.
 */

double *matrices_subtraction(const double *A, const double *B, int rows, int columns);

/**
 * @brief Multiplies a matrix A by a scalar value.
 *
 * This function multiplies each element of a matrix A by a given scalar value
 * and stores the result in a new matrix.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive).
 * @param columns Number of columns in the matrix (must be positive).
 * @param scalar Scalar value to multiply each element by.
 *
 * @return Pointer to the resulting matrix on success, or NULL on failure due to invalid dimensions,
 *         null pointers, or memory allocation errors.
 */

double *matrix_scalar_multiplication(const double *A, int rows, int columns, double scalar);

/**
 * @brief Computes the transpose of a given matrix A.
 *
 * This function creates a new matrix that is the transpose of the input matrix A.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the input matrix (must be positive).
 * @param columns Number of columns in the input matrix (must be positive).
 *
 * @return Pointer to the transposed matrix on success, or NULL on failure due to invalid dimensions,
 *         null pointers, or memory allocation errors.
 */

double *matrix_transpose(const double *A, int rows, int columns);

/**
 * @brief Computes the trace of a square matrix A.
 *
 * The trace is defined as the sum of the diagonal elements of a square matrix.
 *
 * @param A Pointer to the input square matrix (size: dimension x dimension).
 * @param dimension Dimension of the square matrix (must be positive).
 *
 * @return The trace of the matrix on success, or NAN on failure due to invalid dimensions
 *         or null pointers (test with isnan(): -1.0 is a valid trace).
 */

double matrix_trace(const double *A, int dimension);

/**
 * @brief Computes the 1-norm of a given matrix A.
 *
 * The 1-norm is defined as the maximum absolute column sum of a matrix.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the input matrix (must be positive).
 * @param columns Number of columns in the input matrix (must be positive).
 *
 * @return The 1-norm of the matrix on success (NaN if A has a NaN entry), or -1.0 on failure
 *         due to invalid dimensions or null pointers.
 */

double matrix_norm(const double *A, int rows, int columns);

/**
 * @brief Computes the Frobenius norm of a given matrix A.
 *
 * The Frobenius norm is defined as the square root of the sum of squares
 * of all elements in a matrix.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the input matrix (must be positive).
 * @param columns Number of columns in the input matrix (must be positive).
 *
 * @return The Frobenius norm of the matrix on success (NaN if A has a NaN entry), or -1.0 on
 *         failure due to invalid dimensions or null pointers.
 */

double frobenius_norm(const double *A, int rows, int columns);

/**
 * @brief Computes the determinant of a square matrix A using LU decomposition.
 *
 * This function calculates the determinant by performing LU decomposition (P * A = L * U)
 * and multiplying the diagonal elements of U (the diagonal of L is all ones) by the
 * sign of the permutation P. The product cannot overflow or underflow on the way: only the
 * determinant itself can be out of the range of a double, which is common for large
 * matrices (0.1 * I has a determinant of 1e-400 in dimension 400). It is then +-INFINITY
 * if it is too large, and 0.0 if it is too small. So 0.0 does not prove that a large
 * matrix is singular: use matrix_rank or matrix_condition_number for that.
 *
 * @param A Pointer to the input square matrix (size: rows x rows).
 * @param rows Number of rows in the square matrix (must equal columns and be positive).
 * @param columns Number of columns in the square matrix (must equal rows and be positive).
 *
 * @return The determinant of the matrix on success (+-INFINITY or 0.0 if it is out of the range
 *         of a double), 0.0 for a singular matrix (LU_decomposition sets a pivot to exactly 0
 *         when it is at most LAB_EPSILON times the largest |A[i][j]|),
 *         or NAN on failure due to invalid dimensions, null pointers, or LU decomposition failure
 *         (e.g. a NaN or infinite entry). Test with isnan().
 */

double matrix_determinant(const double *A, int rows, int columns);

/**
 * @brief Computes the eigenvalues of a square matrix with the shifted QR algorithm.
 *
 * The matrix is copied and first reduced to upper Hessenberg form (zeros below the
 * first subdiagonal; tridiagonal if A is symmetric) by Householder reflections,
 * once, in O(n^3). It is then repeatedly replaced by Q^T H Q (one QR step with a
 * Wilkinson shift), which keeps its eigenvalues and its Hessenberg form, so each
 * step costs O(n^2) and the whole computation O(n^3).
 * Each time every entry left of the diagonal in the last active row is at most
 * tol times the largest |A[i][j]| in absolute value, that diagonal entry is an
 * eigenvalue and the row is set aside (deflation). The tolerance is relative, so
 * multiplying A by any nonzero factor multiplies the eigenvalues by that factor
 * and nothing else (an absolute tolerance returned the diagonal of a matrix whose
 * entries were all below tol). Singular matrices and eigenvalues of opposite signs (e.g. 1
 * and -1) are handled.
 *
 * Only real eigenvalues can be found: a matrix with complex eigenvalues (e.g. a
 * rotation) does not converge and gives NULL. The same can happen to a non-symmetric
 * matrix whose eigenvalues are real but repeated: rounding errors can turn a repeated
 * eigenvalue into a pair of complex ones with a tiny imaginary part. When it succeeds,
 * repeated eigenvalues are also less accurate (about 1e-5 instead of 1e-10 in our trials).
 * Symmetric matrices do not have this problem. The eigenvalues are returned in the order
 * they appear on the diagonal, not sorted.
 *
 * The eigenvectors are not computed: for a symmetric matrix, see
 * SymmetricEigen_decomposition.
 *
 * @param A Pointer to the input square matrix (size: rows x columns).
 * @param rows Number of rows in the input matrix (must be positive and equal to columns).
 * @param columns Number of columns in the input matrix (must be positive and equal to rows).
 * @param max_iter Maximum total number of QR steps (must not be negative).
 * @param tol Relative tolerance: an entry left of the diagonal counts as zero when its absolute value
 *            is at most tol times the largest |A[i][j]| (must be positive, e.g. 1e-12).
 *
 * @return Pointer to an array of rows eigenvalues on success, or NULL on failure due to invalid dimensions,
 *         a non-square matrix, a negative max_iter, a non-positive tol, null pointers, a NaN or infinite entry,
 *         memory allocation errors, or no convergence within max_iter steps (complex eigenvalues, for instance).
 */

double *matrix_eigenvalues(const double *A, int rows, int columns, int max_iter, double tol);

/**
 * @brief Solves a lower triangular system Lc = b using forward substitution.
 *
 * This function computes the solution vector c such that Lc = b for a lower triangular matrix L.
 *
 * @param L Pointer to the lower triangular matrix (size: d x d).
 * @param d Dimension of the square matrix L and vector b (must be positive).
 * @param b Pointer to the right-hand side vector b (size: d).
 *
 * @return Pointer to the solution vector c on success, or NULL on failure due to invalid dimensions,
 *         null pointers, singular matrix detection (a diagonal entry at most LAB_EPSILON times
 *         the largest absolute value of the matrix), or memory allocation errors.
 */

double *forward_substitution(const double *L, int d, const double *b);

/**
 * @brief Solves an upper triangular system Ux = c using backward substitution.
 *
 * This function computes the solution vector x such that Ux = c for an upper triangular matrix U.
 *
 * @param U Pointer to the upper triangular matrix (size: d x d).
 * @param d Dimension of the square matrix U and vector c (must be positive).
 * @param c Pointer to the right-hand side vector c (size: d).
 *
 * @return Pointer to the solution vector x on success, or NULL on failure due to invalid dimensions,
 *         null pointers, singular matrix detection (a diagonal entry at most LAB_EPSILON times
 *         the largest absolute value of the matrix), or memory allocation errors.
 */

double *backward_substitution(const double *U, int d, const double *c);

/**
 * @brief Solves a linear system Ax = b using LU decomposition.
 *
 * This function computes the solution vector x for a square matrix A and right-hand side vector b
 * by performing LU decomposition (P * A = L * U) and solving Ly = Pb followed by Ux = y.
 * The decomposition is not kept: to solve several systems with the same A, call
 * LU_decomposition once, then LU_solve for each b.
 *
 * @param A Pointer to the square matrix A (size: d x d).
 * @param b Pointer to the right-hand side vector b (size: d).
 * @param d Dimension of the square matrix A and vector b (must be positive).
 *
 * @return Pointer to the solution vector x on success, or NULL on failure due to invalid dimensions,
 *         null pointers, a NaN or infinite entry in A or b, LU decomposition failure, a singular
 *         matrix (see LU_solve for a rare false alarm), a result too large for a double, or
 *         memory allocation errors.
 */

double *solve_LU_system(const double *A, const double *b, int d);

/**
 * @brief Computes the inverse of a square matrix A using LU decomposition.
 *
 * This function calculates the inverse of a square matrix A by solving multiple systems
 * Ax_i = e_i, where e_i are columns of the identity matrix. The result is stored in a new matrix.
 *
 * @param A Pointer to the square matrix A (size: d x d).
 * @param d Dimension of the square matrix A (must be positive).
 *
 * @return Pointer to the inverse matrix on success, or NULL on failure due to invalid dimensions,
 *         null pointers, LU decomposition failure, a singular matrix (see LU_solve for a rare
 *         false alarm), a result too large for a double, or memory allocation errors.
 */

double *matrix_inverse(const double *A, int d);

/**
 * @brief Checks if a square matrix H has converged based on a given tolerance.
 *
 * This function verifies whether all elements below the main diagonal are at most
 * tol in absolute value. It assumes H is a square matrix. Unlike the rest of the
 * library, tol is absolute here: scale it by the size of the entries of H if needed.
 * A NaN below the diagonal counts as not converged.
 * (matrix_eigenvalues does not use this function.)
 *
 * @param H Pointer to the square matrix (size: n x n).
 * @param n Dimension of the square matrix (must be positive).
 * @param tol Absolute tolerance for the convergence check (must be positive).
 *
 * @return 1 if converged, 0 if not converged, or -1 on failure due to invalid dimensions,
 *         null pointers, or an invalid tolerance (zero, negative or NaN).
 */

int has_converged(const double *H, int n, double tol);

/* LU_decomposition.c */

/**
 * @brief Allocates and initializes an LU decomposition structure.
 *
 * This function creates an LU decomposition structure for a given square matrix A
 * and initializes its components (A, L, U, P and sign). P starts as the identity
 * permutation and sign as +1.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive and equal to columns).
 * @param columns Number of columns in the matrix (must be positive and equal to rows).
 *
 * @return Pointer to the LU structure containing L, U, P and A on success,
 *         or NULL on failure due to invalid or non-square dimensions or memory allocation errors.
 */

LU *create_LU(const double *A, int rows, int columns);

/**
 * @brief Performs LU decomposition with partial pivoting: P * A = L * U.
 *
 * This function decomposes a square matrix A into a unit lower triangular matrix L
 * and an upper triangular matrix U such that P * A = L * U, where P is the row
 * permutation stored in the structure (row i of P * A is row P[i] of A).
 * At each step, the row with the largest entry in the current column is used as
 * the pivot, so every |L[i][j]| <= 1 and any invertible matrix can be decomposed.
 *
 * A singular matrix is decomposed too. When every candidate pivot of a column is at
 * most LAB_EPSILON times the largest |A[i][j]|, that pivot is set to exactly 0: the
 * determinant is then 0 and the substitutions report the singularity. The test is
 * relative, so multiplying A by any nonzero factor does not change the outcome.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive and equal to columns).
 * @param columns Number of columns in the matrix (must be positive and equal to rows).
 *
 * @return Pointer to the LU structure containing L, U, P and sign on success,
 *         or NULL on failure due to invalid or non-square dimensions, a NaN or infinite
 *         entry in A, an overflow during the elimination, or memory allocation errors.
 */

LU *LU_decomposition(const double *A, int rows, int columns);

/**
 * @brief Performs LU decomposition with partial pivoting (P * A = L * U) using OpenMP.
 *
 * Same decomposition as LU_decomposition, with the update of the rows below each
 * pivot shared between threads. The result is bit-identical to LU_decomposition.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive and equal to columns).
 * @param columns Number of columns in the matrix (must be positive and equal to rows).
 *
 * @return Pointer to the LU structure containing L, U, P and sign on success,
 *         or NULL on failure due to invalid or non-square dimensions, a NaN or infinite
 *         entry in A, an overflow during the elimination, or memory allocation errors.
 */

LU *LU_decomposition_parallel(const double *A, int rows, int columns);

/**
 * @brief Solves A * x = b with an LU decomposition already computed: P * A = L * U.
 *
 * The factors are not modified: decompose A once, then call this function for each b.
 * It costs O(n^2) operations, against O(n^3) for the decomposition.
 *
 * A * x = b becomes L * (U * x) = P * b: solve L * y = P * b, then U * x = y.
 *
 * Known limit: U counts as singular when a diagonal entry is at most LAB_EPSILON times the
 * largest |U[i][j]|. In very rare matrices, the entries of U double at every step of the
 * elimination, so an invertible matrix is refused from about 35 x 35. The classic example
 * (Wilkinson) has ones on the diagonal and in the last column, and -1 below the diagonal.
 * QR_solve has no such growth and solves these systems.
 *
 * @param factors Pointer to a structure returned by LU_decomposition or LU_decomposition_parallel
 *                (not by create_LU, which does not compute the factors).
 * @param b Pointer to the right-hand side (size: rows).
 *
 * @return Pointer to the solution x (size: rows), to be freed by the caller, or NULL on
 *         failure due to a null pointer, a NaN or infinite entry in b, a singular matrix,
 *         a result too large for a double, or memory allocation errors.
 */

double *LU_solve(const LU *factors, const double *b);

/**
 * @brief Frees all memory associated with an LU decomposition structure.
 *
 * This function releases the memory allocated for A, L, U and P,
 * as well as the LU structure itself.
 *
 * @param LU_decomposition Pointer to the LU structure to free.
 */

void LU_free(LU *LU_decomposition);

/* QR_decomposition.c */

/**
 * @brief Allocates and initializes a QR decomposition structure.
 *
 * This function creates a QR decomposition structure for a given matrix A
 * and initializes its components (Q, R, and A).
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive and at least columns).
 * @param columns Number of columns in the matrix (must be positive).
 *
 * @return Pointer to the QR structure containing Q, R, and A matrices on success,
 *         or NULL on failure due to invalid dimensions (including rows < columns)
 *         or memory allocation errors.
 */

QR *create_QR(const double *A, int rows, int columns);

/**
 * @brief Performs QR decomposition on a given matrix using Householder reflections.
 *
 * This function decomposes a matrix A (rows >= columns) into a matrix Q with
 * orthonormal columns and an upper triangular matrix R such that A = Q * R
 * (thin QR). Householder reflections keep Q orthonormal to machine precision
 * even when A is ill-conditioned. The diagonal of R is non-negative.
 *
 * A rank-deficient matrix (a column that depends on the previous ones, or a
 * zero column) is decomposed too: the matching diagonal entry of R is then
 * zero or close to it, and Q is still orthonormal. QR->A keeps the original matrix.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive and at least columns).
 * @param columns Number of columns in the matrix (must be positive).
 *
 * @return Pointer to the QR structure containing Q and R matrices on success,
 *         or NULL on failure due to invalid dimensions (including rows < columns),
 *         a NaN or infinite entry, or memory allocation errors.
 */

QR *QR_decomposition(const double *A, int rows, int columns);

/**
 * @brief Performs QR decomposition with Householder reflections using OpenMP.
 *
 * Same decomposition as QR_decomposition (A = Q * R, thin QR, non-negative
 * diagonal of R, rank-deficient matrices accepted), with each reflection
 * applied to blocks of columns shared between threads. The result is
 * bit-identical to QR_decomposition.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive and at least columns).
 * @param columns Number of columns in the matrix (must be positive).
 *
 * @return Pointer to the QR structure containing Q and R matrices on success,
 *         or NULL on failure due to invalid dimensions (including rows < columns),
 *         a NaN or infinite entry, or memory allocation errors.
 */

QR *QR_decomposition_parallel(const double *A, int rows, int columns);

/**
 * @brief Solves A * x = b in the least squares sense with a QR decomposition already
 * computed: A = Q * R.
 *
 * The factors are not modified: decompose A once, then call this function for each b.
 * It costs O(rows * columns) operations, against O(rows * columns^2) for the decomposition.
 *
 * If A is square, x is the solution. If A has more rows than columns, x minimises the
 * 2-norm of A * x - b. In both cases, x is the solution of R * x = Q^T * b: the columns
 * of Q span everything A can reach, and Q^T * b holds the coordinates of the
 * projection of b on them.
 *
 * The columns of A must be independent: a diagonal entry of R at most LAB_EPSILON times
 * the largest |R[i][j]| is refused as singular. solve_least_squares accepts dependent
 * columns, and matrices with more columns than rows.
 *
 * @param factors Pointer to a structure returned by QR_decomposition or QR_decomposition_parallel
 *                (not by create_QR, which does not compute the factors).
 * @param b Pointer to the right-hand side (size: rows).
 *
 * @return Pointer to the solution x (size: columns), to be freed by the caller, or NULL on
 *         failure due to a null pointer, a NaN or infinite entry in b, dependent
 *         columns, a result too large for a double, or memory allocation errors.
 */

double *QR_solve(const QR *factors, const double *b);

/**
 * @brief Frees all memory associated with a QR decomposition structure.
 *
 * This function releases the memory allocated for the matrices Q, R, and A,
 * as well as the QR structure itself.
 *
 * @param QR_decomposition Pointer to the QR structure to free.
 */

void QR_free(QR *QR_decomposition);

/* SVD_decomposition.c */

/**
 * @brief Allocates and initializes an SVD structure.
 *
 * This function creates an SVD structure for a given matrix A of any shape. It
 * allocates memory for U, S and V_t and copies the input matrix A into the
 * structure. U, S and V_t are filled by SVD_decomposition, not here.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive).
 * @param columns Number of columns in the matrix (must be positive).
 *
 * @return Pointer to the SVD structure on success, or NULL on failure due to
 *         invalid dimensions, a null pointer, or memory allocation errors.
 */

SVD *create_SVD(const double *A, int rows, int columns);

/**
 * @brief Computes the (thin) singular value decomposition A = U * diag(S) * V_t.
 *
 * A can have any shape and any rank. With size = min(rows, columns), U has
 * orthonormal columns, V_t has orthonormal rows, and the singular values S are
 * non-negative and sorted in decreasing order. The method is a Householder QR
 * decomposition followed by one-sided Jacobi rotations.
 *
 * The singular values are returned as computed: those of a singular matrix are
 * zero or of the order of the rounding errors (about 1e-16 * S[0]). The rank of A is
 * the number of singular values greater than LAB_EPSILON * S[0], its condition
 * number is S[0] / S[size - 1], and its 2-norm is S[0]. The singular vectors are
 * unique only up to their signs (and up to a rotation when singular values are
 * equal). SVD->A keeps the original matrix.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive).
 * @param columns Number of columns in the matrix (must be positive).
 *
 * @return Pointer to the SVD structure containing U, S and V_t on success, or NULL
 *         on failure due to invalid dimensions, a null pointer, a NaN or infinite
 *         entry, a singular value too large for a double, no convergence (not
 *         expected in practice), or memory allocation errors.
 */

SVD *SVD_decomposition(const double *A, int rows, int columns);

/**
 * @brief Computes the (thin) singular value decomposition using OpenMP.
 *
 * Same decomposition as SVD_decomposition (A = U * diag(S) * V_t, any shape and any
 * rank), with the rotations of independent pairs of rows shared between threads. The
 * result is bit-identical to SVD_decomposition.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive).
 * @param columns Number of columns in the matrix (must be positive).
 *
 * @return Pointer to the SVD structure containing U, S and V_t on success, or NULL
 *         on failure due to invalid dimensions, a null pointer, a NaN or infinite
 *         entry, a singular value too large for a double, no convergence (not
 *         expected in practice), or memory allocation errors.
 */

SVD *SVD_decomposition_parallel(const double *A, int rows, int columns);

/**
 * @brief Frees all memory associated with an SVD structure.
 *
 * This function releases the memory allocated for A, U, S and V_t, as well as
 * the SVD structure itself.
 *
 * @param SVD_decomposition Pointer to the SVD structure to free (NULL is accepted).
 */

void SVD_free(SVD *SVD_decomposition);

/* SVD_applications.c */

/**
 * @brief Computes the numerical rank of a matrix.
 *
 * The rank is the number of singular values greater than LAB_EPSILON times the
 * largest one. The result does not depend on the scale of the matrix.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive).
 * @param columns Number of columns in the matrix (must be positive).
 *
 * @return The rank, between 0 (all-zero matrix) and min(rows, columns), or -1 on
 *         failure due to invalid dimensions, a null pointer, a NaN or infinite
 *         entry, or a failure of the SVD.
 */

int matrix_rank(const double *A, int rows, int columns);

/**
 * @brief Computes the condition number of a matrix in the 2-norm.
 *
 * This is the ratio between the largest and the smallest singular values. It is at
 * least 1, and tells how much solving A * x = b can amplify errors: with a condition
 * number of 10^k, about k of the 16 digits of a double are lost.
 *
 * No threshold is applied. A singular matrix gives INFINITY if its smallest singular
 * value is exactly 0, but rounding errors usually make it a huge finite number (about
 * 1e16) instead. Beyond 1 / LAB_EPSILON, matrix_rank considers that A does not have
 * full rank.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive).
 * @param columns Number of columns in the matrix (must be positive).
 *
 * @return The condition number (INFINITY if the smallest singular value is 0), or
 *         -1.0 on failure due to invalid dimensions, a null pointer, a NaN or
 *         infinite entry, or a failure of the SVD.
 */

double matrix_condition_number(const double *A, int rows, int columns);

/**
 * @brief Computes the (Moore-Penrose) pseudo-inverse of a matrix.
 *
 * The pseudo-inverse exists for a matrix of any shape and rank, and is the inverse
 * when A is invertible. A^+ * b is the least squares solution of A * x = b (to solve
 * a single system, solve_least_squares does it without building A^+).
 *
 * Singular values at most LAB_EPSILON times the largest one count as zero.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive).
 * @param columns Number of columns in the matrix (must be positive).
 *
 * @return Pointer to the pseudo-inverse (size: columns x rows), to be freed by the
 *         caller, or NULL on failure due to invalid dimensions, a null pointer, a NaN
 *         or infinite entry, a failure of the SVD, a result too large for a double,
 *         or memory allocation errors.
 */

double *matrix_pseudo_inverse(const double *A, int rows, int columns);

/**
 * @brief Solves A * x = b in the least squares sense: finds the x that minimises
 * the 2-norm of A * x - b.
 *
 * A can have any shape and rank:
 * - more equations than unknowns (rows > columns, e.g. fitting a line to points): x
 *   is the best compromise, since there is usually no exact solution;
 * - A invertible: x is the solution, as with solve_LU_system (which is faster);
 * - several x reach the minimum (rows < columns, or dependent columns): x is the
 *   one with the smallest 2-norm.
 *
 * Singular values at most LAB_EPSILON times the largest one count as zero. The
 * method uses the SVD of A and never forms A^T * A, which would square the
 * condition number.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix, i.e. of equations (must be positive).
 * @param columns Number of columns in the matrix, i.e. of unknowns (must be positive).
 * @param b Pointer to the right-hand side (size: rows).
 *
 * @return Pointer to the solution x (size: columns), to be freed by the caller, or
 *         NULL on failure due to invalid dimensions, a null pointer, a NaN or infinite
 *         entry in A or b, a failure of the SVD, a result too large for a double, or
 *         memory allocation errors.
 */

double *solve_least_squares(const double *A, int rows, int columns, const double *b);

/* SymmetricEigen_decomposition.c */

/**
 * @brief Allocates and initializes a SymmetricEigen structure.
 *
 * This function creates a structure for the eigenvalues and eigenvectors of a
 * symmetric matrix A. It allocates memory for them and copies A into the structure.
 * They are filled by SymmetricEigen_decomposition, which also checks the symmetry.
 *
 * @param A Pointer to the input symmetric matrix (size: size x size).
 * @param size Dimension of the matrix (must be positive).
 *
 * @return Pointer to the SymmetricEigen structure on success, or NULL on failure due
 *         to an invalid size, a null pointer, or memory allocation errors.
 */

SymmetricEigen *create_SymmetricEigen(const double *A, int size);

/**
 * @brief Computes the eigenvalues and eigenvectors of a SYMMETRIC matrix:
 * A = V * diag(values) * V^T.
 *
 * Only for symmetric matrices: any other matrix is refused (NULL), because it may have
 * complex eigenvalues or too few eigenvectors. For the eigenvalues alone of a
 * non-symmetric matrix, see matrix_eigenvalues. The symmetry check accepts rounding
 * errors: A[i][j] and A[j][i] may differ by LAB_EPSILON times the largest |A[i][j]|
 * (the lower triangle is then used).
 *
 * The eigenvalues are real and sorted in decreasing order (from the largest to the most
 * negative one). Column k of V is the eigenvector of values[k]: A * v_k =
 * values[k] * v_k. The eigenvectors have a norm of 1 and are orthogonal to each other.
 * They are unique only up to their signs (and up to a rotation among those of equal
 * eigenvalues). The errors on the eigenvalues are of the order of 1e-16 times the
 * largest one in absolute value.
 *
 * @param A Pointer to the input symmetric matrix (size: size x size).
 * @param size Dimension of the matrix (must be positive).
 *
 * @return Pointer to the SymmetricEigen structure containing the eigenvalues and V on
 *         success, or NULL on failure due to an invalid size, a null pointer, a NaN or
 *         infinite entry, a matrix that is not symmetric, an eigenvalue too large for a
 *         double, no convergence (not expected in practice), or memory allocation errors.
 */

SymmetricEigen *SymmetricEigen_decomposition(const double *A, int size);

/**
 * @brief Frees all memory associated with a SymmetricEigen structure.
 *
 * This function releases the memory allocated for A, the eigenvalues and V, as well as
 * the structure itself.
 *
 * @param eigen Pointer to the SymmetricEigen structure to free (NULL is accepted).
 */

void SymmetricEigen_free(SymmetricEigen *eigen);

#ifdef __cplusplus
}
#endif

#endif /* LINEAR_ALGEBRA_BASICS_H */
