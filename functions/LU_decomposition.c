#include "lab_internal.h"
#include <string.h>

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

LU *create_LU(const double *A, int rows, int columns) {

    if (rows <= 0 || columns <= 0) {
        fprintf(stderr, "Error: Invalid dimensions for LU decomposition (rows=%d, columns=%d). Both must be strictly positive.\n", rows, columns);
        return NULL;
    }

    if (rows != columns) {
        fprintf(stderr, "Error: LU decomposition needs a square matrix (rows=%d, columns=%d).\n", rows, columns);
        return NULL;
    }

    if (!A) {
        fprintf(stderr, "Error: Null pointer detected for input matrix in create_LU.\n");
        return NULL;
    }

    LU *LU_decomposition = malloc(sizeof(LU));

    if (!LU_decomposition) {
        fprintf(stderr, "Error: Memory allocation failed for LU structure.\n");
        return NULL;
    }

    LU_decomposition->rows = rows;
    LU_decomposition->columns = columns;
    LU_decomposition->sign = 1;

    LU_decomposition->A = malloc((size_t)rows * columns * sizeof(double));
    LU_decomposition->L = malloc((size_t)rows * columns * sizeof(double));
    LU_decomposition->U = malloc((size_t)rows * columns * sizeof(double));
    LU_decomposition->P = malloc(rows * sizeof(int));

    if (!LU_decomposition->A || !LU_decomposition->L || !LU_decomposition->U || !LU_decomposition->P) {
        fprintf(stderr, "Error: Memory allocation failed for matrices in create_LU.\n");
        free(LU_decomposition->A);
        free(LU_decomposition->L);
        free(LU_decomposition->U);
        free(LU_decomposition->P);
        free(LU_decomposition);
        return NULL;
    }

    memcpy(LU_decomposition->A, A, (size_t)rows * columns * sizeof(double));

    for (int i = 0; i < rows; i++)
        LU_decomposition->P[i] = i;

    return LU_decomposition;

}

/*
 * Gaussian elimination with partial pivoting, shared by LU_decomposition and
 * LU_decomposition_parallel. At step k, the row with the largest |U[i][k]|
 * (i >= k) is swapped with row k, then every row below is updated. Those row
 * updates are independent, so they run in parallel when parallel is non-zero;
 * each row is computed in the same order either way, so both versions give
 * bit-identical results.
 */

static LU *LU_factorise(const double *A, int rows, int columns, int parallel, const char *caller) {

    LU *LU_decomposition = create_LU(A, rows, columns);

    if (!LU_decomposition) {
        fprintf(stderr, "Error: Failed to create LU decomposition structure in %s.\n", caller);
        return NULL;
    }

    int n = rows;
    size_t size = (size_t)n * n;
    double *L = LU_decomposition->L;
    double *U = LU_decomposition->U;
    int *P = LU_decomposition->P;

    if (!lab_all_finite(A, size, n, caller)) {
        LU_free(LU_decomposition);
        return NULL;
    }

    memcpy(U, A, size * sizeof(double));

    /* A pivot counts as zero when it is at most LAB_EPSILON times the largest |A[i][j]|
       (relative test, see lab_max_abs in lab_internal.h). */
    double zero_threshold = LAB_EPSILON * lab_max_abs(A, size);

    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            L[(size_t)i * n + j] = (i == j) ? 1.0 : 0.0;

    for (int k = 0; k < n; k++) {

        /* Partial pivoting: the largest entry of column k (rows k..n-1) becomes the pivot. */
        int pivot_row = k;
        double largest = fabs(U[(size_t)k * n + k]);

        for (int i = k + 1; i < n; i++) {
            if (fabs(U[(size_t)i * n + k]) > largest) {
                largest = fabs(U[(size_t)i * n + k]);
                pivot_row = i;
            }
        }

        if (pivot_row != k) {

            for (int j = 0; j < n; j++) {
                double swap = U[(size_t)k * n + j];
                U[(size_t)k * n + j] = U[(size_t)pivot_row * n + j];
                U[(size_t)pivot_row * n + j] = swap;
            }

            /* The multipliers already computed (columns < k) follow their rows. */
            for (int j = 0; j < k; j++) {
                double swap = L[(size_t)k * n + j];
                L[(size_t)k * n + j] = L[(size_t)pivot_row * n + j];
                L[(size_t)pivot_row * n + j] = swap;
            }

            int swap = P[k];
            P[k] = P[pivot_row];
            P[pivot_row] = swap;

            LU_decomposition->sign = -LU_decomposition->sign;

        }

        /* Even the largest candidate pivot is negligible: column k is zero from the diagonal
           down, so the matrix is singular. Nothing to eliminate: the column is set to exactly
           zero, U[k][k] included (a change below LAB_EPSILON relative to A). Then the
           determinant is exactly 0 and backward_substitution reports the singularity,
           whatever their own scale. */
        if (largest <= zero_threshold) {
            for (int i = k; i < n; i++)
                U[(size_t)i * n + k] = 0.0;
            continue;
        }

        double pivot = U[(size_t)k * n + k];

#pragma omp parallel for schedule(static) if(parallel)
        for (int i = k + 1; i < n; i++) {
            double factor = U[(size_t)i * n + k] / pivot;
            L[(size_t)i * n + k] = factor;
            U[(size_t)i * n + k] = 0.0;
            for (int j = k + 1; j < n; j++)
                U[(size_t)i * n + j] -= factor * U[(size_t)k * n + j];
        }

    }

    for (size_t i = 0; i < size; i++) {
        if (!isfinite(L[i]) || !isfinite(U[i])) {
            fprintf(stderr, "Error: Non-finite value in the factors at [%zu][%zu] in %s (overflow).\n", i / n, i % n, caller);
            LU_free(LU_decomposition);
            return NULL;
        }
    }

    return LU_decomposition;

}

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

LU *LU_decomposition(const double *A, int rows, int columns) {

    return LU_factorise(A, rows, columns, 0, __func__);

}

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

LU *LU_decomposition_parallel(const double *A, int rows, int columns) {

    return LU_factorise(A, rows, columns, 1, __func__);

}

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

double *LU_solve(const LU *factors, const double *b) {

    if (!factors || !b) {
        fprintf(stderr, "Error: Null pointer detected in LU_solve.\n");
        return NULL;
    }

    if (!lab_finite_b(b, factors->rows, __func__))
        return NULL;

    int n = factors->rows;
    double *Pb = malloc(n * sizeof(double));

    if (!Pb) {
        fprintf(stderr, "Error: Memory allocation failed in LU_solve.\n");
        return NULL;
    }

    /* Row i of P * A is row P[i] of A: b follows the same order. */
    for (int i = 0; i < n; i++)
        Pb[i] = b[factors->P[i]];

    double *y = forward_substitution(factors->L, n, Pb);
    double *x = y ? backward_substitution(factors->U, n, y) : NULL;

    free(Pb);
    free(y);

    if (!x)
        fprintf(stderr, "Error: Substitution failed in LU_solve.\n");

    if (x && !lab_no_overflow(x, n, __func__)) {
        free(x);
        return NULL;
    }

    return x;

}

/**
 * @brief Frees all memory associated with an LU decomposition structure.
 *
 * This function releases the memory allocated for A, L, U and P,
 * as well as the LU structure itself.
 *
 * @param LU_decomposition Pointer to the LU structure to free.
 */

void LU_free(LU *LU_decomposition) {

    if (!LU_decomposition) return;

    free(LU_decomposition->A);
    free(LU_decomposition->L);
    free(LU_decomposition->U);
    free(LU_decomposition->P);

    free(LU_decomposition);

}
