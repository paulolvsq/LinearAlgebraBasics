#include "lab_internal.h"

/*
 * What the SVD is useful for: rank, condition number, pseudo-inverse, least squares
 * =================================================================================
 *
 * A = U * diag(S) * V^T says that A maps each direction v_k (row k of V_t) to the
 * direction u_k (column k of U), multiplied by S[k]:
 *
 *          A * v_k = S[k] * u_k.
 *
 * - Rank: the number of directions that A does not crush to zero, i.e. the number of
 *   nonzero S[k]. Because of rounding errors, a singular value that should be 0 comes
 *   out around 1e-16 * S[0], so "nonzero" means S[k] > LAB_EPSILON * S[0].
 *
 * - Condition number: the ratio between the most and the least stretched directions,
 *   S[0] / S[size - 1]. A relative error e on b can become an error of about
 *   condition * e on the solution of A * x = b.
 *
 * - Pseudo-inverse: going back divides by S[k] in each direction, and gives 0 in the
 *   directions that A crushed (nothing can be recovered there):
 *
 *          A^+ = sum over k < rank of (1 / S[k]) * v_k * u_k^T.
 *
 *   If A is invertible, nothing is crushed and A^+ = A^-1.
 *
 * - Least squares: x = A^+ * b minimises ||A * x - b||. Indeed the u_k (k < rank) span
 *   everything A can reach, so the best A * x is the projection of b on them, whose
 *   coordinates are u_k . b. When several x give the same minimum, this one has no
 *   component along the crushed directions, which makes it the shortest.
 *
 * Dropping the negligible S[k] is essential: dividing by a value of 1e-16 that should be
 * 0 would fill the result with amplified rounding errors.
 */

/* Number of singular values greater than LAB_EPSILON * S[0]. They are sorted in
   decreasing order, so these are the first ones. An all-zero matrix gives 0. */
static int rank_from_SVD(const SVD *svd) {

    int rank = 0;

    while (rank < svd->size && svd->S[rank] > LAB_EPSILON * svd->S[0])
        rank++;

    return rank;

}

/* Returns 1 if the n values of result are finite, 0 otherwise (message printed). */
static int no_overflow(const double *result, size_t n, const char *caller) {

    for (size_t i = 0; i < n; i++) {
        if (!isfinite(result[i])) {
            fprintf(stderr, "Error: Result too large for a double in %s (overflow).\n", caller);
            return 0;
        }
    }

    return 1;

}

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

int matrix_rank(double *A, int rows, int columns) {

    SVD *svd = SVD_decomposition(A, rows, columns);

    if (!svd) {
        fprintf(stderr, "Error: SVD decomposition failed in matrix_rank.\n");
        return -1;
    }

    int rank = rank_from_SVD(svd);

    SVD_free(svd);

    return rank;

}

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

double matrix_condition_number(double *A, int rows, int columns) {

    SVD *svd = SVD_decomposition(A, rows, columns);

    if (!svd) {
        fprintf(stderr, "Error: SVD decomposition failed in matrix_condition_number.\n");
        return -1.0;
    }

    double largest = svd->S[0], smallest = svd->S[svd->size - 1];

    SVD_free(svd);

    return smallest == 0.0 ? INFINITY : largest / smallest;

}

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

double *matrix_pseudo_inverse(double *A, int rows, int columns) {

    SVD *svd = SVD_decomposition(A, rows, columns);

    if (!svd) {
        fprintf(stderr, "Error: SVD decomposition failed in matrix_pseudo_inverse.\n");
        return NULL;
    }

    double *inverse = calloc((size_t)columns * rows, sizeof(double));

    if (!inverse) {
        fprintf(stderr, "Error: Memory allocation failed in matrix_pseudo_inverse.\n");
        SVD_free(svd);
        return NULL;
    }

    int size = svd->size;
    int rank = rank_from_SVD(svd);

    /* A^+[i][j] = sum over k < rank of V_t[k][i] * U[j][k] / S[k] */
    for (int i = 0; i < columns; i++)
        for (int j = 0; j < rows; j++)
            for (int k = 0; k < rank; k++)
                inverse[(size_t)i * rows + j] += svd->V_t[(size_t)k * columns + i]
                                               * (svd->U[(size_t)j * size + k] / svd->S[k]);

    SVD_free(svd);

    if (!no_overflow(inverse, (size_t)columns * rows, __func__)) {
        free(inverse);
        return NULL;
    }

    return inverse;

}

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

double *solve_least_squares(double *A, int rows, int columns, double *b) {

    if (!b) {
        fprintf(stderr, "Error: Null pointer detected for the right-hand side in solve_least_squares.\n");
        return NULL;
    }

    /* Checks A, rows and columns too: rows can be trusted below. */
    SVD *svd = SVD_decomposition(A, rows, columns);

    if (!svd) {
        fprintf(stderr, "Error: SVD decomposition failed in solve_least_squares.\n");
        return NULL;
    }

    for (int i = 0; i < rows; i++) {
        if (!isfinite(b[i])) {
            fprintf(stderr, "Error: Non-finite entry b[%d] in solve_least_squares.\n", i);
            SVD_free(svd);
            return NULL;
        }
    }

    double *x = calloc(columns, sizeof(double));

    if (!x) {
        fprintf(stderr, "Error: Memory allocation failed in solve_least_squares.\n");
        SVD_free(svd);
        return NULL;
    }

    int size = svd->size;
    int rank = rank_from_SVD(svd);

    /* x = sum over k < rank of ((u_k . b) / S[k]) * v_k */
    for (int k = 0; k < rank; k++) {

        double coefficient = 0.0;

        for (int i = 0; i < rows; i++)
            coefficient += svd->U[(size_t)i * size + k] * b[i];

        coefficient /= svd->S[k];

        for (int j = 0; j < columns; j++)
            x[j] += coefficient * svd->V_t[(size_t)k * columns + j];

    }

    SVD_free(svd);

    if (!no_overflow(x, columns, __func__)) {
        free(x);
        return NULL;
    }

    return x;

}
