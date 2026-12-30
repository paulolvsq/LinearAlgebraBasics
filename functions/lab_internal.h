/*
 * Helpers shared by the library's source files. This header is private: it is
 * not copied next to the public header and is not part of the API.
 */

#ifndef LAB_INTERNAL_H
#define LAB_INTERNAL_H

#include "LinearAlgebraBasics.h"
#include <stdint.h>

/*
 * malloc of a rows x columns matrix (both positive), or NULL if its size in bytes does not
 * fit in a size_t. Without this test, the product wraps around for two dimensions above
 * about 1.5e9: malloc then succeeds with a block far too small, and filling it crashes.
 * Needed when the result can be larger than the inputs (generators, matrix products).
 * A result no larger than an input matrix cannot overflow, and calloc does the test itself.
 */
static inline double *lab_malloc_matrix(int rows, int columns) {
    if ((size_t)columns > SIZE_MAX / sizeof(double) / (size_t)rows)
        return NULL;
    return malloc((size_t)rows * columns * sizeof(double));
}

/*
 * Returns 1 if the n values of M are all finite, 0 otherwise. On the first NaN
 * or infinite value, prints an error naming it as M[row][column] (columns =
 * number of columns of M) and the calling function.
 */
static inline int lab_all_finite(const double *M, size_t n, int columns, const char *caller) {
    for (size_t i = 0; i < n; i++) {
        if (!isfinite(M[i])) {
            fprintf(stderr, "Error: Non-finite entry A[%zu][%zu] in %s.\n", i / columns, i % columns, caller);
            return 0;
        }
    }
    return 1;
}

/* Same check for a right-hand side b of n values. */
static inline int lab_finite_b(const double *b, int n, const char *caller) {
    for (int i = 0; i < n; i++) {
        if (!isfinite(b[i])) {
            fprintf(stderr, "Error: Non-finite entry b[%d] in %s.\n", i, caller);
            return 0;
        }
    }
    return 1;
}

/* Returns 1 if the n values of a result are finite, 0 otherwise (message printed). */
static inline int lab_no_overflow(const double *result, size_t n, const char *caller) {
    for (size_t i = 0; i < n; i++) {
        if (!isfinite(result[i])) {
            fprintf(stderr, "Error: Result too large for a double in %s (overflow).\n", caller);
            return 0;
        }
    }
    return 1;
}

/*
 * Largest absolute value among the n values of M (0 for an all-zero matrix).
 *
 * This is the scale of a matrix in the library's zero tests: a pivot or a
 * diagonal entry x counts as zero when |x| <= LAB_EPSILON * lab_max_abs(M).
 * A relative test does not depend on the units: multiplying a matrix by 1e-12
 * or 1e12 changes neither which matrices are singular nor the results' digits.
 * (An absolute test made a 2 x 2 invertible matrix "singular" at scale 1e-12,
 * and missed a singular 6 x 6 matrix at scale 1e6.) "<=" rather than "<" keeps
 * an all-zero matrix, whose threshold is 0, on the zero side.
 */
static inline double lab_max_abs(const double *M, size_t n) {
    double largest = 0.0;
    for (size_t i = 0; i < n; i++)
        if (fabs(M[i]) > largest)
            largest = fabs(M[i]);
    return largest;
}

/*
 * ---------------------------------------------------------------------------
 * Householder reflections (used by QR_decomposition and matrix_eigenvalues)
 * ---------------------------------------------------------------------------
 *
 * A Householder reflection is the matrix H = I - 2 v v^T, with v a unit vector.
 * Geometrically, it is the mirror through the hyperplane orthogonal to v. Two
 * properties make it the standard tool for QR:
 *
 *   - H is orthogonal and symmetric (H^T H = H H = I), so products of
 *     reflections stay orthogonal up to rounding, whatever the matrix: this is
 *     why Householder QR keeps Q^T Q = I even for ill-conditioned matrices,
 *     where Gram-Schmidt loses orthogonality.
 *
 *   - For any vector x, v can be chosen so that H x = alpha e_1 = (alpha, 0, ..., 0)
 *     with |alpha| = ||x||: one reflection zeroes every entry of x but the first.
 *     Choice: v = x - alpha e_1, normalised, with alpha = -sign(x_0) ||x||
 *     (the sign is opposite to x_0 so that x_0 - alpha adds two numbers of the
 *     same sign: no cancellation).
 *
 * H is never stored as a matrix: applying it to a matrix M costs two passes,
 *     from the left:   H M = M - 2 v (v^T M)     (w = v^T M is a row vector)
 *     from the right:  M H = M - 2 (M v) v^T     (M v is a column vector)
 *
 * QR then reads (k = 0 .. columns - 1): reflection k is built from column k of
 * the working matrix, rows k .. rows - 1, and zeroes that column below the
 * diagonal; it is applied to the remaining columns. At the end the working
 * matrix is R, and Q = H_0 H_1 ... H_{columns-1}.
 */

/*
 * Turns v[0 .. length-1], which holds the vector x on input, into the unit
 * vector of the reflection H = I - 2 v v^T such that H x = alpha e_1, and
 * returns alpha (|alpha| = ||x||).
 * If x is zero there is nothing to reflect: v is left at zero (H = I, which the
 * lab_reflect_* functions below then apply as a no-op) and 0 is returned.
 */
static inline double lab_householder_vector(double *v, int length) {
    double norm = 0.0;
    for (int i = 0; i < length; i++)
        norm += v[i] * v[i];
    norm = sqrt(norm);

    if (norm == 0.0)
        return 0.0;

    double x0 = v[0];
    double alpha = (x0 > 0.0) ? -norm : norm;

    /* v = x - alpha e_1, then v / ||v||. Since alpha = -sign(x_0) ||x||:
       ||v||^2 = ||x||^2 - 2 alpha x_0 + alpha^2 = 2 norm (norm + |x_0|) > 0. */
    v[0] = x0 - alpha;
    double v_norm = sqrt(2.0 * norm * (norm + fabs(x0)));
    for (int i = 0; i < length; i++)
        v[i] /= v_norm;

    return alpha;
}

/* Number of columns handled by one task in lab_reflect_rows. Small enough for
   the threads to share the work evenly even near the end of a QR, when few
   columns remain; large enough for each row segment to be read contiguously. */
#define LAB_BLOCK 16

/*
 * Applies H = I - 2 v v^T from the left to the block of M made of rows
 * r0 .. r1-1 and columns c0 .. c1-1 (M is row-major with ld values per row;
 * v has r1 - r0 entries, v[0] matching row r0):  M_block <- M_block - 2 v (v^T M_block).
 * w is a workspace of at least c1 values (only w[c0 .. c1-1] is used).
 *
 * The columns are cut into blocks of LAB_BLOCK. Blocks are independent, so
 * with parallel != 0 the threads share them out; inside a block the rows are
 * walked in order, which reads memory contiguously (row-major storage). Each
 * w[c] is summed in the same order with or without threads, so the sequential
 * and parallel results are bit-identical.
 */
static inline void lab_reflect_rows(double *M, int ld, int r0, int r1, int c0, int c1,
                                    const double *v, double *w, int parallel) {
    int blocks = (c1 - c0 + LAB_BLOCK - 1) / LAB_BLOCK;

#pragma omp parallel for schedule(static) if(parallel)
    for (int b = 0; b < blocks; b++) {
        int first = c0 + b * LAB_BLOCK;
        int last = (first + LAB_BLOCK < c1) ? first + LAB_BLOCK : c1;

        /* w = v^T M_block, restricted to this block's columns */
        for (int c = first; c < last; c++)
            w[c] = 0.0;
        for (int i = r0; i < r1; i++) {
            double v_i = v[i - r0];
            for (int c = first; c < last; c++)
                w[c] += v_i * M[(size_t)i * ld + c];
        }

        /* M_block -= 2 v w */
        for (int i = r0; i < r1; i++) {
            double two_v_i = 2.0 * v[i - r0];
            for (int c = first; c < last; c++)
                M[(size_t)i * ld + c] -= two_v_i * w[c];
        }
    }
}

/*
 * Applies H = I - 2 v v^T from the right to the block of M made of rows
 * r0 .. r1-1 and columns c0 .. c1-1 (v has c1 - c0 entries, v[0] matching
 * column c0):  for each row m of the block,  m <- m - 2 (m . v) v^T.
 * Rows are independent and each is read contiguously; with parallel != 0 the
 * threads share out the rows (bit-identical results either way).
 */
static inline void lab_reflect_columns(double *M, int ld, int r0, int r1, int c0, int c1,
                                       const double *v, int parallel) {
#pragma omp parallel for schedule(static) if(parallel)
    for (int r = r0; r < r1; r++) {
        double *row = M + (size_t)r * ld;
        double dot = 0.0;
        for (int c = c0; c < c1; c++)
            dot += row[c] * v[c - c0];
        for (int c = c0; c < c1; c++)
            row[c] -= 2.0 * dot * v[c - c0];
    }
}

#endif /* LAB_INTERNAL_H */
