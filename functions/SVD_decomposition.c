#include "lab_internal.h"
#include <float.h>
#include <string.h>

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

SVD *create_SVD(const double *A, int rows, int columns) {

    if (rows <= 0 || columns <= 0) {
        fprintf(stderr, "Error: Invalid dimensions for SVD decomposition (rows=%d, columns=%d). Both must be strictly positive.\n", rows, columns);
        return NULL;
    }

    if (!A) {
        fprintf(stderr, "Error: Null pointer detected for input matrix in create_SVD.\n");
        return NULL;
    }

    SVD *SVD_decomposition = malloc(sizeof(SVD));

    if (!SVD_decomposition) {
        fprintf(stderr, "Error: Memory allocation failed for SVD structure.\n");
        return NULL;
    }

    int size = (rows < columns) ? rows : columns;

    SVD_decomposition->rows = rows;
    SVD_decomposition->columns = columns;
    SVD_decomposition->size = size;

    SVD_decomposition->A = malloc((size_t)rows * columns * sizeof(double));
    SVD_decomposition->U = calloc((size_t)rows * size, sizeof(double));
    SVD_decomposition->S = calloc(size, sizeof(double));
    SVD_decomposition->V_t = calloc((size_t)size * columns, sizeof(double));

    if (!SVD_decomposition->A || !SVD_decomposition->U || !SVD_decomposition->S || !SVD_decomposition->V_t) {
        fprintf(stderr, "Error: Memory allocation failed for matrices in create_SVD.\n");
        SVD_free(SVD_decomposition);
        return NULL;
    }

    memcpy(SVD_decomposition->A, A, (size_t)rows * columns * sizeof(double));

    return SVD_decomposition;

}

/*
 * How the SVD is computed: a QR decomposition, then the one-sided Jacobi method
 * =============================================================================
 *
 * Goal: A = U * diag(S) * V^T, with orthonormal columns in U, orthonormal rows in
 * V^T, and S[0] >= S[1] >= ... >= 0. Here A is m x n with m >= n (a wide matrix
 * is transposed first, see SVD_factorise).
 *
 *   1. A = Q * R (Householder). What remains is the SVD of R, only n x n.
 *
 *   2. Look for an orthogonal matrix G such that the rows of W = G * R are
 *      orthogonal to each other. Then we are done: calling S[i] the norm of row i
 *      of W, and V^T the rows of W divided by their norms,
 *
 *          G * R = diag(S) * V^T,   so   A = Q * R = (Q * G^T) * diag(S) * V^T,
 *
 *      and U = Q * G^T has orthonormal columns because Q does and G is orthogonal.
 *
 *   3. G is built as a product of plane rotations. Starting from W = R and G = I,
 *      take two rows p and q of W and rotate them:
 *
 *          row p  <-  c * row p - s * row q          with c^2 + s^2 = 1
 *          row q  <-  s * row p + c * row q
 *
 *      With a = ||row p||^2, b = ||row q||^2 and d = row p . row q, the new dot
 *      product is (c^2 - s^2) * d + c * s * (a - b). It is zero when t = s / c
 *      satisfies t^2 + 2 * zeta * t - 1 = 0, where zeta = (b - a) / (2 * d). The
 *      root of smallest absolute value (|t| <= 1, a rotation of at most 45
 *      degrees, needed for the method to converge) is, without cancellation,
 *
 *          t = sign(zeta) / (|zeta| + sqrt(1 + zeta^2)),
 *          c = 1 / sqrt(1 + t^2),   s = c * t.
 *
 *      The same rotation is applied to G, so that W = G * R stays true.
 *
 *   4. Making one pair orthogonal slightly spoils the pairs done before, so all
 *      pairs are visited again and again. A visit of all the pairs is a "sweep".
 *      The dot products shrink at every sweep, and very fast near the end: about 10
 *      sweeps are enough (up to 20 were seen on rank-deficient matrices). The method
 *      stops after a sweep without rotation.
 *
 * Why this method: it is short, it reuses the QR of the library, it is accurate
 * even for small singular values, and it never forms A^T * A (the eigenvalues of
 * A^T * A are the squares S[i]^2, but computing them that way loses every singular
 * value below about 1e-8 * S[0]).
 *
 * Order of the pairs: the rotations of pairs without a common row do not touch the
 * same data, so they can run in parallel. As in a round-robin tournament between N
 * players (N even), a sweep is made of N - 1 rounds, and in every round each row
 * meets exactly one other row. See round_robin_pair. The sequential version uses
 * the same order, so that both versions give bit-identical results.
 */

/* Sweeps after which the method gives up. At most 20 were needed in practice. */
#define JACOBI_MAX_SWEEPS 60

/* A row whose squared norm is below this value counts as a zero row. This is not a
   tolerance on the singular values: W is scaled so that its largest entries are close
   to 1, and 1e-292 is where the square of a double starts to lose digits (underflow). */
#define JACOBI_TINY_SQUARE (DBL_MIN / DBL_EPSILON)

/*
 * Pair number i (0 .. N/2 - 1) of a round (0 .. N - 2) between N players, N even.
 * Player N - 1 stays in place and meets player "round"; the others sit on a circle of
 * N - 1 places, and those at the same distance i on each side of "round" meet.
 * Returned with *p < *q.
 */
static void round_robin_pair(int N, int round, int i, int *p, int *q) {

    int circle = N - 1;
    int x = (int)(((long long)round + i) % circle);
    int y = (i == 0) ? N - 1 : (int)(((long long)round - i + circle) % circle);

    *p = (x < y) ? x : y;
    *q = (x < y) ? y : x;

}

/* (x, y) <- (c * x - s * y, s * x + c * y) for two rows of n values. */
static void rotate_rows(double *x, double *y, int n, double c, double s) {

    for (int j = 0; j < n; j++) {
        double x_j = x[j], y_j = y[j];
        x[j] = c * x_j - s * y_j;
        y[j] = s * x_j + c * y_j;
    }

}

/*
 * Makes rows p and q of W (n x n) orthogonal and applies the same rotation to G.
 * Returns 1 if a rotation was needed, 0 if the rows were already orthogonal, that is
 * |cos(angle between them)| <= tolerance.
 */
static int orthogonalise_pair(double *W, double *G, int n, int p, int q, double tolerance) {

    double *w_p = W + (size_t)p * n, *w_q = W + (size_t)q * n;
    double a = 0.0, b = 0.0, d = 0.0;

    for (int j = 0; j < n; j++) {
        a += w_p[j] * w_p[j];
        b += w_q[j] * w_q[j];
        d += w_p[j] * w_q[j];
    }

    if (a < JACOBI_TINY_SQUARE || b < JACOBI_TINY_SQUARE)
        return 0;                                   /* a zero row is orthogonal to every row */

    if (fabs(d) <= tolerance * sqrt(a) * sqrt(b))
        return 0;

    double zeta = (b - a) / (2.0 * d);
    double t = (zeta >= 0.0 ? 1.0 : -1.0) / (fabs(zeta) + hypot(1.0, zeta));   /* hypot: no overflow */
    double c = 1.0 / sqrt(1.0 + t * t);
    double s = c * t;

    rotate_rows(w_p, w_q, n, c, s);
    rotate_rows(G + (size_t)p * n, G + (size_t)q * n, n, c, s);

    return 1;

}

/*
 * Sweeps over all pairs of rows of W (n x n) until they are orthogonal. G must hold the
 * identity on entry. Returns 1 on success, 0 without convergence.
 */
static int jacobi_sweeps(double *W, double *G, int n, int parallel) {

    /* Rounding errors of a dot product of n values: two rows cannot be made more
       orthogonal than this. */
    double tolerance = DBL_EPSILON * (n > 10 ? n : 10);
    int players = n + n % 2;                        /* if n is odd, row n does not exist */

    for (int sweep = 0; sweep < JACOBI_MAX_SWEEPS; sweep++) {

        int rotations = 0;

        for (int round = 0; round < players - 1; round++) {

#pragma omp parallel for schedule(static) reduction(+:rotations) if(parallel)
            for (int i = 0; i < players / 2; i++) {
                int p, q;
                round_robin_pair(players, round, i, &p, &q);
                if (q < n)                          /* otherwise row p has no opponent */
                    rotations += orthogonalise_pair(W, G, n, p, q, tolerance);
            }

        }

        if (rotations == 0)
            return 1;

    }

    return 0;

}

/*
 * Replaces the rows first .. n-1 of V_t (n x n), which match zero singular values, so
 * that all its rows are orthonormal. Any orthonormal completion is valid, since these
 * rows are multiplied by 0 in U * diag(S) * V_t.
 *
 * The completion comes from the QR decomposition of the matrix whose columns are the
 * rows 0 .. first-1 of V_t, then zeros: Q is orthonormal, its first columns are those
 * rows (they were already orthonormal), so its last columns are what is missing.
 * Returns 1 on success, 0 if an allocation fails.
 */
static int complete_orthonormal_rows(double *V_t, int n, int first) {

    double *V = calloc((size_t)n * n, sizeof(double));

    if (!V)
        return 0;

    for (int i = 0; i < first; i++)
        for (int j = 0; j < n; j++)
            V[(size_t)j * n + i] = V_t[(size_t)i * n + j];

    QR *factors = QR_decomposition(V, n, n);

    free(V);

    if (!factors)
        return 0;

    for (int i = first; i < n; i++)
        for (int j = 0; j < n; j++)
            V_t[(size_t)i * n + j] = factors->Q[(size_t)j * n + i];

    QR_free(factors);

    return 1;

}

/*
 * SVD of a tall or square matrix A (m x n, m >= n), written to U (m x n), S (n) and
 * V_t (n x n). A is overwritten. Returns 1 on success, 0 on failure (message printed).
 */
static int tall_SVD(double *A, int m, int n, double *U, double *S, double *V_t, int parallel, const char *caller) {

    size_t size = (size_t)m * n;

    /* The method squares entries. Working on A / scale (largest entry 1) keeps the squares
       away from overflow and underflow; S is multiplied by scale at the end. */
    double scale = lab_max_abs(A, size);

    if (scale > 0.0)
        for (size_t i = 0; i < size; i++)
            A[i] /= scale;

    /* 1. A = Q * R */
    QR *factors = parallel ? QR_decomposition_parallel(A, m, n) : QR_decomposition(A, m, n);
    double *G = calloc((size_t)n * n, sizeof(double));
    double *norms = malloc(n * sizeof(double));
    int *order = malloc(n * sizeof(int));

    if (!factors || !G || !norms || !order) {
        fprintf(stderr, "Error: QR decomposition or memory allocation failed in %s.\n", caller);
        QR_free(factors);
        free(G);
        free(norms);
        free(order);
        return 0;
    }

    double *Q = factors->Q, *W = factors->R;        /* R is turned into W = G * R in place */

    for (int i = 0; i < n; i++)
        G[(size_t)i * n + i] = 1.0;

    /* 2. Make the rows of W orthogonal. */
    int success = jacobi_sweeps(W, G, n, parallel);

    if (!success)
        fprintf(stderr, "Error: No convergence after %d sweeps in %s.\n", JACOBI_MAX_SWEEPS, caller);

    /* 3. The singular values are the norms of the rows of W, sorted in decreasing order:
          row order[k] of W gives S[k] (insertion sort, stable). */
    for (int i = 0; success && i < n; i++) {

        double square = 0.0;
        for (int j = 0; j < n; j++)
            square += W[(size_t)i * n + j] * W[(size_t)i * n + j];
        norms[i] = (square < JACOBI_TINY_SQUARE) ? 0.0 : sqrt(square);

        int k = i;
        for (; k > 0 && norms[order[k - 1]] < norms[i]; k--)
            order[k] = order[k - 1];
        order[k] = i;

    }

    /* 4. V_t: normalised rows of W. The rows of zero norm are completed afterwards. */
    int nonzero = 0;

    for (int k = 0; success && k < n; k++) {

        double norm = norms[order[k]];

        S[k] = norm * scale;

        if (!isfinite(S[k])) {
            fprintf(stderr, "Error: Singular value %d is too large for a double in %s (overflow).\n", k, caller);
            success = 0;
        } else if (norm > 0.0) {
            for (int j = 0; j < n; j++)
                V_t[(size_t)k * n + j] = W[(size_t)order[k] * n + j] / norm;
            nonzero++;
        }

    }

    if (success && nonzero < n && !complete_orthonormal_rows(V_t, n, nonzero)) {
        fprintf(stderr, "Error: Failed to complete V_t in %s.\n", caller);
        success = 0;
    }

    /* 5. U = Q * G^T, with its columns in the same order as S. */
    if (success) {
#pragma omp parallel for schedule(static) if(parallel)
        for (int i = 0; i < m; i++) {
            for (int k = 0; k < n; k++) {
                const double *q = Q + (size_t)i * n, *g = G + (size_t)order[k] * n;
                double value = 0.0;
                for (int j = 0; j < n; j++)
                    value += q[j] * g[j];
                U[(size_t)i * n + k] = value;
            }
        }
    }

    QR_free(factors);
    free(G);
    free(norms);
    free(order);

    return success;

}

/* B (columns x rows) <- transpose of A (rows x columns). */
static void transpose_into(double *B, const double *A, int rows, int columns) {

    for (int i = 0; i < rows; i++)
        for (int j = 0; j < columns; j++)
            B[(size_t)j * rows + i] = A[(size_t)i * columns + j];

}

/*
 * Shared by SVD_decomposition (parallel = 0) and SVD_decomposition_parallel
 * (parallel = 1). A wide matrix (rows < columns) goes through its transpose, which is
 * tall: A^T = X * diag(S) * Y^T gives A = Y * diag(S) * X^T, so U = Y and V_t = X^T.
 */
static SVD *SVD_factorise(const double *A, int rows, int columns, int parallel, const char *caller) {

    SVD *svd = create_SVD(A, rows, columns);

    if (!svd) {
        fprintf(stderr, "Error: Failed to create SVD structure in %s.\n", caller);
        return NULL;
    }

    size_t size = (size_t)rows * columns;

    if (!lab_all_finite(A, size, columns, caller)) {
        SVD_free(svd);
        return NULL;
    }

    int wide = rows < columns;
    int n = svd->size;
    double *W = malloc(size * sizeof(double));                          /* working copy of A or A^T */
    double *X = wide ? malloc(size * sizeof(double)) : NULL;            /* columns x rows */
    double *Y_t = wide ? malloc((size_t)n * n * sizeof(double)) : NULL; /* rows x rows */
    int success = 0;

    if (!W || (wide && (!X || !Y_t))) {
        fprintf(stderr, "Error: Memory allocation failed in %s.\n", caller);
    } else if (wide) {
        transpose_into(W, A, rows, columns);
        success = tall_SVD(W, columns, rows, X, svd->S, Y_t, parallel, caller);
        if (success) {
            transpose_into(svd->U, Y_t, n, n);
            transpose_into(svd->V_t, X, columns, rows);
        }
    } else {
        memcpy(W, A, size * sizeof(double));
        success = tall_SVD(W, rows, columns, svd->U, svd->S, svd->V_t, parallel, caller);
    }

    free(W);
    free(X);
    free(Y_t);

    if (!success) {
        SVD_free(svd);
        return NULL;
    }

    return svd;

}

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

SVD *SVD_decomposition(const double *A, int rows, int columns) {

    return SVD_factorise(A, rows, columns, 0, __func__);

}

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

SVD *SVD_decomposition_parallel(const double *A, int rows, int columns) {

    return SVD_factorise(A, rows, columns, 1, __func__);

}

/**
 * @brief Frees all memory associated with an SVD structure.
 *
 * This function releases the memory allocated for A, U, S and V_t, as well as
 * the SVD structure itself.
 *
 * @param SVD_decomposition Pointer to the SVD structure to free (NULL is accepted).
 */

void SVD_free(SVD *SVD_decomposition) {

    if (!SVD_decomposition) return;

    free(SVD_decomposition->A);
    free(SVD_decomposition->U);
    free(SVD_decomposition->S);
    free(SVD_decomposition->V_t);

    free(SVD_decomposition);

}
