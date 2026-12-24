#include "lab_internal.h"
#include <float.h>
#include <string.h>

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

SymmetricEigen *create_SymmetricEigen(const double *A, int size) {

    if (size <= 0) {
        fprintf(stderr, "Error: Invalid size (%d) in create_SymmetricEigen. Must be strictly positive.\n", size);
        return NULL;
    }

    if (!A) {
        fprintf(stderr, "Error: Null pointer detected for input matrix in create_SymmetricEigen.\n");
        return NULL;
    }

    SymmetricEigen *eigen = malloc(sizeof(SymmetricEigen));

    if (!eigen) {
        fprintf(stderr, "Error: Memory allocation failed for SymmetricEigen structure.\n");
        return NULL;
    }

    eigen->size = size;

    eigen->A = malloc((size_t)size * size * sizeof(double));
    eigen->values = calloc(size, sizeof(double));
    eigen->V = calloc((size_t)size * size, sizeof(double));

    if (!eigen->A || !eigen->values || !eigen->V) {
        fprintf(stderr, "Error: Memory allocation failed for matrices in create_SymmetricEigen.\n");
        SymmetricEigen_free(eigen);
        return NULL;
    }

    memcpy(eigen->A, A, (size_t)size * size * sizeof(double));

    return eigen;

}

/*
 * How it is computed: the Jacobi method for symmetric matrices
 * ============================================================
 *
 * Goal: A = V * diag(values) * V^T with V orthogonal. Column k of V is then an
 * eigenvector, since A * v_k = values[k] * v_k. This only exists for every matrix
 * when it is SYMMETRIC (spectral theorem): its eigenvalues are real and its
 * eigenvectors can be chosen orthogonal. A non-symmetric matrix may have complex
 * eigenvalues or not enough eigenvectors, which is why it is refused.
 *
 *   1. Start from W = A and V = I. Choose an entry W[p][q] off the diagonal, and turn
 *      it into 0 with a plane rotation J applied on both sides, W <- J * W * J^T. In
 *      rows and columns p and q (with c^2 + s^2 = 1):
 *
 *          row p  <-  c * row p - s * row q          (then the same with the columns)
 *          row q  <-  s * row p + c * row q
 *
 *      W stays symmetric and keeps the eigenvalues of A, because J is orthogonal.
 *      Applying the same rotation to the rows of V^T keeps A = V * W * V^T true.
 *
 *   2. The new W[p][q] is (c^2 - s^2) * W[p][q] + c * s * (W[p][p] - W[q][q]). It is
 *      zero when t = s / c satisfies t^2 + 2 * zeta * t - 1 = 0, with
 *      zeta = (W[q][q] - W[p][p]) / (2 * W[p][q]). As in the SVD, the root of smallest
 *      absolute value (a rotation of at most 45 degrees) is
 *
 *          t = sign(zeta) / (|zeta| + sqrt(1 + zeta^2)),
 *          c = 1 / sqrt(1 + t^2),   s = c * t,
 *
 *      and the diagonal entries simplify to W[p][p] - t * W[p][q] and
 *      W[q][q] + t * W[p][q].
 *
 *   3. A zero made at (p, q) is spoiled by the next rotations, but the sum of the
 *      squares off the diagonal decreases by 2 * W[p][q]^2 at every rotation. So all
 *      the pairs are visited again and again (a visit of all pairs is a "sweep"), until
 *      nothing is left off the diagonal but rounding errors: W is then diagonal, and
 *      holds the eigenvalues. The end is very fast: about 10 sweeps are enough.
 */

/* Sweeps after which the method gives up. About 10 are needed in practice. */
#define EIGEN_MAX_SWEEPS 60

/* Makes W[p][q] = W[q][p] = 0 (W symmetric, n x n) and applies the rotation to rows p and
   q of V_t. See steps 1 and 2 above. */
static void annihilate(double *W, double *V_t, int n, int p, int q) {

    double *w_p = W + (size_t)p * n, *w_q = W + (size_t)q * n;
    double *v_p = V_t + (size_t)p * n, *v_q = V_t + (size_t)q * n;
    double w_pp = w_p[p], w_qq = w_q[q], w_pq = w_p[q];

    double zeta = (w_qq - w_pp) / (2.0 * w_pq);
    double t = (zeta >= 0.0 ? 1.0 : -1.0) / (fabs(zeta) + hypot(1.0, zeta));   /* hypot: no overflow */
    double c = 1.0 / sqrt(1.0 + t * t);
    double s = c * t;

    for (int i = 0; i < n; i++) {

        double x = w_p[i], y = w_q[i];
        w_p[i] = c * x - s * y;
        w_q[i] = s * x + c * y;

        /* Columns p and q are the mirror of rows p and q (the 2 x 2 block is set below). */
        W[(size_t)i * n + p] = w_p[i];
        W[(size_t)i * n + q] = w_q[i];

        x = v_p[i];
        y = v_q[i];
        v_p[i] = c * x - s * y;
        v_q[i] = s * x + c * y;

    }

    w_p[p] = w_pp - t * w_pq;
    w_q[q] = w_qq + t * w_pq;
    w_p[q] = w_q[p] = 0.0;

}

/* Sweeps until W (symmetric, n x n, largest entry 1) is diagonal. V_t must hold the
   identity on entry. Returns 1 on success, 0 without convergence. */
static int diagonalise(double *W, double *V_t, int n) {

    for (int sweep = 0; sweep < EIGEN_MAX_SWEEPS; sweep++) {

        int rotations = 0;

        for (int p = 0; p < n - 1; p++) {
            for (int q = p + 1; q < n; q++) {
                /* W has entries of the order of 1: below DBL_EPSILON, only rounding errors are left. */
                if (fabs(W[(size_t)p * n + q]) > DBL_EPSILON) {
                    annihilate(W, V_t, n, p, q);
                    rotations++;
                }
            }
        }

        if (rotations == 0)
            return 1;

    }

    return 0;

}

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

SymmetricEigen *SymmetricEigen_decomposition(const double *A, int size) {

    SymmetricEigen *eigen = create_SymmetricEigen(A, size);

    if (!eigen) {
        fprintf(stderr, "Error: Failed to create SymmetricEigen structure in SymmetricEigen_decomposition.\n");
        return NULL;
    }

    int n = size;
    size_t entries = (size_t)n * n;

    if (!lab_all_finite(A, entries, n, __func__)) {
        SymmetricEigen_free(eigen);
        return NULL;
    }

    double scale = lab_max_abs(A, entries);

    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            double upper = A[(size_t)i * n + j], lower = A[(size_t)j * n + i];
            if (LAB_NOT_EQUAL(upper, lower, scale)) {
                fprintf(stderr, "Error: Matrix is not symmetric in SymmetricEigen_decomposition (A[%d][%d]=%g, A[%d][%d]=%g).\n",
                        i, j, upper, j, i, lower);
                SymmetricEigen_free(eigen);
                return NULL;
            }
        }
    }

    double *W = malloc(entries * sizeof(double));
    double *V_t = calloc(entries, sizeof(double));      /* eigenvectors in rows: contiguous in memory */
    int *order = malloc(n * sizeof(int));

    if (!W || !V_t || !order) {
        fprintf(stderr, "Error: Memory allocation failed in SymmetricEigen_decomposition.\n");
        free(W);
        free(V_t);
        free(order);
        SymmetricEigen_free(eigen);
        return NULL;
    }

    /* W = A / scale (largest entry 1, so the products cannot overflow), with its lower
       triangle mirrored so that it is exactly symmetric. */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j <= i; j++) {
            double value = (scale > 0.0) ? A[(size_t)i * n + j] / scale : 0.0;
            W[(size_t)i * n + j] = value;
            W[(size_t)j * n + i] = value;
        }
        V_t[(size_t)i * n + i] = 1.0;
    }

    int success = diagonalise(W, V_t, n);

    if (!success)
        fprintf(stderr, "Error: No convergence after %d sweeps in SymmetricEigen_decomposition.\n", EIGEN_MAX_SWEEPS);

    /* Decreasing order: W[order[k]][order[k]] is eigenvalue k (insertion sort, stable). */
    for (int i = 0; i < n; i++) {
        int k = i;
        for (; k > 0 && W[(size_t)order[k - 1] * n + order[k - 1]] < W[(size_t)i * n + i]; k--)
            order[k] = order[k - 1];
        order[k] = i;
    }

    for (int k = 0; success && k < n; k++) {

        eigen->values[k] = W[(size_t)order[k] * n + order[k]] * scale;

        if (!isfinite(eigen->values[k])) {
            fprintf(stderr, "Error: Eigenvalue %d is too large for a double in SymmetricEigen_decomposition (overflow).\n", k);
            success = 0;
        }

        for (int i = 0; i < n; i++)
            eigen->V[(size_t)i * n + k] = V_t[(size_t)order[k] * n + i];

    }

    free(W);
    free(V_t);
    free(order);

    if (!success) {
        SymmetricEigen_free(eigen);
        return NULL;
    }

    return eigen;

}

/**
 * @brief Frees all memory associated with a SymmetricEigen structure.
 *
 * This function releases the memory allocated for A, the eigenvalues and V, as well as
 * the structure itself.
 *
 * @param eigen Pointer to the SymmetricEigen structure to free (NULL is accepted).
 */

void SymmetricEigen_free(SymmetricEigen *eigen) {

    if (!eigen) return;

    free(eigen->A);
    free(eigen->values);
    free(eigen->V);

    free(eigen);

}
