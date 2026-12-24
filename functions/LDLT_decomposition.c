#include "lab_internal.h"
#include <string.h>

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

LDLT *create_LDLT(const double *A, int size) {

    if (!A) {
	fprintf(stderr, "Error: Null pointer detected for input matrix A in create_LDLT.\n");
	return NULL;
    }

    if (size <= 0) {
	fprintf(stderr, "Error: Invalid size (%d). Must be strictly positive.\n", size);
	return NULL;
    }

    LDLT *LDLT_decomposition = malloc(sizeof(LDLT));

    if (!LDLT_decomposition) {
	fprintf(stderr, "Error: Memory allocation failed for LDLT structure.\n");
	return NULL;
    }

    LDLT_decomposition->size = size;

    LDLT_decomposition->A = malloc((size_t)size * size * sizeof(double));
    LDLT_decomposition->L = calloc((size_t)size * size, sizeof(double));
    LDLT_decomposition->D = calloc((size_t)size * size, sizeof(double));
    LDLT_decomposition->L_t = calloc((size_t)size * size, sizeof(double));
    LDLT_decomposition->P = malloc(size * sizeof(int));

    if (!LDLT_decomposition->A || !LDLT_decomposition->L || !LDLT_decomposition->D || !LDLT_decomposition->L_t
        || !LDLT_decomposition->P) {
        fprintf(stderr, "Error: Memory allocation failed for matrices in LDLT structure.\n");
        LDLT_free(LDLT_decomposition);
        return NULL;
    }

    memcpy(LDLT_decomposition->A, A, (size_t)size * size * sizeof(double));

    for (int i = 0; i < size; i++)
        LDLT_decomposition->P[i] = i;

    return LDLT_decomposition;

}

/*
 * How the decomposition works (Bunch-Kaufman pivoting, as in LAPACK's dsytrf)
 * ------------------------------------------------------------------------------
 *
 * Without pivoting, LDL^T divides by D[k][k] at every step: a zero D[k][k] makes
 * an invertible matrix fail (e.g. [[0, 1], [1, 0]]), and a small one makes L
 * huge and the result inaccurate (9 digits were lost on a 3 x 3 example).
 * Swapping only rows, as LU does, would break the symmetry. Bunch-Kaufman swaps a
 * row AND the matching column (P A P^T stays symmetric) and, when no single
 * diagonal entry is a good pivot, takes a 2 x 2 block as pivot. The result is
 *
 *     P A P^T = L D L^T,
 *
 * with L unit lower triangular and D symmetric block diagonal (1 x 1 and 2 x 2
 * blocks). The growth of the entries during the elimination is bounded, so the
 * decomposition is stable for every symmetric matrix.
 *
 * W is a working copy of A. At step k, with the active part W[k..n-1][k..n-1]:
 *
 *   colmax = largest |W[i][k]| below the diagonal (row imax),
 *   rowmax = largest |W[imax][j]|, j != imax, in row imax of the active part.
 *
 *   1. |W[k][k]| >= ALPHA * colmax                 -> 1 x 1 pivot W[k][k] as is.
 *   2. |W[k][k]| * rowmax >= ALPHA * colmax^2      -> 1 x 1 pivot W[k][k] as is.
 *   3. |W[imax][imax]| >= ALPHA * rowmax           -> swap k and imax, 1 x 1 pivot.
 *   4. otherwise                                   -> swap k + 1 and imax, 2 x 2 pivot
 *                                                     made of rows/columns k, k + 1.
 *
 * ALPHA = (1 + sqrt(17)) / 8 minimises the bound on the growth. A 2 x 2 pivot
 * E = [[a, b], [b, c]] (after the swap, b = colmax and c = old W[imax][imax]) is
 * always invertible: case 2 failed, so |a| rowmax < ALPHA colmax^2, and case 3
 * failed, so |c| < ALPHA rowmax; multiplying, |a c| < ALPHA^2 colmax^2 < colmax^2,
 * hence det(E) = a c - colmax^2 < 0.
 *
 * Elimination with a 1 x 1 pivot d:  L[i][k] = W[i][k] / d, and
 *     W[i][j] -= L[i][k] * W[j][k]   for i, j > k.
 * With a 2 x 2 pivot E:  [L[i][k], L[i][k+1]] = [W[i][k], W[i][k+1]] E^-1, and
 *     W[i][j] -= L[i][k] * W[j][k] + L[i][k+1] * W[j][k+1]   for i, j > k + 1.
 * Only the lower triangle is computed and then mirrored, so W stays exactly
 * symmetric despite rounding.
 *
 * If colmax and |W[k][k]| are both negligible (at most LAB_EPSILON times the
 * largest |A[i][j]|), column k is zero: the matrix is singular, D[k][k] is set
 * to exactly 0 and the decomposition goes on, as LU does.
 */

/* (1 + sqrt(17)) / 8 */
#define BUNCH_KAUFMAN_ALPHA 0.6403882032022076

/* Swaps index p and q in the symmetric matrix W (rows and columns), in the
   multipliers already computed (columns 0 .. k-1 of L) and in P. */
static void symmetric_swap(double *W, double *L, int *P, int n, int k, int p, int q) {

    for (int j = 0; j < n; j++) {               /* rows p and q */
        double t = W[(size_t)p * n + j];
        W[(size_t)p * n + j] = W[(size_t)q * n + j];
        W[(size_t)q * n + j] = t;
    }

    for (int i = 0; i < n; i++) {               /* columns p and q */
        double t = W[(size_t)i * n + p];
        W[(size_t)i * n + p] = W[(size_t)i * n + q];
        W[(size_t)i * n + q] = t;
    }

    for (int j = 0; j < k; j++) {
        double t = L[(size_t)p * n + j];
        L[(size_t)p * n + j] = L[(size_t)q * n + j];
        L[(size_t)q * n + j] = t;
    }

    int t = P[p];
    P[p] = P[q];
    P[q] = t;

}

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

LDLT *LDLT_decomposition(const double *A, int size) {

    if (!A) {
        fprintf(stderr, "Error: Null pointer detected for input matrix A in LDLT_decomposition.\n");
        return NULL;
    }

    if (size <= 0) {
        fprintf(stderr, "Error: Invalid size (%d). Must be strictly positive.\n", size);
        return NULL;
    }

    if (!lab_all_finite(A, (size_t)size * size, size, __func__))
        return NULL;

    /* Scale of the relative tests below (see lab_max_abs in lab_internal.h). */
    double scale = lab_max_abs(A, (size_t)size * size);
    double zero_threshold = LAB_EPSILON * scale;

    for (int i = 0; i < size; i++) {
        for (int j = i + 1; j < size; j++) {
            if (LAB_NOT_EQUAL(A[(size_t)i * size + j], A[(size_t)j * size + i], scale)) {
                fprintf(stderr, "Error: Matrix is not symmetric in LDLT_decomposition (A[%d][%d]=%g, A[%d][%d]=%g).\n",
                        i, j, A[(size_t)i * size + j], j, i, A[(size_t)j * size + i]);
                return NULL;
            }
        }
    }

    LDLT *LDLT_decomp = create_LDLT(A, size);

    if (!LDLT_decomp) {
        fprintf(stderr, "Error: Failed to create LDLT decomposition structure.\n");
        return NULL;
    }

    int n = size;
    double *L = LDLT_decomp->L, *D = LDLT_decomp->D;
    int *P = LDLT_decomp->P;
    double *W = malloc((size_t)n * n * sizeof(double));

    if (!W) {
        fprintf(stderr, "Error: Memory allocation failed in LDLT_decomposition.\n");
        LDLT_free(LDLT_decomp);
        return NULL;
    }

    /* W = A with its lower triangle mirrored, so that W is exactly symmetric even when
       A is symmetric only up to LAB_NOT_EQUAL. */
    for (int i = 0; i < n; i++)
        for (int j = 0; j <= i; j++)
            W[(size_t)i * n + j] = W[(size_t)j * n + i] = A[(size_t)i * n + j];

    for (int i = 0; i < n; i++)
        L[(size_t)i * n + i] = 1.0;

    int k = 0;

    while (k < n) {

        /* Pivot choice (see the comment above). */
        double diagonal = fabs(W[(size_t)k * n + k]);
        double colmax = 0.0;
        int imax = k;

        for (int i = k + 1; i < n; i++) {
            if (fabs(W[(size_t)i * n + k]) > colmax) {
                colmax = fabs(W[(size_t)i * n + k]);
                imax = i;
            }
        }

        if (fmax(diagonal, colmax) <= zero_threshold) {
            /* Negligible column: singular matrix, zero 1 x 1 block. */
            for (int i = k; i < n; i++)
                W[(size_t)i * n + k] = W[(size_t)k * n + i] = 0.0;
            D[(size_t)k * n + k] = 0.0;
            k++;
            continue;
        }

        int step = 1;                       /* pivot size: 1 or 2 */
        int swap_with = k;                  /* index brought to position k (or k + 1 if step = 2) */

        if (diagonal < BUNCH_KAUFMAN_ALPHA * colmax) {

            double rowmax = 0.0;

            for (int j = k; j < n; j++)
                if (j != imax && fabs(W[(size_t)imax * n + j]) > rowmax)
                    rowmax = fabs(W[(size_t)imax * n + j]);

            if (diagonal * rowmax >= BUNCH_KAUFMAN_ALPHA * colmax * colmax) {
                /* case 2: W[k][k] is still a good pivot */
            } else if (fabs(W[(size_t)imax * n + imax]) >= BUNCH_KAUFMAN_ALPHA * rowmax) {
                swap_with = imax;           /* case 3 */
            } else {
                step = 2;                   /* case 4 */
                swap_with = imax;
            }

        }

        int target = k + step - 1;          /* k for a 1 x 1 pivot, k + 1 for a 2 x 2 one */

        if (swap_with != target)
            symmetric_swap(W, L, P, n, k, target, swap_with);

        if (step == 1) {

            double d = W[(size_t)k * n + k];

            for (int i = k + 1; i < n; i++)
                L[(size_t)i * n + k] = W[(size_t)i * n + k] / d;

            for (int i = k + 1; i < n; i++)
                for (int j = k + 1; j <= i; j++)
                    W[(size_t)i * n + j] = W[(size_t)j * n + i] = W[(size_t)i * n + j] - L[(size_t)i * n + k] * W[(size_t)j * n + k];

            D[(size_t)k * n + k] = d;

        } else {

            double a = W[(size_t)k * n + k], b = W[(size_t)(k + 1) * n + k], c = W[(size_t)(k + 1) * n + (k + 1)];
            double det = a * c - b * b;     /* < 0, see the comment above */

            /* [L[i][k], L[i][k+1]] = [W[i][k], W[i][k+1]] E^-1, E^-1 = [[c, -b], [-b, a]] / det */
            for (int i = k + 2; i < n; i++) {
                double w0 = W[(size_t)i * n + k], w1 = W[(size_t)i * n + (k + 1)];
                L[(size_t)i * n + k] = (c * w0 - b * w1) / det;
                L[(size_t)i * n + (k + 1)] = (a * w1 - b * w0) / det;
            }

            for (int i = k + 2; i < n; i++)
                for (int j = k + 2; j <= i; j++)
                    W[(size_t)i * n + j] = W[(size_t)j * n + i] = W[(size_t)i * n + j]
                        - L[(size_t)i * n + k] * W[(size_t)j * n + k] - L[(size_t)i * n + (k + 1)] * W[(size_t)j * n + (k + 1)];

            D[(size_t)k * n + k] = a;
            D[(size_t)k * n + (k + 1)] = D[(size_t)(k + 1) * n + k] = b;
            D[(size_t)(k + 1) * n + (k + 1)] = c;

        }

        k += step;

    }

    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            LDLT_decomp->L_t[(size_t)j * n + i] = L[(size_t)i * n + j];

    free(W);

    return LDLT_decomp;

}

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

double *LDLT_solve(const LDLT *factors, const double *b) {

    if (!factors || !b) {
        fprintf(stderr, "Error: Null pointer detected in LDLT_solve.\n");
        return NULL;
    }

    if (!lab_finite_b(b, factors->size, __func__))
        return NULL;

    int n = factors->size;
    const double *L = factors->L, *D = factors->D;
    const int *P = factors->P;
    double *y = malloc(n * sizeof(double));             /* holds P * b, z, w, then y */
    double *x = malloc(n * sizeof(double));

    if (!y || !x) {
        fprintf(stderr, "Error: Memory allocation failed in LDLT_solve.\n");
        free(y);
        free(x);
        return NULL;
    }

    for (int i = 0; i < n; i++)
        y[i] = b[P[i]];

    /* L * z = P * b. L has ones on its diagonal, so there is no division, and nothing to
       compare with a threshold as forward_substitution does: Bunch-Kaufman does not
       bound the other entries of L. */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < i; j++)
            y[i] -= L[(size_t)i * n + j] * y[j];

    /* D * w = z */
    for (int k = 0; k < n; k++) {

        double a = D[(size_t)k * n + k];

        if (k + 1 < n && D[(size_t)(k + 1) * n + k] != 0.0) {

            /* 2 x 2 block [[a, b], [b, c]]. Both equations are divided by b (never 0 here), so
               that the determinant cannot overflow: [[a / b, 1], [1, c / b]] * w = z / b.
               That determinant is never 0: it is between -1.42 and -0.58, because the
               pivoting ensures |a * c| < 0.42 b^2. */
            double off = D[(size_t)(k + 1) * n + k];
            double p = a / off, q = D[(size_t)(k + 1) * n + (k + 1)] / off;
            double z0 = y[k] / off, z1 = y[k + 1] / off;
            double det = p * q - 1.0;
            y[k] = (q * z0 - z1) / det;
            y[k + 1] = (p * z1 - z0) / det;
            k++;

        } else if (a == 0.0) {

            /* LDLT_decomposition sets negligible pivots to exactly 0. */
            fprintf(stderr, "Error: Singular matrix detected in LDLT_solve (zero block %d in D).\n", k);
            free(y);
            free(x);
            return NULL;

        } else {
            y[k] /= a;
        }

    }

    /* L^T * y = w */
    for (int i = n - 1; i >= 0; i--)
        for (int j = i + 1; j < n; j++)
            y[i] -= factors->L_t[(size_t)i * n + j] * y[j];

    for (int i = 0; i < n; i++)
        x[P[i]] = y[i];

    free(y);

    if (!lab_no_overflow(x, n, __func__)) {
        free(x);
        return NULL;
    }

    return x;

}

/**
 * @brief Frees all memory associated with an LDLT decomposition structure.
 *
 * This function releases the memory allocated for the matrices A, L, D, Lᵀ and
 * the permutation P, as well as the LDLT structure itself.
 *
 * @param LDLT_decomposition Pointer to the LDLT structure to free.
 */

void LDLT_free(LDLT *LDLT_decomposition) {

    if (!LDLT_decomposition) return;

    free(LDLT_decomposition->A);
    free(LDLT_decomposition->L);
    free(LDLT_decomposition->L_t);
    free(LDLT_decomposition->D);
    free(LDLT_decomposition->P);
    
    free(LDLT_decomposition);

}

