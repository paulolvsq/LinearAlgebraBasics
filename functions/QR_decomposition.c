#include "lab_internal.h"
#include <string.h>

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

QR *create_QR(const double *A, int rows, int columns) {

    if (rows <= 0 || columns <= 0) {
        fprintf(stderr, "Error: Invalid dimensions for QR decomposition (rows=%d, columns=%d). Both must be strictly positive.\n", rows, columns);
        return NULL;
    }

    if (rows < columns) {
        fprintf(stderr, "Error: QR decomposition needs rows >= columns (rows=%d, columns=%d).\n", rows, columns);
        return NULL;
    }

    if (!A) {
        fprintf(stderr, "Error: Null pointer detected for input matrix in create_QR.\n");
        return NULL;
    }

    QR *QR_decomposition = malloc(sizeof(QR));

    if (!QR_decomposition) {
        fprintf(stderr, "Error: Memory allocation failed for QR structure.\n");
        return NULL;
    }

    QR_decomposition->rows = rows;
    QR_decomposition->columns = columns;

    QR_decomposition->A = malloc((size_t)rows * columns * sizeof(double));
    QR_decomposition->Q = malloc((size_t)rows * columns * sizeof(double));
    QR_decomposition->R = calloc((size_t)columns * columns, sizeof(double));

    if (!QR_decomposition->A || !QR_decomposition->Q || !QR_decomposition->R) {
        fprintf(stderr, "Error: Memory allocation failed for matrices in create_QR.\n");
        free(QR_decomposition->A);
        free(QR_decomposition->Q);
        free(QR_decomposition->R);
        free(QR_decomposition);
        return NULL;
    }

    memcpy(QR_decomposition->A, A, (size_t)rows * columns * sizeof(double));
    
    return QR_decomposition;

}

/*
 * Householder QR, shared by QR_decomposition (parallel = 0) and
 * QR_decomposition_parallel (parallel = 1). See lab_internal.h for what a
 * Householder reflection is and how it is applied.
 *
 * With m = rows and n = columns (m >= n):
 *
 *   1. R: W starts as a copy of A. For k = 0 .. n-1, reflection H_k is built
 *      from column k of W, rows k .. m-1, and applied to columns k .. n-1 of W:
 *      it zeroes column k below the diagonal. Then W = H_{n-1} ... H_0 A, upper
 *      triangular in its first n rows: that is R.
 *
 *   2. Q: since every H_k is its own inverse, A = H_0 H_1 ... H_{n-1} W. Only
 *      the first n columns of that product are needed (thin QR), so Q is built
 *      as H_0 (H_1 (... (H_{n-1} [I_n; 0]))): start from the first n columns of
 *      the identity and apply the reflections from the last to the first.
 *      When H_k is applied, columns 0 .. k-1 are still e_0 .. e_{k-1}, which are
 *      zero in rows k .. m-1, so only columns k .. n-1 need updating.
 *
 *   3. Signs: a QR decomposition is unique only up to the signs of the
 *      diagonal of R. Making that diagonal non-negative (flip row k of R and
 *      column k of Q together, which leaves Q * R unchanged) gives the same
 *      convention as the Gram-Schmidt QR this library used before.
 *
 * A column that depends on the previous ones (rank-deficient A) is not an
 * error: its reflection has nothing to zero, R[k][k] is (close to) 0, and Q is
 * still orthonormal. The caller can read the rank from the diagonal of R.
 */

static QR *QR_factorise(const double *A, int rows, int columns, int parallel, const char *caller) {

    QR *QR_decomposition = create_QR(A, rows, columns);

    if (!QR_decomposition) {
        fprintf(stderr, "Error: Failed to create QR decomposition structure in %s.\n", caller);
        return NULL;
    }

    if (!lab_all_finite(A, (size_t)rows * columns, columns, caller)) {
        QR_free(QR_decomposition);
        return NULL;
    }

    int m = rows, n = columns;
    double *Q = QR_decomposition->Q;
    double *R = QR_decomposition->R;

    double *W = malloc((size_t)m * n * sizeof(double));   /* working copy of A, becomes R */
    double *V = malloc((size_t)n * m * sizeof(double));   /* v_k (m - k values) stored at V + k * m */
    double *w = malloc(n * sizeof(double));               /* workspace of lab_reflect_rows */

    if (!W || !V || !w) {
        fprintf(stderr, "Error: Memory allocation failed in %s.\n", caller);
        free(W);
        free(V);
        free(w);
        QR_free(QR_decomposition);
        return NULL;
    }

    memcpy(W, A, (size_t)m * n * sizeof(double));

    /* 1. R = H_{n-1} ... H_0 A */
    for (int k = 0; k < n; k++) {

        double *v = V + (size_t)k * m;

        for (int i = k; i < m; i++)
            v[i - k] = W[(size_t)i * n + k];

        lab_householder_vector(v, m - k);              /* v = 0 if the column is already zero */
        lab_reflect_rows(W, n, k, m, k, n, v, w, parallel);

    }

    /* 2. Q = H_0 H_1 ... H_{n-1} [I_n; 0] */
    memset(Q, 0, (size_t)m * n * sizeof(double));

    for (int i = 0; i < n; i++)
        Q[(size_t)i * n + i] = 1.0;

    for (int k = n - 1; k >= 0; k--)
        lab_reflect_rows(Q, n, k, m, k, n, V + (size_t)k * m, w, parallel);

    /* 3. R = upper triangle of W, with a non-negative diagonal */
    for (int k = 0; k < n; k++) {

        double sign = (W[(size_t)k * n + k] < 0.0) ? -1.0 : 1.0;

        for (int j = 0; j < n; j++)
            R[(size_t)k * n + j] = (j < k) ? 0.0 : sign * W[(size_t)k * n + j];

        if (sign < 0.0)
            for (int i = 0; i < m; i++)
                Q[(size_t)i * n + k] = -Q[(size_t)i * n + k];

    }

    free(W);
    free(V);
    free(w);

    return QR_decomposition;

}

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

QR *QR_decomposition(const double *A, int rows, int columns) {

    return QR_factorise(A, rows, columns, 0, __func__);

}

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

QR *QR_decomposition_parallel(const double *A, int rows, int columns) {

    return QR_factorise(A, rows, columns, 1, __func__);

}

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

double *QR_solve(const QR *factors, const double *b) {

    if (!factors || !b) {
        fprintf(stderr, "Error: Null pointer detected in QR_solve.\n");
        return NULL;
    }

    if (!lab_finite_b(b, factors->rows, __func__))
        return NULL;

    int m = factors->rows, n = factors->columns;
    double *c = calloc(n, sizeof(double));

    if (!c) {
        fprintf(stderr, "Error: Memory allocation failed in QR_solve.\n");
        return NULL;
    }

    /* c = Q^T * b, reading Q row by row */
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            c[j] += factors->Q[(size_t)i * n + j] * b[i];

    double *x = backward_substitution(factors->R, n, c);

    free(c);

    if (!x)
        fprintf(stderr, "Error: Substitution failed in QR_solve (the columns of A must be independent).\n");

    if (x && !lab_no_overflow(x, n, __func__)) {
        free(x);
        return NULL;
    }

    return x;

}

/**
 * @brief Frees all memory associated with a QR decomposition structure.
 *
 * This function releases the memory allocated for the matrices Q, R, and A,
 * as well as the QR structure itself.
 *
 * @param QR_decomposition Pointer to the QR structure to free.
 */

void QR_free(QR *QR_decomposition) {

    if (!QR_decomposition) return;

    free(QR_decomposition->A);
    free(QR_decomposition->Q);
    free(QR_decomposition->R);

    free(QR_decomposition);

}
