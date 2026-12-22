#include "LinearAlgebraBasics.h"
#include <string.h>

/*
 * Checks the Householder QR decomposition (A = Q * R, thin QR):
 * rank-deficient matrices (zero or dependent columns) are decomposed with a
 * zero on the diagonal of R, small-scale matrices are not mistaken for
 * singular ones, Q stays orthonormal for an ill-conditioned matrix, the
 * diagonal of R is non-negative, and the parallel version is bit-identical.
 * Prints "ok"/"FAIL" for each check; the exit code is the number of failures.
 */

/* Largest accepted error for Q^T Q - I and Q R - A (relative to max |A|). */
#define TOLERANCE 1e-13

static int failures = 0;

static void check(int condition, const char *description) {
    printf("%s - %s\n", condition ? "ok  " : "FAIL", description);
    if (!condition) failures++;
}

/* max |X - Y| / max(max |X|, tiny); INFINITY if either pointer is NULL or a value
   is NaN or infinite (fmax would silently ignore a NaN). */
static double relative_difference(const double *X, const double *Y, size_t n) {
    if (!X || !Y) return INFINITY;
    double difference = 0.0, scale = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (!isfinite(X[i]) || !isfinite(Y[i])) return INFINITY;
        difference = fmax(difference, fabs(X[i] - Y[i]));
        scale = fmax(scale, fabs(X[i]));
    }
    return scale > 0.0 ? difference / scale : difference;
}

/* max |Q^T Q - I| for Q (rows x columns); INFINITY if qr is NULL. */
static double orthonormality_error(const QR *qr) {
    if (!qr) return INFINITY;
    int m = qr->rows, n = qr->columns;
    double *Qt = matrix_transpose(qr->Q, m, n);
    double *QtQ = Qt ? sequential_matrix_product(Qt, n, m, qr->Q, m, n) : NULL;
    double *I = generate_identity_matrix(n);
    double value = relative_difference(I, QtQ, (size_t)n * n);
    free(Qt);
    free(QtQ);
    free(I);
    return value;
}

/* max |Q R - A| / max |A|; INFINITY if qr is NULL. */
static double reconstruction_error(const QR *qr, const double *A) {
    if (!qr) return INFINITY;
    int m = qr->rows, n = qr->columns;
    double *QR_product = sequential_matrix_product(qr->Q, m, n, qr->R, n, n);
    double value = relative_difference(A, QR_product, (size_t)m * n);
    free(QR_product);
    return value;
}

/* R upper triangular with a non-negative diagonal. */
static int valid_R(const QR *qr) {
    if (!qr) return 0;
    int n = qr->columns;
    for (int i = 0; i < n; i++)
        for (int j = 0; j <= i; j++) {
            double r = qr->R[i * n + j];
            if (j < i && r != 0.0) return 0;
            if (j == i && !(r >= 0.0)) return 0;
        }
    return 1;
}

/* Sequential and parallel decompositions are bit-identical. */
static int same_factors(const QR *a, const QR *b) {
    if (!a || !b) return 0;
    int m = a->rows, n = a->columns;
    return memcmp(a->Q, b->Q, (size_t)m * n * sizeof(double)) == 0
        && memcmp(a->R, b->R, (size_t)n * n * sizeof(double)) == 0;
}

int main(void) {

    /* Unbuffered stdout keeps the library's stderr messages next to the check that caused them. */
    setvbuf(stdout, NULL, _IONBF, 0);

    /* Fixed seed: the same random matrices on every run (must precede the first generate_matrix_double). */
    /* putenv, not setenv: setenv is POSIX only and missing on Windows (MinGW). */
    putenv("LAB_SEED=2026");

    printf("##################################### SMALL CASES #####################################\n");

    double negative[] = {-3.0};
    QR *qr = QR_decomposition(negative, 1, 1);
    check(qr && qr->Q[0] == -1.0 && qr->R[0] == 3.0, "[[-3]] -> Q = [[-1]], R = [[3]] (non-negative diagonal of R)");
    QR_free(qr);

    double column[] = {3.0, 0.0, 4.0};
    qr = QR_decomposition(column, 3, 1);
    check(qr && fabs(qr->R[0] - 5.0) < TOLERANCE && fabs(qr->Q[0] - 0.6) < TOLERANCE && fabs(qr->Q[1]) < TOLERANCE
          && fabs(qr->Q[2] - 0.8) < TOLERANCE, "single column [3, 0, 4] -> Q = [0.6, 0, 0.8], R = [[5]]");
    QR_free(qr);

    /* Small but perfectly invertible: the old absolute threshold rejected it as singular. */
    double small[] = {1e-6, 0.0, 0.0,
                      0.0, 1e-6, 0.0,
                      0.0, 0.0, 1e-6};
    double identity3[] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    qr = QR_decomposition(small, 3, 3);
    /* Compared by value, not with memcmp: the reflections may leave -0.0 where 0.0 is expected. */
    check(qr && relative_difference(identity3, qr->Q, 9) == 0.0 && relative_difference(small, qr->R, 9) == 0.0,
          "1e-6 * I -> Q = I, R = 1e-6 * I exactly");
    QR_free(qr);

    printf("##################################### RANK-DEFICIENT MATRICES #####################################\n");

    double zero_column[] = {0.0, 1.0,
                            0.0, 1.0};
    qr = QR_decomposition(zero_column, 2, 2);
    QR *qr_parallel = QR_decomposition_parallel(zero_column, 2, 2);
    check(qr != NULL, "zero column: decomposed (it returned NULL before)");
    check(qr && qr->R[0] == 0.0, "zero column: R[0][0] = 0");
    check(orthonormality_error(qr) < TOLERANCE, "zero column: Q^T * Q = I");
    check(reconstruction_error(qr, zero_column) < TOLERANCE, "zero column: Q * R = A");
    check(same_factors(qr, qr_parallel), "zero column: parallel gives the same factors");
    QR_free(qr);
    QR_free(qr_parallel);

    /* Column 2 = column 0 + column 1: rank 2. */
    double dependent[] = {1.0, 2.0, 3.0,
                          4.0, 0.0, 4.0,
                          2.0, 1.0, 3.0,
                          0.0, 5.0, 5.0};
    qr = QR_decomposition(dependent, 4, 3);
    check(valid_R(qr), "dependent columns (4 x 3, rank 2): R upper triangular, non-negative diagonal");
    check(qr && qr->R[0] > 1.0 && qr->R[4] > 1.0 && qr->R[8] < TOLERANCE * 10.0,
          "dependent columns: R[0][0], R[1][1] > 0 and R[2][2] = 0 (rank 2)");
    check(orthonormality_error(qr) < TOLERANCE, "dependent columns: Q^T * Q = I");
    check(reconstruction_error(qr, dependent) < TOLERANCE, "dependent columns: Q * R = A");
    QR_free(qr);

    printf("##################################### ILL-CONDITIONED MATRIX (200 x 100, CONDITION 1e12) #####################################\n");

    /* A = U * S * V^T with U (200 x 100) and V (100 x 100) orthonormal and singular values
       S from 1 down to 1e-12: Gram-Schmidt lost about 5e-5 of orthogonality on this matrix. */
    int m = 200, n = 100;
    double *G = generate_matrix_double(m, n);
    double *H = generate_matrix_double(n, n);
    QR *qr_U = QR_decomposition(G, m, n);
    QR *qr_V = QR_decomposition(H, n, n);
    double *Vt = qr_V ? matrix_transpose(qr_V->Q, n, n) : NULL;
    double *US = qr_U ? malloc((size_t)m * n * sizeof(double)) : NULL;
    for (int i = 0; US && i < m; i++)
        for (int j = 0; j < n; j++)
            US[i * n + j] = qr_U->Q[i * n + j] * pow(1e12, -(double)j / (n - 1));
    double *A = (US && Vt) ? sequential_matrix_product(US, m, n, Vt, n, n) : NULL;
    qr = A ? QR_decomposition(A, m, n) : NULL;
    qr_parallel = A ? QR_decomposition_parallel(A, m, n) : NULL;
    check(orthonormality_error(qr) < TOLERANCE, "Q^T * Q = I to 1e-13");
    check(reconstruction_error(qr, A) < TOLERANCE, "Q * R = A");
    check(valid_R(qr), "R upper triangular, non-negative diagonal");
    check(same_factors(qr, qr_parallel), "QR_decomposition_parallel gives bit-identical factors");
    QR_free(qr);
    QR_free(qr_parallel);

    printf("##################################### RANDOM TALL MATRIX (300 x 120) #####################################\n");

    int rows = 300, columns = 120;
    double *T = generate_matrix_double(rows, columns);
    qr = QR_decomposition(T, rows, columns);
    qr_parallel = QR_decomposition_parallel(T, rows, columns);
    check(orthonormality_error(qr) < TOLERANCE, "Q^T * Q = I");
    check(reconstruction_error(qr, T) < TOLERANCE, "Q * R = A");
    check(valid_R(qr), "R upper triangular, non-negative diagonal");
    check(same_factors(qr, qr_parallel), "QR_decomposition_parallel gives bit-identical factors");
    check(qr && memcmp(qr->A, T, (size_t)rows * columns * sizeof(double)) == 0, "QR->A is still A");
    QR_free(qr);
    QR_free(qr_parallel);

    printf("%d check(s) failed.\n", failures);

    free(G);
    free(H);
    QR_free(qr_U);
    QR_free(qr_V);
    free(Vt);
    free(US);
    free(A);
    free(T);

    return failures;

}
