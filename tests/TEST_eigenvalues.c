#include "LinearAlgebraBasics.h"

/*
 * Checks matrix_eigenvalues on matrices whose eigenvalues are known: singular
 * matrices, eigenvalues of opposite signs, non-symmetric matrices, repeated
 * eigenvalues, block-diagonal matrices, and larger matrices (up to 200 x 200)
 * built as Q D Q^T or S D S^-1 from a chosen diagonal D. The eigenvalues are sorted before being compared. Prints
 * "ok"/"FAIL" for each check; the exit code is the number of failures.
 */

/* Largest accepted error, relative to the largest absolute eigenvalue (purely relative:
   an absolute floor would accept wrong eigenvalues of a matrix with tiny entries). */
#define TOLERANCE 1e-9

/* Settings passed to matrix_eigenvalues. */
#define MAX_ITER 10000
#define TOL 1e-13

static int failures = 0;

static void check(int condition, const char *description) {
    printf("%s - %s\n", condition ? "ok  " : "FAIL", description);
    if (!condition) failures++;
}

static int compare_doubles(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* Computes the eigenvalues of A (n x n), sorts them and compares them with the
   sorted expected values: max |difference| <= TOLERANCE * max |expected| (or TOLERANCE
   if every expected value is 0).
   Fails on NULL or on a NaN/infinite eigenvalue. */
static int same_eigenvalues(double *A, int n, const double *expected) {
    double *eigenvalues = matrix_eigenvalues(A, n, n, MAX_ITER, TOL);
    if (!eigenvalues) return 0;
    qsort(eigenvalues, n, sizeof(double), compare_doubles);
    double scale = 0.0, difference = 0.0;
    int finite = 1;
    for (int i = 0; i < n; i++) {
        if (!isfinite(eigenvalues[i])) finite = 0;
        scale = fmax(scale, fabs(expected[i]));
        difference = fmax(difference, fabs(eigenvalues[i] - expected[i]));
    }
    free(eigenvalues);
    if (scale == 0.0) scale = 1.0;
    return finite && difference <= TOLERANCE * scale;
}

/* Diagonal n x n matrix with D[i][i] = d[i]. */
static double *diagonal_matrix(const double *d, int n) {
    double *D = calloc((size_t)n * n, sizeof(double));
    if (D)
        for (int i = 0; i < n; i++) D[i * n + i] = d[i];
    return D;
}

/* X * D * Y for n x n matrices; NULL if any step fails. */
static double *triple_product(double *X, double *D, double *Y, int n) {
    double *XD = (X && D) ? sequential_matrix_product(X, n, n, D, n, n) : NULL;
    double *XDY = (XD && Y) ? sequential_matrix_product(XD, n, n, Y, n, n) : NULL;
    free(XD);
    return XDY;
}

int main(void) {

    /* Unbuffered stdout keeps the library's stderr messages next to the check that caused them. */
    setvbuf(stdout, NULL, _IONBF, 0);

    /* Fixed seed: the same random matrices on every run (must precede the first generate_matrix_double). */
    /* putenv, not setenv: setenv is POSIX only and missing on Windows (MinGW). */
    putenv("LAB_SEED=2026");

    printf("##################################### SMALL MATRICES #####################################\n");

    double one[] = {-7.5};
    double one_expected[] = {-7.5};
    check(same_eigenvalues(one, 1, one_expected), "[[-7.5]] -> {-7.5}");

    double singular[] = {1.0, 1.0, 1.0, 1.0};
    double singular_expected[] = {0.0, 2.0};
    check(same_eigenvalues(singular, 2, singular_expected), "[[1, 1], [1, 1]] (singular) -> {0, 2}");

    double swap[] = {0.0, 1.0, 1.0, 0.0};
    double swap_expected[] = {-1.0, 1.0};
    check(same_eigenvalues(swap, 2, swap_expected), "[[0, 1], [1, 0]] (opposite signs) -> {-1, 1}");

    double non_symmetric[] = {4.0, 1.0, 2.0, 3.0};
    double non_symmetric_expected[] = {2.0, 5.0};
    check(same_eigenvalues(non_symmetric, 2, non_symmetric_expected), "[[4, 1], [2, 3]] (non-symmetric) -> {2, 5}");

    double rank_one[] = {1.0, 2.0, 3.0,
                         2.0, 4.0, 6.0,
                         3.0, 6.0, 9.0};
    double rank_one_expected[] = {0.0, 0.0, 14.0};
    check(same_eigenvalues(rank_one, 3, rank_one_expected), "v * v^T with v = [1, 2, 3] (rank 1) -> {0, 0, 14}");

    double triangular[] = {1.0, 5.0, 7.0,
                           0.0, 2.0, 9.0,
                           0.0, 0.0, 3.0};
    double triangular_expected[] = {1.0, 2.0, 3.0};
    check(same_eigenvalues(triangular, 3, triangular_expected), "upper triangular -> its diagonal {1, 2, 3}");
    double *eigenvalues = matrix_eigenvalues(triangular, 3, 3, 0, TOL);
    check(eigenvalues != NULL, "upper triangular: already converged, max_iter = 0 is enough");
    free(eigenvalues);

    double *identity = generate_identity_matrix(4);
    double identity_expected[] = {1.0, 1.0, 1.0, 1.0};
    check(same_eigenvalues(identity, 4, identity_expected), "4 x 4 identity -> {1, 1, 1, 1}");

    double rotation[] = {0.0, -1.0, 1.0, 0.0};
    check(matrix_eigenvalues(rotation, 2, 2, MAX_ITER, TOL) == NULL, "rotation (complex eigenvalues +-i) -> NULL");

    printf("##################################### SYMMETRIC Q * D * Q^T (40 x 40) #####################################\n");

    /* Q orthonormal (from a QR decomposition): Q D Q^T has exactly the eigenvalues in d,
       here with zeros, pairs of opposite signs and repeated values. */
    int n = 40;
    double d[40];
    for (int i = 0; i < n; i++) d[i] = (i % 2 ? -1.0 : 1.0) * (double)(i / 2);   /* 0, -0, 1, -1, 2, -2, ... */
    double *B = generate_matrix_double(n, n);
    QR *qr = QR_decomposition(B, n, n);
    double *Qt = qr ? matrix_transpose(qr->Q, n, n) : NULL;
    double *D = diagonal_matrix(d, n);
    double *symmetric = triple_product(qr ? qr->Q : NULL, D, Qt, n);
    double d_sorted[40];
    for (int i = 0; i < n; i++) d_sorted[i] = d[i];
    qsort(d_sorted, n, sizeof(double), compare_doubles);
    check(symmetric && same_eigenvalues(symmetric, n, d_sorted), "eigenvalues 0, 0, +-1, +-2, ..., +-19 recovered");

    printf("##################################### NON-SYMMETRIC S * D * S^-1 (20 x 20) #####################################\n");

    int m = 20;
    double e[20];
    for (int i = 0; i < m; i++) e[i] = (double)(i - 7) * 1.5;                   /* -10.5 .. 18, with 0 */
    double *S = generate_matrix_double(m, m);
    for (int i = 0; S && i < m; i++) S[i * m + i] += 100.0 * m;                 /* well conditioned */
    double *S_inverse = S ? matrix_inverse(S, m) : NULL;
    double *E = diagonal_matrix(e, m);
    double *similar = triple_product(S, E, S_inverse, m);
    check(similar && same_eigenvalues(similar, m, e), "eigenvalues -10.5, -9, ..., 0, ..., 18 recovered");

    printf("##################################### A^T * A, A 3 x 5 (singular, as in an SVD) #####################################\n");

    double *A = generate_matrix_double(3, 5);
    double *At = A ? matrix_transpose(A, 3, 5) : NULL;
    double *AtA = At ? sequential_matrix_product(At, 5, 3, A, 3, 5) : NULL;
    eigenvalues = AtA ? matrix_eigenvalues(AtA, 5, 5, MAX_ITER, TOL) : NULL;
    check(eigenvalues != NULL, "matrix_eigenvalues succeeds on the rank-3 matrix A^T * A (5 x 5)");
    if (eigenvalues) {
        qsort(eigenvalues, 5, sizeof(double), compare_doubles);
        double largest = eigenvalues[4], sum = 0.0, sum_squares = 0.0, frobenius = frobenius_norm(AtA, 5, 5);
        for (int i = 0; i < 5; i++) {
            sum += eigenvalues[i];
            sum_squares += eigenvalues[i] * eigenvalues[i];
        }
        check(fabs(eigenvalues[0]) < TOLERANCE * largest && fabs(eigenvalues[1]) < TOLERANCE * largest,
              "two zero eigenvalues (rank 3)");
        check(eigenvalues[2] > TOLERANCE * largest, "three positive eigenvalues");
        check(fabs(sum - matrix_trace(AtA, 5)) < TOLERANCE * largest, "sum = trace");
        check(fabs(sum_squares - frobenius * frobenius) < TOLERANCE * largest * largest, "sum of squares = ||A^T A||_F^2 (symmetric)");
    }

    printf("##################################### SCALE INVARIANCE #####################################\n");

    /* tol is relative to the largest |A[i][j]|: at any scale s, the eigenvalues are those of
       the base matrix times s. With an absolute tol, the 1e-15 case returned its diagonal
       {3e-15, 4e-15} as if it had converged. */
    double base[] = {4.0, 1.0, 2.0, 3.0};
    double scales[] = {1e-15, 1.0, 1e9};
    char description[160];
    for (int t = 0; t < 3; t++) {
        double s = scales[t];
        double scaled[4], scaled_expected[2] = {2.0 * s, 5.0 * s};
        for (int i = 0; i < 4; i++) scaled[i] = s * base[i];
        snprintf(description, sizeof description, "[[4, 1], [2, 3]] * %g -> {2, 5} * %g", s, s);
        check(same_eigenvalues(scaled, 2, scaled_expected), description);
    }

    double zero[9] = {0.0};
    double zero_expected[3] = {0.0, 0.0, 0.0};
    check(same_eigenvalues(zero, 3, zero_expected), "all-zero 3 x 3 matrix -> {0, 0, 0}");

    printf("##################################### HESSENBERG FORM #####################################\n");

    /* Block diagonal: the subdiagonal entry between the blocks is zero, so the Hessenberg
       matrix splits in two; each block must still converge. */
    double blocks[] = {0.0, 1.0, 0.0, 0.0,
                       1.0, 0.0, 0.0, 0.0,
                       0.0, 0.0, 4.0, 1.0,
                       0.0, 0.0, 2.0, 3.0};
    double blocks_expected[] = {-1.0, 1.0, 2.0, 5.0};
    check(same_eigenvalues(blocks, 4, blocks_expected), "block diagonal [[0, 1], [1, 0]] + [[4, 1], [2, 3]] -> {-1, 1, 2, 5}");

    /* 200 x 200 Q D Q^T: before the Hessenberg reduction, each QR step cost O(n^3) and a
       matrix of this size took seconds (400 x 400: 22 s); now O(n^2) per step. */
    int big = 200;
    double *d_big = malloc(big * sizeof(double));
    double *d_big_sorted = malloc(big * sizeof(double));
    for (int i = 0; d_big && i < big; i++) d_big[i] = (double)((i * 37) % big) - 60.0;   /* -60 .. 139, all distinct */
    double *B_big = generate_matrix_double(big, big);
    QR *qr_big = QR_decomposition(B_big, big, big);
    double *Qt_big = qr_big ? matrix_transpose(qr_big->Q, big, big) : NULL;
    double *D_big = d_big ? diagonal_matrix(d_big, big) : NULL;
    double *symmetric_big = triple_product(qr_big ? qr_big->Q : NULL, D_big, Qt_big, big);
    for (int i = 0; d_big && d_big_sorted && i < big; i++) d_big_sorted[i] = d_big[i];
    if (d_big_sorted) qsort(d_big_sorted, big, sizeof(double), compare_doubles);
    check(symmetric_big && d_big_sorted && same_eigenvalues(symmetric_big, big, d_big_sorted), "200 x 200 Q D Q^T: eigenvalues -60 .. 139 recovered");

    /* A wrong Wilkinson shift would still give the right result, only more slowly, so the
       number of steps is limited too. Measured: 411 steps, and more than 650 with a wrong
       shift. For a 2 x 2 matrix, the shift is an eigenvalue: one step is enough. */
    double *few_steps = symmetric_big ? matrix_eigenvalues(symmetric_big, big, big, 500, TOL) : NULL;
    check(few_steps != NULL, "200 x 200 Q D Q^T: at most 500 QR steps");
    free(few_steps);
    few_steps = matrix_eigenvalues(base, 2, 2, 1, TOL);
    check(few_steps != NULL, "[[4, 1], [2, 3]]: one QR step is enough");
    free(few_steps);
    free(d_big);
    free(d_big_sorted);
    free(B_big);
    QR_free(qr_big);
    free(Qt_big);
    free(D_big);
    free(symmetric_big);

    printf("%d check(s) failed.\n", failures);

    free(identity);
    free(B);
    QR_free(qr);
    free(Qt);
    free(D);
    free(symmetric);
    free(S);
    free(S_inverse);
    free(E);
    free(similar);
    free(A);
    free(At);
    free(AtA);
    free(eigenvalues);

    return failures;

}
