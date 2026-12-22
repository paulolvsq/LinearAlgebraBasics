#include "LinearAlgebraBasics.h"

/*
 * Checks mathematical properties on random matrices generated with a fixed
 * seed: PA = LU, A = QR with Q orthonormal, A * A^-1 = I, Ax = b, A = LL^T,
 * A = LDL^T, parallel products equal to sequential ones, trace and determinant
 * against the eigenvalues, every decomposition keeps an unchanged copy of A, and
 * the zero tests do not depend on the scale of the matrix, and generate_matrix_double
 * leaves the C library's rand() alone. Only "ok"/"FAIL" is printed (the exact errors
 * depend on the platform and the number of threads); the exit code is the
 * number of failures.
 */

/* Largest accepted relative error for the well-conditioned matrices below. */
#define TOLERANCE 1e-9

static int failures = 0;

static void check(int condition, const char *description) {
    printf("%s - %s\n", condition ? "ok  " : "FAIL", description);
    if (!condition) failures++;
}

/* max |X - Y| / max |X| over n values; INFINITY if either pointer is NULL or a value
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

/* P * A: row i is row P[i] of A (n x n). NULL if P or A is NULL. */
static double *permute_rows(const double *A, const int *P, int n) {
    if (!A || !P) return NULL;
    double *PA = malloc((size_t)n * n * sizeof(double));
    if (PA)
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) PA[i * n + j] = A[P[i] * n + j];
    return PA;
}

/* P * A * P^T for a symmetric permutation P (LDLT): entry (i, j) is A[P[i]][P[j]]. NULL if P or A is NULL. */
static double *permute_symmetric(const double *A, const int *P, int n) {
    if (!A || !P) return NULL;
    double *PAPt = malloc((size_t)n * n * sizeof(double));
    if (PAPt)
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) PAPt[i * n + j] = A[P[i] * n + P[j]];
    return PAPt;
}

/* Random n x n matrix made strictly diagonally dominant: well conditioned and invertible. */
static double *dominant_matrix(int n) {
    double *M = generate_matrix_double(n, n);
    if (M)
        for (int i = 0; i < n; i++) M[i * n + i] += 100.0 * n;
    return M;
}

/* Random symmetric positive definite n x n matrix: B^T B + n I. */
static double *spd_matrix(int n) {
    double *B = generate_matrix_double(n, n);
    double *Bt = matrix_transpose(B, n, n);
    double *S = sequential_matrix_product(Bt, n, n, B, n, n);
    if (S)
        for (int i = 0; i < n; i++) S[i * n + i] += n;
    free(B);
    free(Bt);
    return S;
}

int main(void) {

    /* Unbuffered stdout keeps the library's stderr messages next to the check that caused them. */
    setvbuf(stdout, NULL, _IONBF, 0);

    /* Fixed seed: the same matrices on every run (must precede the first generate_matrix_double). */
    /* putenv, not setenv: setenv is POSIX only and missing on Windows (MinGW). */
    putenv("LAB_SEED=2026");

    int n = 30;
    size_t nn = (size_t)n * n;
    double *I = generate_identity_matrix(n);

    printf("##################################### LU #####################################\n");

    double *A = dominant_matrix(n);
    LU *factors = LU_decomposition(A, n, n);
    LU *factors_parallel = LU_decomposition_parallel(A, n, n);
    double *LU_product = factors ? sequential_matrix_product(factors->L, n, n, factors->U, n, n) : NULL;
    double *LU_product_parallel = factors_parallel ? sequential_matrix_product(factors_parallel->L, n, n, factors_parallel->U, n, n) : NULL;
    double *PA = factors ? permute_rows(A, factors->P, n) : NULL;
    double *PA_parallel = factors_parallel ? permute_rows(A, factors_parallel->P, n) : NULL;
    check(relative_difference(PA, LU_product, nn) < TOLERANCE, "LU_decomposition: L * U = P * A");
    check(relative_difference(PA_parallel, LU_product_parallel, nn) < TOLERANCE, "LU_decomposition_parallel: L * U = P * A");
    check(relative_difference(A, factors ? factors->A : NULL, nn) == 0.0, "LU_decomposition: LU->A is still A");
    check(relative_difference(A, factors_parallel ? factors_parallel->A : NULL, nn) == 0.0, "LU_decomposition_parallel: LU->A is still A");

    printf("##################################### SOLVERS #####################################\n");

    double *b = generate_matrix_double(n, 1);
    double *x = solve_LU_system(A, b, n);
    double *Ax = x ? sequential_vector_matrix_product(A, n, n, x, n) : NULL;
    check(relative_difference(b, Ax, n) < TOLERANCE, "solve_LU_system: A * x = b");

    double *y = factors ? forward_substitution(factors->L, n, b) : NULL;
    double *Ly = y ? sequential_vector_matrix_product(factors->L, n, n, y, n) : NULL;
    check(relative_difference(b, Ly, n) < TOLERANCE, "forward_substitution: L * y = b");

    double *z = factors ? backward_substitution(factors->U, n, b) : NULL;
    double *Uz = z ? sequential_vector_matrix_product(factors->U, n, n, z, n) : NULL;
    check(relative_difference(b, Uz, n) < TOLERANCE, "backward_substitution: U * z = b");

    double *inverse = matrix_inverse(A, n);
    double *A_inverse = inverse ? sequential_matrix_product(A, n, n, inverse, n, n) : NULL;
    check(relative_difference(I, A_inverse, nn) < TOLERANCE, "matrix_inverse: A * A^-1 = I");

    printf("##################################### QR #####################################\n");

    int rows = 40, columns = 25;
    double *T = generate_matrix_double(rows, columns);
    QR *qr[2] = {QR_decomposition(T, rows, columns), QR_decomposition_parallel(T, rows, columns)};
    const char *qr_name[2] = {"QR_decomposition", "QR_decomposition_parallel"};
    double *I_columns = generate_identity_matrix(columns);
    char description[128];
    for (int v = 0; v < 2; v++) {
        double *QR_product = qr[v] ? sequential_matrix_product(qr[v]->Q, rows, columns, qr[v]->R, columns, columns) : NULL;
        double *Qt = qr[v] ? matrix_transpose(qr[v]->Q, rows, columns) : NULL;
        double *QtQ = Qt ? sequential_matrix_product(Qt, columns, rows, qr[v]->Q, rows, columns) : NULL;
        snprintf(description, sizeof description, "%s: Q * R = A (40 x 25)", qr_name[v]);
        check(relative_difference(T, QR_product, (size_t)rows * columns) < TOLERANCE, description);
        snprintf(description, sizeof description, "%s: Q^T * Q = I", qr_name[v]);
        check(relative_difference(I_columns, QtQ, (size_t)columns * columns) < TOLERANCE, description);
        snprintf(description, sizeof description, "%s: QR->A is still A", qr_name[v]);
        check(relative_difference(T, qr[v] ? qr[v]->A : NULL, (size_t)rows * columns) == 0.0, description);
        free(QR_product);
        free(Qt);
        free(QtQ);
        QR_free(qr[v]);
    }

    printf("##################################### CHOLESKY AND LDLT #####################################\n");

    double *S = spd_matrix(n);
    Cholesky *cholesky = Cholesky_decomposition(S, n);
    double *LLt = cholesky ? sequential_matrix_product(cholesky->L, n, n, cholesky->L_t, n, n) : NULL;
    check(relative_difference(S, LLt, nn) < TOLERANCE, "Cholesky_decomposition: L * L^T = A");
    check(relative_difference(S, cholesky ? cholesky->A : NULL, nn) == 0.0, "Cholesky_decomposition: Cholesky->A is still A");

    LDLT *ldlt = LDLT_decomposition(S, n);
    double *LD = ldlt ? sequential_matrix_product(ldlt->L, n, n, ldlt->D, n, n) : NULL;
    double *LDLt = LD ? sequential_matrix_product(LD, n, n, ldlt->L_t, n, n) : NULL;
    double *PSPt = ldlt ? permute_symmetric(S, ldlt->P, n) : NULL;
    check(relative_difference(PSPt, LDLt, nn) < TOLERANCE, "LDLT_decomposition: L * D * L^T = P * A * P^T");
    free(PSPt);
    check(relative_difference(S, ldlt ? ldlt->A : NULL, nn) == 0.0, "LDLT_decomposition: LDLT->A is still A");

    printf("##################################### PARALLEL PRODUCTS #####################################\n");

    /* Large enough for several threads to work at once (the race fixed earlier only showed at this size). */
    int big = 300;
    double *P = generate_matrix_double(big, big);
    double *Q = generate_matrix_double(big, big);
    double *v = generate_matrix_double(big, 1);
    double *PQ = sequential_matrix_product(P, big, big, Q, big, big);
    double *PQ_parallel = parallel_matrix_product(P, big, big, Q, big, big);
    double *Pv = sequential_vector_matrix_product(P, big, big, v, big);
    double *Pv_parallel = parallel_vector_matrix_product(P, big, big, v, big);
    check(PQ && PQ_parallel && relative_difference(PQ, PQ_parallel, (size_t)big * big) == 0.0,
          "parallel_matrix_product: identical to sequential_matrix_product (300 x 300)");
    check(Pv && Pv_parallel && relative_difference(Pv, Pv_parallel, (size_t)big) == 0.0,
          "parallel_vector_matrix_product: identical to sequential_vector_matrix_product");

    printf("##################################### EIGENVALUES #####################################\n");

    /* Fixed symmetric matrix with distinct eigenvalues. */
    double E[] = {4.0, 1.0, 0.0, 0.0,
                  1.0, 3.0, 1.0, 0.0,
                  0.0, 1.0, 2.0, 1.0,
                  0.0, 0.0, 1.0, 1.0};
    double *eigenvalues = matrix_eigenvalues(E, 4, 4, 100000, 1e-12);
    double sum = 0.0, product = 1.0;
    for (int i = 0; eigenvalues && i < 4; i++) {
        sum += eigenvalues[i];
        product *= eigenvalues[i];
    }
    double determinant = matrix_determinant(E, 4, 4);
    check(eigenvalues && fabs(sum - matrix_trace(E, 4)) < TOLERANCE * fabs(sum), "matrix_eigenvalues: sum = trace");
    check(eigenvalues && fabs(product - determinant) < TOLERANCE * fabs(determinant), "matrix_eigenvalues: product = determinant");

    printf("##################################### SCALE INVARIANCE #####################################\n");

    /* The zero and symmetry tests are relative to the largest |A[i][j]|: the same matrix in
       other units must be accepted or rejected in the same way. */
    double scales[] = {1e-12, 1e12};
    char scale_description[160];
    for (int t = 0; t < 2; t++) {
        double s = scales[t];
        double *S_scaled = matrix_scalar_multiplication(S, n, n, s);
        Cholesky *cholesky_scaled = S_scaled ? Cholesky_decomposition(S_scaled, n) : NULL;
        LDLT *ldlt_scaled = S_scaled ? LDLT_decomposition(S_scaled, n) : NULL;
        double *LLt_scaled = cholesky_scaled ? sequential_matrix_product(cholesky_scaled->L, n, n, cholesky_scaled->L_t, n, n) : NULL;
        double *LD_scaled = ldlt_scaled ? sequential_matrix_product(ldlt_scaled->L, n, n, ldlt_scaled->D, n, n) : NULL;
        double *LDLt_scaled = LD_scaled ? sequential_matrix_product(LD_scaled, n, n, ldlt_scaled->L_t, n, n) : NULL;
        double *PSPt_scaled = ldlt_scaled ? permute_symmetric(S_scaled, ldlt_scaled->P, n) : NULL;
        snprintf(scale_description, sizeof scale_description, "SPD matrix * %g: Cholesky L * L^T = A and LDLT L * D * L^T = P * A * P^T", s);
        check(relative_difference(S_scaled, LLt_scaled, nn) < TOLERANCE && relative_difference(PSPt_scaled, LDLt_scaled, nn) < TOLERANCE,
              scale_description);
        free(PSPt_scaled);

        /* Triangular systems with a small or large scale: L y = b and L^T z = b. */
        double *L_scaled = cholesky ? matrix_scalar_multiplication(cholesky->L, n, n, s) : NULL;
        double *Lt_scaled = cholesky ? matrix_scalar_multiplication(cholesky->L_t, n, n, s) : NULL;
        double *y_scaled = L_scaled ? forward_substitution(L_scaled, n, b) : NULL;
        double *z_scaled = Lt_scaled ? backward_substitution(Lt_scaled, n, b) : NULL;
        double *Ly_scaled = y_scaled ? sequential_vector_matrix_product(L_scaled, n, n, y_scaled, n) : NULL;
        double *Ltz_scaled = z_scaled ? sequential_vector_matrix_product(Lt_scaled, n, n, z_scaled, n) : NULL;
        snprintf(scale_description, sizeof scale_description, "triangular L * %g: forward_substitution and backward_substitution succeed", s);
        check(relative_difference(b, Ly_scaled, n) < TOLERANCE && relative_difference(b, Ltz_scaled, n) < TOLERANCE, scale_description);

        double *to_free_scaled[] = {S_scaled, LLt_scaled, LD_scaled, LDLt_scaled, L_scaled, Lt_scaled, y_scaled, z_scaled, Ly_scaled, Ltz_scaled};
        for (size_t i = 0; i < sizeof to_free_scaled / sizeof to_free_scaled[0]; i++) free(to_free_scaled[i]);
        Cholesky_free(cholesky_scaled);
        LDLT_free(ldlt_scaled);
    }

    /* B^T B with B 3 x 6: symmetric positive semidefinite of rank 3, so singular. Rounding
       leaves tiny pivots that grow with the scale: they must be seen as zero at every scale. */
    double *B3 = generate_matrix_double(3, 6);
    double *B3t = B3 ? matrix_transpose(B3, 3, 6) : NULL;
    double *semidefinite = B3t ? sequential_matrix_product(B3t, 6, 3, B3, 3, 6) : NULL;
    double semidefinite_scales[] = {1.0, 1e6};
    for (int t = 0; semidefinite && t < 2; t++) {
        double *scaled = matrix_scalar_multiplication(semidefinite, 6, 6, semidefinite_scales[t]);
        /* Cholesky needs a positive definite matrix: NULL. LDLT decomposes singular matrices
           (like LU): 3 zero 1 x 1 blocks in D, at every scale. */
        LDLT *ldlt_singular = scaled ? LDLT_decomposition(scaled, 6) : NULL;
        int zero_blocks = 0;
        for (int i = 0; ldlt_singular && i < 6; i++) {
            int in_2x2 = (i + 1 < 6 && ldlt_singular->D[(i + 1) * 6 + i] != 0.0) || (i > 0 && ldlt_singular->D[i * 6 + i - 1] != 0.0);
            if (!in_2x2 && ldlt_singular->D[i * 6 + i] == 0.0) zero_blocks++;
        }
        snprintf(scale_description, sizeof scale_description, "rank-3 6 x 6 B^T B * %g: Cholesky -> NULL, LDLT -> 3 zero blocks in D", semidefinite_scales[t]);
        check(scaled && Cholesky_decomposition(scaled, 6) == NULL && zero_blocks == 3, scale_description);
        LDLT_free(ldlt_singular);
        free(scaled);
    }
    free(B3);
    free(B3t);
    free(semidefinite);

    /* Not symmetric at a small scale: with the old absolute symmetry test, 1e-12 and 2e-12
       counted as equal. */
    double not_symmetric[] = {4e-12, 1e-12, 2e-12, 3e-12};
    check(Cholesky_decomposition(not_symmetric, 2) == NULL && LDLT_decomposition(not_symmetric, 2) == NULL,
          "[[4, 1], [2, 3]] * 1e-12 (not symmetric): Cholesky and LDLT -> NULL");

    printf("##################################### RANDOM GENERATION #####################################\n");

    /* The library has its own generator: a program that seeds rand() itself must get the
       same sequence whether or not it calls generate_matrix_double in between. */
    srand(42);
    int expected_rand = rand();
    srand(42);
    double *R = generate_matrix_double(100, 100);
    check(rand() == expected_rand, "generate_matrix_double: rand() is neither reseeded nor consumed");

    double minimum = INFINITY, maximum = -INFINITY, mean = 0.0;
    for (int i = 0; R && i < 100 * 100; i++) {
        minimum = fmin(minimum, R[i]);
        maximum = fmax(maximum, R[i]);
        mean += R[i] / (100 * 100);
    }
    check(R && minimum >= 0.0 && maximum < 100.0 && fabs(mean - 50.0) < 2.0,
          "generate_matrix_double: 10000 values in [0, 100), mean close to 50");
    free(R);

    printf("##################################### SUMMARY #####################################\n");
    printf("%d check(s) failed.\n", failures);

    double *to_free[] = {I, A, LU_product, LU_product_parallel, PA, PA_parallel, b, x, Ax, y, Ly, z, Uz, inverse, A_inverse,
                         T, I_columns, S, LLt, LD, LDLt, P, Q, v, PQ, PQ_parallel, Pv, Pv_parallel, eigenvalues};
    for (size_t i = 0; i < sizeof to_free / sizeof to_free[0]; i++) free(to_free[i]);
    LU_free(factors);
    LU_free(factors_parallel);
    Cholesky_free(cholesky);
    LDLT_free(ldlt);

    return failures;

}
