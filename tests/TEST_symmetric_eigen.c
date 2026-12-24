#include "LinearAlgebraBasics.h"
#include <string.h>

/*
 * Checks the eigenvalues and eigenvectors of SYMMETRIC matrices:
 * A = V * diag(values) * V^T.
 *
 * SymmetricEigen_decomposition is for symmetric matrices only: the first section checks
 * that any other matrix is refused. Then every decomposition goes through check_eigen,
 * which tests the definition: A * v_k = values[k] * v_k, orthonormal eigenvectors,
 * eigenvalues in decreasing order, A unchanged. The eigenvalues are also compared with
 * known values, and with matrix_eigenvalues and the SVD, which use other methods.
 * Prints "ok"/"FAIL" for each check; the exit code is the number of failures.
 */

/* Largest accepted error, relative to the largest value compared. */
#define TOLERANCE 1e-13

static int failures = 0;

static void check(int condition, const char *description) {
    printf("%s - %s\n", condition ? "ok  " : "FAIL", description);
    if (!condition) failures++;
}

/* max |X - Y| / max |X| (absolute if X is all zeros); INFINITY if either pointer is
   NULL or a value is NaN or infinite (fmax would silently ignore a NaN). */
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

/* max |V^T V - I| */
static double orthonormality_error(const double *V, int n) {
    double *V_t = matrix_transpose(V, n, n);
    double *product = V_t ? sequential_matrix_product(V_t, n, n, V, n, n) : NULL;
    double *I = generate_identity_matrix(n);
    double value = relative_difference(I, product, (size_t)n * n);
    free(V_t);
    free(product);
    free(I);
    return value;
}

/* max |A V - V diag(values)| / max |A|: is each column k an eigenvector of values[k]? */
static double eigenvector_error(const SymmetricEigen *eigen, const double *A) {
    int n = eigen->size;
    double *AV = sequential_matrix_product(A, n, n, eigen->V, n, n);
    double difference = AV ? 0.0 : INFINITY, scale = 0.0;
    for (int i = 0; AV && i < n; i++) {
        for (int k = 0; k < n; k++) {
            double error = fabs(AV[i * n + k] - eigen->V[i * n + k] * eigen->values[k]);
            if (!isfinite(error)) difference = INFINITY;
            else difference = fmax(difference, error);
            scale = fmax(scale, fabs(A[i * n + k]));
        }
    }
    free(AV);
    return scale > 0.0 ? difference / scale : difference;
}

/* Decomposes the symmetric matrix A, checks the definition and returns the decomposition,
   or NULL if it failed. Prints one line, with the faulty property. */
static SymmetricEigen *check_eigen(const double *A, int n, const char *name) {
    SymmetricEigen *eigen = SymmetricEigen_decomposition(A, n);
    const char *problem = NULL;
    if (!eigen) problem = "returned NULL";
    else if (!(orthonormality_error(eigen->V, n) < TOLERANCE)) problem = "eigenvectors not orthonormal";
    else if (!(eigenvector_error(eigen, A) < TOLERANCE)) problem = "A * v_k != values[k] * v_k";
    else if (memcmp(eigen->A, A, (size_t)n * n * sizeof(double)) != 0) problem = "SymmetricEigen->A modified";
    for (int k = 1; eigen && k < n; k++)
        if (!(eigen->values[k] <= eigen->values[k - 1])) problem = "eigenvalues not in decreasing order";
    char description[200];
    snprintf(description, sizeof description, "%s: valid eigenvectors%s%s", name, problem ? ", but " : "", problem ? problem : "");
    check(problem == NULL, description);
    return eigen;
}

/* Eigenvalues equal to the expected ones, relative to the largest. */
static int same_values(const SymmetricEigen *eigen, const double *expected) {
    return eigen && relative_difference(expected, eigen->values, eigen->size) < TOLERANCE;
}

/* Random symmetric matrix B + B^T - 100, with eigenvalues of both signs. */
static double *random_symmetric(int n) {
    double *B = generate_matrix_double(n, n), *S = B ? malloc((size_t)n * n * sizeof(double)) : NULL;
    for (int i = 0; S && i < n; i++)
        for (int j = 0; j < n; j++) S[i * n + j] = B[i * n + j] + B[j * n + i] - 100.0;
    free(B);
    return S;
}

/* Q diag(d) Q^T with a random orthogonal Q: a symmetric matrix whose eigenvalues are d. */
static double *symmetric_with_eigenvalues(const double *d, int n) {
    double *B = random_symmetric(n);
    QR *qr = B ? QR_decomposition(B, n, n) : NULL;
    double *S = qr ? calloc((size_t)n * n, sizeof(double)) : NULL;
    for (int i = 0; S && i < n; i++)
        for (int j = 0; j <= i; j++) {
            for (int k = 0; k < n; k++) S[i * n + j] += qr->Q[i * n + k] * d[k] * qr->Q[j * n + k];
            S[j * n + i] = S[i * n + j];
        }
    free(B);
    QR_free(qr);
    return S;
}

static int decreasing(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x < y) - (x > y);
}

int main(void) {

    /* Unbuffered stdout keeps the library's stderr messages next to the check that caused them. */
    setvbuf(stdout, NULL, _IONBF, 0);

    /* Fixed seed: the same random matrices on every run (must precede the first generate_matrix_double). */
    /* putenv, not setenv: setenv is POSIX only and missing on Windows (MinGW). */
    putenv("LAB_SEED=2026");

    SymmetricEigen *eigen;

    printf("##################################### SYMMETRIC MATRICES ONLY #####################################\n");

    /* Real eigenvalues (3 and 1), but not symmetric. */
    double triangular[] = {3.0, 1.0, 0.0, 1.0};
    check(SymmetricEigen_decomposition(triangular, 2) == NULL, "[[3, 1], [0, 1]] (not symmetric, real eigenvalues): refused");
    double rotation[] = {0.0, -1.0, 1.0, 0.0};
    check(SymmetricEigen_decomposition(rotation, 2) == NULL, "rotation (not symmetric, complex eigenvalues): refused");
    double small_triangular[] = {3e-12, 1e-12, 0.0, 1e-12};
    check(SymmetricEigen_decomposition(small_triangular, 2) == NULL, "[[3, 1], [0, 1]] * 1e-12: refused whatever the scale");
    double rounded[] = {2.0, 1.0, 1.0 + 1e-15, 2.0};
    eigen = SymmetricEigen_decomposition(rounded, 2);
    check(eigen != NULL, "[[2, 1], [1 + 1e-15, 2]] (symmetric up to rounding errors): accepted");
    SymmetricEigen_free(eigen);

    printf("##################################### KNOWN EIGENVALUES AND EIGENVECTORS #####################################\n");

    double two[] = {2.0, 1.0, 1.0, 2.0};
    double two_values[] = {3.0, 1.0};
    eigen = check_eigen(two, 2, "[[2, 1], [1, 2]]");
    check(same_values(eigen, two_values), "[[2, 1], [1, 2]]: eigenvalues 3, 1");
    /* Eigenvectors in columns, up to their signs: (1, 1) / sqrt(2) and (1, -1) / sqrt(2). */
    double h = sqrt(0.5);
    check(eigen && fabs(fabs(eigen->V[0]) - h) < TOLERANCE && fabs(eigen->V[0] - eigen->V[2]) < TOLERANCE
                && fabs(fabs(eigen->V[1]) - h) < TOLERANCE && fabs(eigen->V[1] + eigen->V[3]) < TOLERANCE,
          "[[2, 1], [1, 2]]: columns of V along (1, 1) and (1, -1)");
    SymmetricEigen_free(eigen);

    double one[] = {-4.0};
    eigen = check_eigen(one, 1, "[-4]");
    check(eigen && eigen->values[0] == -4.0, "[-4]: eigenvalue -4 (the sign is kept)");
    SymmetricEigen_free(eigen);

    /* +1 and -1: same absolute value, which a method based on the SVD would mix up. */
    double swap[] = {0.0, 1.0, 1.0, 0.0};
    double swap_values[] = {1.0, -1.0};
    eigen = check_eigen(swap, 2, "[[0, 1], [1, 0]]");
    check(same_values(eigen, swap_values), "[[0, 1], [1, 0]]: eigenvalues 1, -1");
    SymmetricEigen_free(eigen);

    double diagonal[] = {-5.0, 0.0, 0.0, 0.0, 7.0, 0.0, 0.0, 0.0, 2.0};
    double diagonal_values[] = {7.0, 2.0, -5.0};
    eigen = check_eigen(diagonal, 3, "diag(-5, 7, 2)");
    check(same_values(eigen, diagonal_values), "diag(-5, 7, 2): eigenvalues 7, 2, -5 (sorted)");
    SymmetricEigen_free(eigen);

    /* Tridiagonal (-1, 2, -1): eigenvalues 2 - 2 cos(k pi / (n + 1)). */
    enum { N = 40 };
    double *laplacian = calloc(N * N, sizeof(double));
    double laplacian_values[N];
    double pi = acos(-1.0);
    for (int i = 0; laplacian && i < N; i++) {
        laplacian[i * N + i] = 2.0;
        if (i > 0) laplacian[i * N + i - 1] = laplacian[(i - 1) * N + i] = -1.0;
        laplacian_values[i] = 2.0 - 2.0 * cos((N - i) * pi / (N + 1));
    }
    eigen = laplacian ? check_eigen(laplacian, N, "tridiagonal (-1, 2, -1), 40 x 40") : NULL;
    check(same_values(eigen, laplacian_values), "tridiagonal (-1, 2, -1): eigenvalues 2 - 2 cos(k pi / 41)");
    SymmetricEigen_free(eigen);
    free(laplacian);

    printf("##################################### ZERO, SINGULAR AND REPEATED EIGENVALUES #####################################\n");

    double zero[9] = {0.0};
    eigen = check_eigen(zero, 3, "zero matrix");
    check(eigen && eigen->values[0] == 0.0 && eigen->values[2] == 0.0, "zero matrix: eigenvalues 0");
    SymmetricEigen_free(eigen);

    double ones[] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    double ones_values[] = {3.0, 0.0, 0.0};
    eigen = check_eigen(ones, 3, "3 x 3 matrix of ones (rank 1)");
    check(same_values(eigen, ones_values), "3 x 3 matrix of ones: eigenvalues 3, 0, 0");
    SymmetricEigen_free(eigen);

    double repeated[] = {4.0, 4.0, 4.0, 0.0, 0.0, -1.0, -6.0, -6.0};
    double *S = symmetric_with_eigenvalues(repeated, 8);
    eigen = S ? check_eigen(S, 8, "8 x 8, eigenvalues 4, 4, 4, 0, 0, -1, -6, -6") : NULL;
    check(same_values(eigen, repeated), "8 x 8: eigenvalues 4, 4, 4, 0, 0, -1, -6, -6");
    SymmetricEigen_free(eigen);
    free(S);

    printf("##################################### SCALE INVARIANCE #####################################\n");

    double scales[] = {1e-300, 1e-12, 1e12, 1e300};
    for (int t = 0; t < 4; t++) {
        double scaled[4], scaled_values[2];
        char name[80];
        for (int i = 0; i < 4; i++) scaled[i] = scales[t] * two[i];
        for (int i = 0; i < 2; i++) scaled_values[i] = scales[t] * two_values[i];
        snprintf(name, sizeof name, "[[2, 1], [1, 2]] * %g", scales[t]);
        eigen = check_eigen(scaled, 2, name);
        snprintf(name, sizeof name, "[[2, 1], [1, 2]] * %g: eigenvalues 3, 1 * %g", scales[t], scales[t]);
        check(same_values(eigen, scaled_values), name);
        SymmetricEigen_free(eigen);
    }

    printf("##################################### RANDOM SYMMETRIC MATRICES, COMPARED WITH OTHER METHODS #####################################\n");

    int sizes[] = {2, 3, 10, 25, 80};
    for (int t = 0; t < 5; t++) {
        int n = sizes[t];
        char name[120];
        S = random_symmetric(n);
        snprintf(name, sizeof name, "random symmetric %d x %d", n, n);
        eigen = S ? check_eigen(S, n, name) : NULL;

        double *values = S ? matrix_eigenvalues(S, n, n, 10000, 1e-15) : NULL;
        if (values) qsort(values, n, sizeof(double), decreasing);
        snprintf(name, sizeof name, "random symmetric %d x %d: same eigenvalues as matrix_eigenvalues", n, n);
        check(eigen && relative_difference(values, eigen->values, n) < 1e-12, name);

        /* The singular values of a symmetric matrix are the |eigenvalues|. */
        SVD *svd = S ? SVD_decomposition(S, n, n) : NULL;
        double *absolute = eigen ? malloc(n * sizeof(double)) : NULL;
        for (int k = 0; absolute && k < n; k++) absolute[k] = fabs(eigen->values[k]);
        if (absolute) qsort(absolute, n, sizeof(double), decreasing);
        snprintf(name, sizeof name, "random symmetric %d x %d: |eigenvalues| = singular values", n, n);
        check(svd && relative_difference(svd->S, absolute, n) < TOLERANCE, name);

        free(S);
        free(values);
        free(absolute);
        SVD_free(svd);
        SymmetricEigen_free(eigen);
    }

    printf("%d check(s) failed.\n", failures);

    return failures;

}
