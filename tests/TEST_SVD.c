#include "LinearAlgebraBasics.h"
#include <string.h>

/*
 * Checks the singular value decomposition A = U * diag(S) * V_t.
 *
 * Every decomposition goes through check_svd, which tests the definition of the SVD:
 * U has orthonormal columns, V_t orthonormal rows, S is non-negative and decreasing,
 * the product gives A back, SVD->A is unchanged, and the parallel version is
 * bit-identical. These properties determine S completely, but the values of S are also
 * compared with independent results: values known by hand, values chosen in advance
 * (A built as X * diag(s) * Y^T), and the eigenvalues, determinant and Frobenius norm
 * computed by the rest of the library.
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

/* max |M M^T - I| for M (rows x columns): are its rows orthonormal? */
static double row_orthonormality_error(double *M, int rows, int columns) {
    double *M_t = matrix_transpose(M, rows, columns);
    double *product = M_t ? sequential_matrix_product(M, rows, columns, M_t, columns, rows) : NULL;
    double *I = generate_identity_matrix(rows);
    double value = relative_difference(I, product, (size_t)rows * rows);
    free(M_t);
    free(product);
    free(I);
    return value;
}

/* max |U diag(S) V_t - A| / max |A|. */
static double reconstruction_error(const SVD *svd, const double *A) {
    int m = svd->rows, n = svd->columns, k = svd->size;
    double *US = malloc((size_t)m * k * sizeof(double));
    for (int i = 0; US && i < m; i++)
        for (int j = 0; j < k; j++) US[i * k + j] = svd->U[i * k + j] * svd->S[j];
    double *product = US ? sequential_matrix_product(US, m, k, svd->V_t, k, n) : NULL;
    double value = relative_difference(A, product, (size_t)m * n);
    free(US);
    free(product);
    return value;
}

/* Decomposes A, checks the definition of the SVD (see the top of the file) and returns
   the decomposition, or NULL if it failed. Prints one line, with the faulty property. */
static SVD *check_svd(double *A, int rows, int columns, const char *name) {
    SVD *svd = SVD_decomposition(A, rows, columns);
    SVD *parallel = SVD_decomposition_parallel(A, rows, columns);
    const char *problem = NULL;

    if (!svd || !parallel) {
        problem = "returned NULL";
    } else {
        int k = svd->size;
        size_t U_bytes = (size_t)rows * k * sizeof(double), V_bytes = (size_t)k * columns * sizeof(double);
        double *U_t = matrix_transpose(svd->U, rows, k);

        for (int i = 0; i < k; i++)
            if (!(svd->S[i] >= 0.0) || (i > 0 && svd->S[i] > svd->S[i - 1])) problem = "S not non-negative and decreasing";
        if (k != (rows < columns ? rows : columns)) problem = "wrong size";
        else if (!U_t || !(row_orthonormality_error(U_t, k, rows) < TOLERANCE)) problem = "columns of U not orthonormal";
        else if (!(row_orthonormality_error(svd->V_t, k, columns) < TOLERANCE)) problem = "rows of V_t not orthonormal";
        else if (!(reconstruction_error(svd, A) < TOLERANCE)) problem = "U * diag(S) * V_t != A";
        else if (memcmp(svd->A, A, (size_t)rows * columns * sizeof(double)) != 0) problem = "SVD->A modified";
        else if (memcmp(svd->U, parallel->U, U_bytes) != 0 || memcmp(svd->S, parallel->S, k * sizeof(double)) != 0
                 || memcmp(svd->V_t, parallel->V_t, V_bytes) != 0) problem = "parallel != sequential";
        free(U_t);
    }

    char description[200];
    snprintf(description, sizeof description, "%s: valid SVD%s%s", name, problem ? ", but " : "", problem ? problem : "");
    check(problem == NULL, description);
    SVD_free(parallel);
    return svd;
}

/* Are the singular values the expected ones, each to a relative precision of TOLERANCE?
   Stricter than relative_difference: a wrong small value is not hidden by a large one. */
static int same_values(const SVD *svd, const double *expected) {
    if (!svd) return 0;
    for (int i = 0; i < svd->size; i++)
        if (!(fabs(svd->S[i] - expected[i]) <= TOLERANCE * expected[i])) return 0;
    return 1;
}

/* Number of singular values greater than LAB_EPSILON * S[0]: the rank of A. */
static int rank_of(const SVD *svd) {
    int rank = 0;
    for (int i = 0; svd && i < svd->size; i++)
        if (svd->S[i] > LAB_EPSILON * svd->S[0]) rank++;
    return rank;
}

/* Random matrix with entries in [-50, 50). */
static double *random_matrix(int rows, int columns) {
    double *M = generate_matrix_double(rows, columns);
    for (int i = 0; M && i < rows * columns; i++) M[i] -= 50.0;
    return M;
}

/* X * diag(s) * Y^T with random orthonormal X (rows x k) and Y (columns x k): a matrix
   whose nonzero singular values are the k values of s. */
static double *matrix_with_singular_values(int rows, int columns, const double *s, int k) {
    double *B = random_matrix(rows, k), *C = random_matrix(columns, k);
    QR *X = B ? QR_decomposition(B, rows, k) : NULL, *Y = C ? QR_decomposition(C, columns, k) : NULL;
    double *A = NULL;
    if (X && Y) {
        double *Y_t = matrix_transpose(Y->Q, columns, k);
        for (int i = 0; i < rows; i++)
            for (int j = 0; j < k; j++) X->Q[i * k + j] *= s[j];
        A = Y_t ? sequential_matrix_product(X->Q, rows, k, Y_t, k, columns) : NULL;
        free(Y_t);
    }
    free(B);
    free(C);
    QR_free(X);
    QR_free(Y);
    return A;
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

    SVD *svd;

    printf("##################################### VALUES KNOWN BY HAND #####################################\n");

    double one[] = {-3.0};
    svd = check_svd(one, 1, 1, "[-3]");
    check(svd && svd->S[0] == 3.0, "[-3]: S = 3 (never negative)");
    SVD_free(svd);

    /* A^T A = [[25, 20], [20, 25]], whose eigenvalues are 45 and 5. */
    double two[] = {3.0, 0.0, 4.0, 5.0};
    double two_S[] = {sqrt(45.0), sqrt(5.0)};
    svd = check_svd(two, 2, 2, "[[3, 0], [4, 5]]");
    check(same_values(svd, two_S), "[[3, 0], [4, 5]]: S = sqrt(45), sqrt(5)");
    SVD_free(svd);

    /* A A^T = [[17, 8], [8, 17]], whose eigenvalues are 25 and 9. */
    double wide[] = {3.0, 2.0, 2.0, 2.0, 3.0, -2.0};
    double wide_S[] = {5.0, 3.0};
    svd = check_svd(wide, 2, 3, "2 x 3 (wide)");
    check(same_values(svd, wide_S), "2 x 3 (wide): S = 5, 3");
    SVD_free(svd);

    double *tall = matrix_transpose(wide, 2, 3);
    svd = check_svd(tall, 3, 2, "3 x 2 (its transpose)");
    check(same_values(svd, wide_S), "3 x 2 (its transpose): same S");
    SVD_free(svd);
    free(tall);

    /* Singular values out of order, and one far smaller than the others. */
    double diagonal[] = {0.0, 1e-20, 0.0, -2.0, 0.0, 0.0, 0.0, 0.0, 7.0};
    double diagonal_S[] = {7.0, 2.0, 1e-20};
    svd = check_svd(diagonal, 3, 3, "permuted diagonal (1e-20, -2, 7)");
    check(same_values(svd, diagonal_S), "permuted diagonal: S = 7, 2, 1e-20 (sorted, tiny value kept)");
    SVD_free(svd);

    double *identity = generate_identity_matrix(5);
    double ones[] = {1.0, 1.0, 1.0, 1.0, 1.0};
    svd = check_svd(identity, 5, 5, "identity 5 x 5 (equal singular values)");
    check(same_values(svd, ones), "identity 5 x 5: S = 1, 1, 1, 1, 1");
    SVD_free(svd);
    free(identity);

    printf("##################################### RANK-DEFICIENT MATRICES #####################################\n");

    double zero[12] = {0.0};
    svd = check_svd(zero, 4, 3, "zero matrix 4 x 3");
    check(svd && svd->S[0] == 0.0 && rank_of(svd) == 0, "zero matrix 4 x 3: S = 0, rank 0");
    SVD_free(svd);

    double column[] = {1.0, 0.0, 2.0, 2.0, 0.0, 4.0, 2.0, 0.0, 4.0};   /* (1, 2, 2) (1, 0, 2)^T */
    svd = check_svd(column, 3, 3, "rank 1, 3 x 3, with a zero column");
    check(rank_of(svd) == 1 && fabs(svd->S[0] - sqrt(45.0)) < TOLERANCE * 10.0, "rank 1, 3 x 3: rank 1, S[0] = 3 * sqrt(5)");
    SVD_free(svd);

    double rank_values[] = {9.0, 4.0, 1.0};
    double *low_rank = matrix_with_singular_values(30, 20, rank_values, 3);
    svd = low_rank ? check_svd(low_rank, 30, 20, "rank 3, 30 x 20") : NULL;
    check(rank_of(svd) == 3, "rank 3, 30 x 20: rank 3");
    SVD_free(svd);
    free(low_rank);

    low_rank = matrix_with_singular_values(20, 30, rank_values, 3);
    svd = low_rank ? check_svd(low_rank, 20, 30, "rank 3, 20 x 30") : NULL;
    check(rank_of(svd) == 3, "rank 3, 20 x 30: rank 3");
    SVD_free(svd);
    free(low_rank);

    printf("##################################### SINGULAR VALUES CHOSEN IN ADVANCE #####################################\n");

    /* From 1 down to 1e-12: A^T A would lose the values below 1e-8. */
    double graded[13];
    for (int i = 0; i < 13; i++) graded[i] = pow(10.0, -i);
    double *ill = matrix_with_singular_values(40, 13, graded, 13);
    svd = ill ? check_svd(ill, 40, 13, "40 x 13, S = 1, 1e-1, ..., 1e-12") : NULL;
    check(svd && relative_difference(graded, svd->S, 13) < TOLERANCE, "40 x 13: S = 1, 1e-1, ..., 1e-12 to 1e-13");
    SVD_free(svd);
    free(ill);

    double repeated[] = {5.0, 5.0, 5.0, 2.0, 2.0, 1.0};
    double *multiple = matrix_with_singular_values(6, 6, repeated, 6);
    svd = multiple ? check_svd(multiple, 6, 6, "6 x 6, S = 5, 5, 5, 2, 2, 1") : NULL;
    check(same_values(svd, repeated), "6 x 6: S = 5, 5, 5, 2, 2, 1");
    SVD_free(svd);
    free(multiple);

    printf("##################################### SCALE INVARIANCE #####################################\n");

    /* Far outside the range where a square fits in a double: the SVD rescales A. */
    double scales[] = {1e-300, 1e-160, 1e-12, 1e12, 1e160, 1e300};
    for (int t = 0; t < 6; t++) {
        double scaled[4], scaled_S[2];
        char name[80];
        for (int i = 0; i < 4; i++) scaled[i] = scales[t] * two[i];
        for (int i = 0; i < 2; i++) scaled_S[i] = scales[t] * two_S[i];
        svd = SVD_decomposition(scaled, 2, 2);
        snprintf(name, sizeof name, "[[3, 0], [4, 5]] * %g: S = sqrt(45), sqrt(5) * %g", scales[t], scales[t]);
        check(same_values(svd, scaled_S) && reconstruction_error(svd, scaled) < TOLERANCE, name);
        SVD_free(svd);
    }

    printf("##################################### RANDOM MATRICES, COMPARED WITH THE REST OF THE LIBRARY #####################################\n");

    int shapes[][2] = {{1, 7}, {7, 1}, {2, 9}, {25, 25}, {60, 35}, {35, 60}, {101, 100}};
    for (int t = 0; t < 7; t++) {
        int m = shapes[t][0], n = shapes[t][1];
        char name[80];
        double *M = random_matrix(m, n);
        snprintf(name, sizeof name, "random %d x %d", m, n);
        svd = M ? check_svd(M, m, n, name) : NULL;
        double sum = 0.0, norm = M ? frobenius_norm(M, m, n) : 0.0;
        for (int i = 0; svd && i < svd->size; i++) sum += svd->S[i] * svd->S[i];
        snprintf(name, sizeof name, "random %d x %d: sqrt(sum of S^2) = Frobenius norm", m, n);
        check(svd && fabs(sqrt(sum) - norm) < TOLERANCE * norm, name);
        SVD_free(svd);
        free(M);
    }

    int n = 25;
    double *M = random_matrix(n, n);
    double *M_t = M ? matrix_transpose(M, n, n) : NULL;
    svd = M ? check_svd(M, n, n, "another random 25 x 25") : NULL;

    double product = 1.0, determinant = M ? fabs(matrix_determinant(M, n, n)) : NAN;
    for (int i = 0; svd && i < n; i++) product *= svd->S[i];
    check(svd && fabs(product - determinant) < 1e-11 * determinant, "random 25 x 25: product of S = |det(A)|");

    /* The eigenvalues of A^T A are the squares of S. */
    double *gram = M_t ? sequential_matrix_product(M_t, n, n, M, n, n) : NULL;
    double *squares = gram ? matrix_eigenvalues(gram, n, n, 10000, 1e-15) : NULL;
    double S_squared[25] = {0.0};
    for (int i = 0; svd && i < n; i++) S_squared[i] = svd->S[i] * svd->S[i];
    if (squares) qsort(squares, n, sizeof(double), decreasing);
    check(svd && relative_difference(S_squared, squares, n) < 1e-12, "random 25 x 25: S^2 = eigenvalues of A^T A");

    /* For a symmetric matrix, S = |eigenvalues|. */
    double *symmetric = M ? matrices_addition(M, M_t, n, n) : NULL;
    SVD *svd_symmetric = symmetric ? check_svd(symmetric, n, n, "random symmetric 25 x 25") : NULL;
    double *eigenvalues = symmetric ? matrix_eigenvalues(symmetric, n, n, 10000, 1e-15) : NULL;
    for (int i = 0; eigenvalues && i < n; i++) eigenvalues[i] = fabs(eigenvalues[i]);
    if (eigenvalues) qsort(eigenvalues, n, sizeof(double), decreasing);
    check(svd_symmetric && relative_difference(svd_symmetric->S, eigenvalues, n) < 1e-12, "random symmetric 25 x 25: S = |eigenvalues|");

    printf("%d check(s) failed.\n", failures);

    SVD_free(svd);
    SVD_free(svd_symmetric);
    free(M);
    free(M_t);
    free(gram);
    free(squares);
    free(symmetric);
    free(eigenvalues);

    return failures;

}
