#include "LinearAlgebraBasics.h"
#include <string.h>

/*
 * Checks LU_solve, Cholesky_solve, LDLT_solve and QR_solve, which solve A * x = b with a
 * decomposition already computed.
 *
 * Each system is built from a chosen x (b = A * x), and two things are checked: the
 * residual A * x - b is at the level of rounding errors, and x is the chosen one. The
 * same decomposition is used for several b, and must not change. QR_solve is also
 * checked as a least squares solver (more rows than columns), against
 * solve_least_squares, which uses the SVD.
 * Prints "ok"/"FAIL" for each check; the exit code is the number of failures.
 */

/* Largest accepted residual, relative to max |A| * max |x| * n. */
#define TOLERANCE 1e-14

static int failures = 0;

static void check(int condition, const char *description) {
    printf("%s - %s\n", condition ? "ok  " : "FAIL", description);
    if (!condition) failures++;
}

static double max_abs(const double *X, size_t n) {
    double largest = 0.0;
    for (size_t i = 0; X && i < n; i++) largest = fmax(largest, fabs(X[i]));
    return largest;
}

/* max |X - Y| / max |X| (absolute if X is all zeros); INFINITY if either pointer is
   NULL or a value is NaN or infinite (fmax would silently ignore a NaN). */
static double relative_difference(const double *X, const double *Y, size_t n) {
    if (!X || !Y) return INFINITY;
    double difference = 0.0, scale = max_abs(X, n);
    for (size_t i = 0; i < n; i++) {
        if (!isfinite(X[i]) || !isfinite(Y[i])) return INFINITY;
        difference = fmax(difference, fabs(X[i] - Y[i]));
    }
    return scale > 0.0 ? difference / scale : difference;
}

/* max |A x - b| / (n max |A| max |x|) for A (n x n). Independent of the condition number. */
static double residual(const double *A, int n, const double *x, const double *b) {
    if (!x) return INFINITY;
    double largest = 0.0, scale = n * max_abs(A, (size_t)n * n) * max_abs(x, n);
    for (int i = 0; i < n; i++) {
        double sum = -b[i];
        for (int j = 0; j < n; j++) sum += A[i * n + j] * x[j];
        if (!isfinite(sum)) return INFINITY;
        largest = fmax(largest, fabs(sum));
    }
    return scale > 0.0 ? largest / scale : largest;
}

/* The four decompositions of a matrix; those that do not apply to it are NULL. */
typedef struct { LU *lu; QR *qr; Cholesky *cholesky; LDLT *ldlt; } Factors;

enum { USE_LU = 1, USE_QR = 2, USE_CHOLESKY = 4, USE_LDLT = 8, SYMMETRIC = 11, ALL = 15 };

/* Solves A * x = b by every method in "methods", three times with a different x each time,
   and checks the residual, x (up to accuracy) and that A, held in the decompositions, and
   the factors are unchanged: the first system is solved again at the end, and must give
   the same x bit for bit. */
static void check_systems(const double *A, int n, int methods, double accuracy, const char *name) {
    Factors f = {NULL, NULL, NULL, NULL};
    if (methods & USE_LU) f.lu = LU_decomposition(A, n, n);
    if (methods & USE_QR) f.qr = QR_decomposition(A, n, n);
    if (methods & USE_CHOLESKY) f.cholesky = Cholesky_decomposition(A, n);
    if (methods & USE_LDLT) f.ldlt = LDLT_decomposition(A, n);

    const char *labels[] = {"LU_solve", "QR_solve", "Cholesky_solve", "LDLT_solve"};
    for (int method = 0; method < 4; method++) {
        if (!(methods & (1 << method))) continue;
        const char *problem = NULL;
        double *first = NULL;
        for (int system = 0; system < 4; system++) {
            /* System 3 is system 0 again. */
            double *chosen = malloc(n * sizeof(double)), *b = calloc(n, sizeof(double)), *x = NULL;
            for (int i = 0; i < n; i++) chosen[i] = ((i * 7 + (system % 3) * 5) % 11) - 4.5;
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++) b[i] += A[i * n + j] * chosen[j];
            double *b_copy = malloc(n * sizeof(double));
            memcpy(b_copy, b, n * sizeof(double));

            if (method == 0 && f.lu) x = LU_solve(f.lu, b);
            if (method == 1 && f.qr) x = QR_solve(f.qr, b);
            if (method == 2 && f.cholesky) x = Cholesky_solve(f.cholesky, b);
            if (method == 3 && f.ldlt) x = LDLT_solve(f.ldlt, b);

            if (!x) problem = "returned NULL";
            else if (!(residual(A, n, x, b) < TOLERANCE)) problem = "A * x != b";
            else if (!(relative_difference(chosen, x, n) < accuracy)) problem = "wrong x";
            else if (memcmp(b, b_copy, n * sizeof(double)) != 0) problem = "b modified";
            else if (system == 3 && first && memcmp(first, x, n * sizeof(double)) != 0) problem = "different x the second time";

            free(chosen);
            free(b);
            free(b_copy);
            if (system == 0) first = x;
            else free(x);
        }
        free(first);
        char description[200];
        snprintf(description, sizeof description, "%s: %s%s%s", name, labels[method], problem ? ", but " : "", problem ? problem : "");
        check(problem == NULL, description);
    }

    LU_free(f.lu);
    QR_free(f.qr);
    Cholesky_free(f.cholesky);
    LDLT_free(f.ldlt);
}

int main(void) {

    /* Unbuffered stdout keeps the library's stderr messages next to the check that caused them. */
    setvbuf(stdout, NULL, _IONBF, 0);

    /* Fixed seed: the same random matrices on every run (must precede the first generate_matrix_double). */
    /* putenv, not setenv: setenv is POSIX only and missing on Windows (MinGW). */
    putenv("LAB_SEED=2026");

    char name[120];

    printf("##################################### SMALL SYSTEMS #####################################\n");

    double one[] = {4.0};
    check_systems(one, 1, ALL, 1e-14, "[4]");
    double positive[] = {4.0, 1.0, 1.0, 3.0};
    check_systems(positive, 2, ALL, 1e-14, "[[4, 1], [1, 3]] (positive definite)");

    /* Zero diagonal: LU must swap rows, and LDLT uses a 2 x 2 block. */
    double swap[] = {0.0, 1.0, 1.0, 0.0};
    check_systems(swap, 2, SYMMETRIC, 1e-14, "[[0, 1], [1, 0]] (zero diagonal)");
    double asymmetric_block[] = {1.0, 9.0, 9.0, 2.0};
    check_systems(asymmetric_block, 2, SYMMETRIC, 1e-13, "[[1, 9], [9, 2]] (2 x 2 block with different diagonal entries)");

    /* A cyclic permutation: P is not its own inverse, so using P instead of P^T gives a wrong x. */
    double cyclic[] = {0.0, 0.0, 2.0, 3.0, 0.0, 0.0, 0.0, 4.0, 0.0};
    check_systems(cyclic, 3, USE_LU | USE_QR, 1e-14, "3 x 3 cyclic permutation");
    double pivots[] = {1.0, 2.0, 3.0, 9.0,
                       2.0, 8.0, 1.0, 4.0,
                       3.0, 1.0, 20.0, 5.0,
                       9.0, 4.0, 5.0, 6.0};
    check_systems(pivots, 4, SYMMETRIC, 1e-13, "4 x 4 symmetric, several swaps");

    /* L has an entry of 5e9 (Bunch-Kaufman does not bound L), which must not make the ones on
       its diagonal look negligible. x itself is inaccurate: A is very ill-conditioned. */
    double large_L[] = {0.0, 2e-10, 0.0, 2e-10, 0.0, 1.0, 0.0, 1.0, 1.0};
    check_systems(large_L, 3, USE_LDLT, 1e-5, "3 x 3 with a large entry in L");

    /* Wilkinson's matrix: LU refuses it (its U grows like 2^n, see the documentation of
       LU_solve, which recommends QR_solve instead). */
    double wilkinson[40 * 40];
    for (int i = 0; i < 40; i++)
        for (int j = 0; j < 40; j++)
            wilkinson[i * 40 + j] = (i == j || j == 39) ? 1.0 : (i > j) ? -1.0 : 0.0;
    check_systems(wilkinson, 40, USE_QR, 1e-12, "40 x 40 with an exponential growth of U in LU");

    printf("##################################### RANDOM SYSTEMS #####################################\n");

    int sizes[] = {3, 10, 40, 100};
    for (int t = 0; t < 4; t++) {
        int n = sizes[t];
        double *R = generate_matrix_double(n, n);
        double *R_t = R ? matrix_transpose(R, n, n) : NULL;
        double *indefinite = R_t ? matrices_addition(R, R_t, n, n) : NULL;
        double *definite = R_t ? sequential_matrix_product(R, n, n, R_t, n, n) : NULL;
        if (!indefinite || !definite) {
            check(0, "allocation of the random matrices");
        } else {
            for (int i = 0; i < n * n; i++) indefinite[i] -= 100.0;
            for (int i = 0; i < n; i++) definite[i * n + i] += 1000.0 * n;   /* well conditioned */
            snprintf(name, sizeof name, "random %d x %d", n, n);
            check_systems(R, n, USE_LU | USE_QR, 1e-10, name);
            snprintf(name, sizeof name, "random symmetric indefinite %d x %d", n, n);
            check_systems(indefinite, n, SYMMETRIC, 1e-10, name);
            snprintf(name, sizeof name, "random symmetric positive definite %d x %d", n, n);
            check_systems(definite, n, ALL, 1e-10, name);
        }
        free(R);
        free(R_t);
        free(indefinite);
        free(definite);
    }

    printf("##################################### SCALE INVARIANCE #####################################\n");

    double scales[] = {1e-140, 1e-12, 1e12, 1e140};
    for (int t = 0; t < 4; t++) {
        double scaled_positive[4], scaled_pivots[16];
        for (int i = 0; i < 4; i++) scaled_positive[i] = scales[t] * positive[i];
        for (int i = 0; i < 16; i++) scaled_pivots[i] = scales[t] * pivots[i];
        snprintf(name, sizeof name, "[[4, 1], [1, 3]] * %g", scales[t]);
        check_systems(scaled_positive, 2, ALL, 1e-13, name);
        snprintf(name, sizeof name, "4 x 4 symmetric * %g", scales[t]);
        check_systems(scaled_pivots, 4, SYMMETRIC, 1e-13, name);
    }

    printf("##################################### LEAST SQUARES WITH QR_solve #####################################\n");

    /* Line c + d * t closest to the points (0, 6), (1, 0), (2, 0): 5 - 3 t. */
    double line[] = {1.0, 0.0, 1.0, 1.0, 1.0, 2.0};
    double points[] = {6.0, 0.0, 0.0};
    double line_x[] = {5.0, -3.0};
    QR *qr = QR_decomposition(line, 3, 2);
    double *x = qr ? QR_solve(qr, points) : NULL;
    check(relative_difference(line_x, x, 2) < 1e-14, "line through (0, 6), (1, 0), (2, 0): 5 - 3 t");
    free(x);
    QR_free(qr);

    int shapes[][2] = {{5, 1}, {12, 7}, {90, 30}};
    for (int t = 0; t < 3; t++) {
        int m = shapes[t][0], n = shapes[t][1];
        double *A = generate_matrix_double(m, n), *b = generate_matrix_double(m, 1);
        qr = A ? QR_decomposition_parallel(A, m, n) : NULL;
        x = (qr && b) ? QR_solve(qr, b) : NULL;
        double *x_SVD = (A && b) ? solve_least_squares(A, m, n, b) : NULL;
        snprintf(name, sizeof name, "random %d x %d: same x as solve_least_squares", m, n);
        check(relative_difference(x_SVD, x, n) < 1e-11, name);
        free(A);
        free(b);
        free(x);
        free(x_SVD);
        QR_free(qr);
    }

    printf("%d check(s) failed.\n", failures);

    return failures;

}
