#include "LinearAlgebraBasics.h"
#include <string.h>

/*
 * Checks the functions built on the SVD: matrix_rank, matrix_condition_number,
 * matrix_pseudo_inverse and solve_least_squares.
 *
 * - Pseudo-inverse: the four Penrose conditions, which only the pseudo-inverse
 *   satisfies, on matrices of every shape and rank; known values; equal to
 *   matrix_inverse for an invertible matrix.
 * - Least squares: known values; the residual is orthogonal to the columns of A (this
 *   characterises a minimum); the solution is the shortest one; same result as
 *   solve_LU_system for an invertible matrix.
 * - Rank and condition number: matrices built with chosen singular values.
 * Prints "ok"/"FAIL" for each check; the exit code is the number of failures.
 */

/* Largest accepted error, relative to the largest value compared. */
#define TOLERANCE 1e-12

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

/* max |M - M^T| / max |M| for a square matrix. */
static double asymmetry(double *M, int n) {
    double *M_t = M ? matrix_transpose(M, n, n) : NULL;
    double value = relative_difference(M, M_t, (size_t)n * n);
    free(M_t);
    return value;
}

/* The four Penrose conditions on P = A^+: A P A = A, P A P = P, A P and P A symmetric. */
static int is_pseudo_inverse(double *A, int m, int n, double *P) {
    if (!P) return 0;
    double *AP = sequential_matrix_product(A, m, n, P, n, m), *PA = sequential_matrix_product(P, n, m, A, m, n);
    double *APA = AP ? sequential_matrix_product(AP, m, m, A, m, n) : NULL;
    double *PAP = PA ? sequential_matrix_product(PA, n, n, P, n, m) : NULL;
    int valid = relative_difference(A, APA, (size_t)m * n) < TOLERANCE
             && relative_difference(P, PAP, (size_t)m * n) < TOLERANCE
             && asymmetry(AP, m) < TOLERANCE && asymmetry(PA, n) < TOLERANCE;
    free(AP);
    free(PA);
    free(APA);
    free(PAP);
    return valid;
}

/* A^T (A x - b) = 0 up to rounding: the residual is orthogonal to the columns of A, so
   no other x gives a smaller ||A x - b||. */
static int is_minimum(double *A, int m, int n, const double *x, const double *b) {
    if (!x) return 0;
    double largest = 0.0, scale = max_abs(A, (size_t)m * n) * max_abs(b, m) * m;
    for (int j = 0; j < n; j++) {
        double sum = 0.0;
        for (int i = 0; i < m; i++) {
            double residual = -b[i];
            for (int k = 0; k < n; k++) residual += A[i * n + k] * x[k];
            sum += A[i * n + j] * residual;
        }
        if (!isfinite(sum)) return 0;
        largest = fmax(largest, fabs(sum));
    }
    return largest <= TOLERANCE * scale;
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

int main(void) {

    /* Unbuffered stdout keeps the library's stderr messages next to the check that caused them. */
    setvbuf(stdout, NULL, _IONBF, 0);

    /* Fixed seed: the same random matrices on every run (must precede the first generate_matrix_double). */
    /* putenv, not setenv: setenv is POSIX only and missing on Windows (MinGW). */
    putenv("LAB_SEED=2026");

    char name[160];
    double *P, *x;

    double zero[6] = {0.0};
    double ones[] = {1.0, 1.0, 1.0, 1.0};
    double invertible[] = {4.0, 1.0, 2.0, 1.0, 5.0, 3.0, 2.0, 3.0, 6.0};

    printf("##################################### RANK #####################################\n");

    check(matrix_rank(zero, 2, 3) == 0, "zero matrix: rank 0");
    check(matrix_rank(ones, 2, 2) == 1, "[[1, 1], [1, 1]]: rank 1");
    check(matrix_rank(invertible, 3, 3) == 3, "invertible 3 x 3: rank 3");
    double counting[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0};   /* row 3 = 2 * row 2 - row 1 */
    check(matrix_rank(counting, 3, 3) == 2, "[[1, 2, 3], [4, 5, 6], [7, 8, 9]]: rank 2");

    /* LAB_EPSILON (1e-10) separates the values that count from those that do not, whatever the scale. */
    double around_epsilon[] = {1.0, 1e-3, 1e-8, 1e-12};
    double *M = matrix_with_singular_values(9, 6, around_epsilon, 4);
    check(M && matrix_rank(M, 9, 6) == 3, "9 x 6, S = 1, 1e-3, 1e-8, 1e-12, 0, 0: rank 3");
    double scales[] = {1e-200, 1e-12, 1e12, 1e200};
    for (int t = 0; t < 4; t++) {
        double *scaled = M ? matrix_scalar_multiplication(M, 9, 6, scales[t]) : NULL;
        snprintf(name, sizeof name, "the same matrix * %g: rank 3", scales[t]);
        check(scaled && matrix_rank(scaled, 9, 6) == 3, name);
        free(scaled);
    }
    free(M);

    printf("##################################### CONDITION NUMBER #####################################\n");

    double *identity = generate_identity_matrix(4);
    check(identity && matrix_condition_number(identity, 4, 4) == 1.0, "identity: 1 (the minimum)");
    free(identity);
    double diagonal[] = {0.5, 0.0, 0.0, -50.0};
    check(fabs(matrix_condition_number(diagonal, 2, 2) - 100.0) < 100.0 * TOLERANCE, "diag(0.5, -50): 100");
    double projection[] = {1.0, 0.0, 0.0, 0.0};
    check(isinf(matrix_condition_number(projection, 2, 2)), "[[1, 0], [0, 0]]: INFINITY (singular)");
    check(isinf(matrix_condition_number(zero, 2, 3)), "zero matrix: INFINITY");
    check(matrix_condition_number(counting, 3, 3) > 1.0 / LAB_EPSILON, "[[1, 2, 3], [4, 5, 6], [7, 8, 9]] (singular): greater than 1 / LAB_EPSILON");

    double million[] = {2.0, 1.0, 2e-6};
    M = matrix_with_singular_values(8, 3, million, 3);
    double condition = M ? matrix_condition_number(M, 8, 3) : NAN;
    check(fabs(condition - 1e6) < 1e6 * 1e-9, "8 x 3, S = 2, 1, 2e-6: 1e6");
    double *M_t = M ? matrix_transpose(M, 8, 3) : NULL;
    check(M_t && fabs(matrix_condition_number(M_t, 3, 8) - 1e6) < 1e6 * 1e-9, "its transpose (3 x 8): 1e6");
    free(M);
    free(M_t);

    printf("##################################### PSEUDO-INVERSE #####################################\n");

    double quarter[] = {0.25, 0.25, 0.25, 0.25};
    P = matrix_pseudo_inverse(ones, 2, 2);
    check(relative_difference(quarter, P, 4) < TOLERANCE, "[[1, 1], [1, 1]] (singular): every entry is 1/4");
    free(P);

    double column[] = {1.0, 2.0, 2.0};
    double column_inverse[] = {1.0 / 9.0, 2.0 / 9.0, 2.0 / 9.0};
    P = matrix_pseudo_inverse(column, 3, 1);
    check(relative_difference(column_inverse, P, 3) < TOLERANCE, "column (1, 2, 2): the row (1, 2, 2) / 9");
    free(P);

    P = matrix_pseudo_inverse(zero, 2, 3);
    check(P && max_abs(P, 6) == 0.0, "zero matrix: zero matrix");
    free(P);

    double *inverse = matrix_inverse(invertible, 3);
    P = matrix_pseudo_inverse(invertible, 3, 3);
    check(relative_difference(inverse, P, 9) < TOLERANCE, "invertible 3 x 3: equal to matrix_inverse");
    free(P);
    free(inverse);

    /* {rows, columns, rank} */
    int cases[][3] = {{20, 8, 8}, {8, 20, 8}, {15, 15, 15}, {15, 15, 6}, {20, 8, 3}, {8, 20, 3}, {1, 5, 1}};
    double values[] = {9.0, 8.0, 7.0, 6.0, 5.0, 4.0, 3.5, 3.0, 2.5, 2.0, 1.5, 1.0, 0.7, 0.5, 0.1};
    for (int t = 0; t < 7; t++) {
        int m = cases[t][0], n = cases[t][1], rank = cases[t][2];
        M = matrix_with_singular_values(m, n, values, rank);
        double *original = M ? matrix_scalar_multiplication(M, m, n, 1.0) : NULL;
        P = M ? matrix_pseudo_inverse(M, m, n) : NULL;
        snprintf(name, sizeof name, "%d x %d, rank %d: the four Penrose conditions, A unchanged", m, n, rank);
        check(M && original && is_pseudo_inverse(M, m, n, P) && memcmp(M, original, (size_t)m * n * sizeof(double)) == 0, name);
        free(M);
        free(original);
        free(P);
    }

    printf("##################################### LEAST SQUARES #####################################\n");

    /* Line c + d * t closest to the points (0, 6), (1, 0), (2, 0): 5 - 3 t. */
    double line[] = {1.0, 0.0, 1.0, 1.0, 1.0, 2.0};
    double points[] = {6.0, 0.0, 0.0};
    double line_x[] = {5.0, -3.0};
    x = solve_least_squares(line, 3, 2, points);
    check(relative_difference(line_x, x, 2) < TOLERANCE, "line through (0, 6), (1, 0), (2, 0): 5 - 3 t");
    free(x);

    /* x + 2 y + 2 z = 9 has infinitely many solutions; the shortest one is (1, 2, 2). */
    double nine[] = {9.0};
    x = solve_least_squares(column, 1, 3, nine);
    check(relative_difference(column, x, 3) < TOLERANCE, "x + 2 y + 2 z = 9: the shortest solution, (1, 2, 2)");
    free(x);

    /* x + y = 1 and x + y = 3: no solution, and the minimum is reached on x + y = 2. */
    double one_three[] = {1.0, 3.0};
    double both[] = {1.0, 1.0};
    x = solve_least_squares(ones, 2, 2, one_three);
    check(relative_difference(both, x, 2) < TOLERANCE, "x + y = 1 and x + y = 3 (singular, no solution): (1, 1)");
    free(x);

    x = solve_least_squares(zero, 2, 3, one_three);
    check(x && max_abs(x, 3) == 0.0, "zero matrix: x = 0");
    free(x);

    double *x_LU = solve_LU_system(invertible, points, 3);
    x = solve_least_squares(invertible, 3, 3, points);
    check(relative_difference(x_LU, x, 3) < TOLERANCE, "invertible 3 x 3: same x as solve_LU_system");
    free(x);
    free(x_LU);

    for (int t = 0; t < 7; t++) {
        int m = cases[t][0], n = cases[t][1], rank = cases[t][2];
        M = matrix_with_singular_values(m, n, values, rank);
        double *b = random_matrix(m, 1);
        double *b_original = b ? matrix_scalar_multiplication(b, m, 1, 1.0) : NULL;
        x = (M && b) ? solve_least_squares(M, m, n, b) : NULL;
        snprintf(name, sizeof name, "%d x %d, rank %d: residual orthogonal to the columns of A, b unchanged", m, n, rank);
        check(b_original && is_minimum(M, m, n, x, b) && memcmp(b, b_original, m * sizeof(double)) == 0, name);

        /* The shortest solution has no component in the null space of A: P A x = x. */
        P = M ? matrix_pseudo_inverse(M, m, n) : NULL;
        double *PA = P ? sequential_matrix_product(P, n, m, M, m, n) : NULL;
        double *PAx = (PA && x) ? sequential_vector_matrix_product(PA, n, n, x, n) : NULL;
        snprintf(name, sizeof name, "%d x %d, rank %d: shortest solution (A^+ A x = x)", m, n, rank);
        check(relative_difference(x, PAx, n) < TOLERANCE, name);
        free(M);
        free(b);
        free(b_original);
        free(x);
        free(P);
        free(PA);
        free(PAx);
    }

    /* Why A^T A is avoided. With e = 1e-9, A = [[1, 1], [e, 0], [0, e]] has rank 2, but e^2
       vanishes next to 1: the computed A^T A is [[1, 1], [1, 1]], singular. The condition
       number is about 1.4e9, so about 9 digits out of 16 are lost at worst. */
    double e = 1e-9;
    double nearly_dependent[] = {1.0, 1.0, e, 0.0, 0.0, e};
    double right[] = {3.0, e, 2.0 * e};                                  /* A * (1, 2) */
    double one_two[] = {1.0, 2.0};
    x = solve_least_squares(nearly_dependent, 3, 2, right);
    check(relative_difference(one_two, x, 2) < 1e-6, "nearly dependent columns (condition 1.4e9): x = (1, 2) to 1e-6");
    free(x);
    double *A_t = matrix_transpose(nearly_dependent, 3, 2);
    double *normal = A_t ? sequential_matrix_product(A_t, 2, 3, nearly_dependent, 3, 2) : NULL;
    check(normal && matrix_rank(normal, 2, 2) == 1, "nearly dependent columns: the computed A^T A is singular");
    free(A_t);
    free(normal);

    printf("##################################### SCALE INVARIANCE #####################################\n");

    for (int t = 0; t < 4; t++) {
        double scaled[6], scaled_points[3];
        for (int i = 0; i < 6; i++) scaled[i] = scales[t] * line[i];
        for (int i = 0; i < 3; i++) scaled_points[i] = scales[t] * points[i];
        x = solve_least_squares(scaled, 3, 2, scaled_points);
        snprintf(name, sizeof name, "line fit, A and b * %g: same x", scales[t]);
        check(relative_difference(line_x, x, 2) < TOLERANCE, name);
        free(x);

        double scaled_ones[4], scaled_quarter[4];
        for (int i = 0; i < 4; i++) {
            scaled_ones[i] = scales[t];
            scaled_quarter[i] = 0.25 / scales[t];
        }
        P = matrix_pseudo_inverse(scaled_ones, 2, 2);
        snprintf(name, sizeof name, "[[1, 1], [1, 1]] * %g: pseudo-inverse divided by %g", scales[t], scales[t]);
        check(relative_difference(scaled_quarter, P, 4) < TOLERANCE, name);
        free(P);
    }

    printf("%d check(s) failed.\n", failures);

    return failures;

}
