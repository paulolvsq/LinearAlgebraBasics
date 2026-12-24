#include "LinearAlgebraBasics.h"
#include <string.h>

/*
 * Checks the partial pivoting of the LU decomposition (P * A = L * U):
 * matrices with a zero or tiny pivot that an LU without pivoting cannot
 * handle, singular matrices, and a seeded random matrix. Prints "ok"/"FAIL"
 * for each check; the exit code is the number of failures.
 */

/* Largest accepted relative error for the small, well-conditioned cases. */
#define TOLERANCE 1e-12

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

/* ||L * U - P * A|| / ||A||; INFINITY if factors is NULL. */
static double factorisation_error(const LU *factors, const double *A, int n) {
    if (!factors) return INFINITY;
    double *product = sequential_matrix_product(factors->L, n, n, factors->U, n, n);
    double *PA = malloc((size_t)n * n * sizeof(double));
    double value = INFINITY;
    if (product && PA) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) PA[i * n + j] = A[factors->P[i] * n + j];
        value = relative_difference(PA, product, (size_t)n * n);
    }
    free(product);
    free(PA);
    return value;
}

/* L unit lower triangular with |L[i][j]| <= 1, U upper triangular,
   P a permutation of 0..n-1 and sign equal to its parity. */
static int valid_factors(const LU *factors, int n) {
    if (!factors) return 0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double l = factors->L[i * n + j], u = factors->U[i * n + j];
            if (i == j && l != 1.0) return 0;
            if (j > i && l != 0.0) return 0;
            if (fabs(l) > 1.0) return 0;
            if (j < i && u != 0.0) return 0;
        }
    int *seen = calloc(n, sizeof(int));
    int *cycle = malloc(n * sizeof(int));
    int valid = seen && cycle;
    for (int i = 0; valid && i < n; i++) {
        int p = factors->P[i];
        if (p < 0 || p >= n || seen[p]) valid = 0;
        else seen[p] = 1;
    }
    if (valid) {
        /* Parity: a permutation is even iff n minus its number of cycles is even. */
        int cycles = 0;
        memset(seen, 0, n * sizeof(int));
        memcpy(cycle, factors->P, n * sizeof(int));
        for (int i = 0; i < n; i++) {
            if (seen[i]) continue;
            cycles++;
            for (int j = i; !seen[j]; j = cycle[j]) seen[j] = 1;
        }
        valid = factors->sign == (((n - cycles) % 2 == 0) ? 1 : -1);
    }
    free(seen);
    free(cycle);
    return valid;
}

/* Sequential and parallel decompositions are bit-identical. */
static int same_factors(const LU *a, const LU *b, int n) {
    if (!a || !b) return 0;
    size_t bytes = (size_t)n * n * sizeof(double);
    return memcmp(a->L, b->L, bytes) == 0 && memcmp(a->U, b->U, bytes) == 0
        && memcmp(a->P, b->P, n * sizeof(int)) == 0 && a->sign == b->sign;
}

int main(void) {

    /* Unbuffered stdout keeps the library's stderr messages next to the check that caused them. */
    setvbuf(stdout, NULL, _IONBF, 0);

    /* Fixed seed: the same random matrix on every run (must precede the first generate_matrix_double). */
    /* putenv, not setenv: setenv is POSIX only and missing on Windows (MinGW). */
    putenv("LAB_SEED=2026");

    printf("##################################### ZERO PIVOT: [[0, 1], [1, 0]] #####################################\n");

    double swap[] = {0.0, 1.0, 1.0, 0.0};
    double b2[] = {1.0, 2.0};
    LU *factors = LU_decomposition(swap, 2, 2);
    LU *factors_parallel = LU_decomposition_parallel(swap, 2, 2);
    check(factors != NULL, "LU_decomposition succeeds (it returned NULL without pivoting)");
    check(factors && factors->P[0] == 1 && factors->P[1] == 0 && factors->sign == -1, "rows swapped: P = [1, 0], sign = -1");
    check(valid_factors(factors, 2), "L unit lower triangular, U upper triangular, P a permutation");
    check(factorisation_error(factors, swap, 2) == 0.0, "L * U = P * A exactly");
    check(same_factors(factors, factors_parallel, 2), "LU_decomposition_parallel gives the same factors");
    check(matrix_determinant(swap, 2, 2) == -1.0, "matrix_determinant = -1 (sign of the swap)");
    double *x = solve_LU_system(swap, b2, 2);
    check(x && x[0] == 2.0 && x[1] == 1.0, "solve_LU_system: x = [2, 1]");
    double *inverse = matrix_inverse(swap, 2);
    check(relative_difference(swap, inverse, 4) == 0.0, "matrix_inverse: the matrix is its own inverse");
    free(x);
    free(inverse);
    LU_free(factors);
    LU_free(factors_parallel);

    printf("##################################### TINY PIVOT: [[1e-20, 1], [1, 1]] #####################################\n");

    /* Exact solution of the system with b = [1, 2]: x = [1, 1] to within 1e-20. */
    double tiny[] = {1e-20, 1.0, 1.0, 1.0};
    double ones[] = {1.0, 1.0};
    factors = LU_decomposition(tiny, 2, 2);
    check(factors && factors->P[0] == 1 && factors->sign == -1, "the row with the largest entry is the pivot");
    check(valid_factors(factors, 2), "L unit lower triangular with |L| <= 1, U upper triangular");
    x = solve_LU_system(tiny, b2, 2);
    check(relative_difference(ones, x, 2) < TOLERANCE, "solve_LU_system: x = [1, 1]");
    check(fabs(matrix_determinant(tiny, 2, 2) + 1.0) < TOLERANCE, "matrix_determinant = 1e-20 - 1");
    free(x);
    LU_free(factors);

    printf("##################################### SWAP AT THE SECOND STEP (3 x 3) #####################################\n");

    /* After the first elimination step, the second pivot is 0: rows 1 and 2 are swapped. */
    double second[] = {1.0, 1.0, 1.0,
                       1.0, 1.0, 2.0,
                       1.0, 2.0, 3.0};
    double U_expected[] = {1.0, 1.0, 1.0,
                           0.0, 1.0, 2.0,
                           0.0, 0.0, 1.0};
    double b3[] = {3.0, 4.0, 6.0};          /* = A * [1, 1, 1] */
    double ones3[] = {1.0, 1.0, 1.0};
    factors = LU_decomposition(second, 3, 3);
    factors_parallel = LU_decomposition_parallel(second, 3, 3);
    check(factors && factors->P[0] == 0 && factors->P[1] == 2 && factors->P[2] == 1 && factors->sign == -1,
          "P = [0, 2, 1], sign = -1");
    check(factors && relative_difference(U_expected, factors->U, 9) == 0.0, "U = [[1, 1, 1], [0, 1, 2], [0, 0, 1]]");
    check(valid_factors(factors, 3), "L unit lower triangular, U upper triangular, P a permutation");
    check(factorisation_error(factors, second, 3) == 0.0, "L * U = P * A exactly");
    check(same_factors(factors, factors_parallel, 3), "LU_decomposition_parallel gives the same factors");
    check(matrix_determinant(second, 3, 3) == -1.0, "matrix_determinant = -1");
    x = solve_LU_system(second, b3, 3);
    check(relative_difference(ones3, x, 3) < TOLERANCE, "solve_LU_system: x = [1, 1, 1]");
    free(x);
    LU_free(factors);
    LU_free(factors_parallel);

    printf("##################################### SINGULAR MATRICES #####################################\n");

    double singular[] = {1.0, 2.0, 2.0, 4.0};
    factors = LU_decomposition(singular, 2, 2);
    check(valid_factors(factors, 2) && factorisation_error(factors, singular, 2) == 0.0,
          "[[1, 2], [2, 4]]: decomposed, L * U = P * A");
    check(matrix_determinant(singular, 2, 2) == 0.0, "[[1, 2], [2, 4]]: matrix_determinant = 0");
    check(solve_LU_system(singular, b2, 2) == NULL, "[[1, 2], [2, 4]]: solve_LU_system -> NULL");
    check(matrix_inverse(singular, 2) == NULL, "[[1, 2], [2, 4]]: matrix_inverse -> NULL");
    LU_free(factors);

    /* Column 1 = 2 * column 0: after the first step the whole column below the diagonal is zero. */
    double zero_column[] = {1.0, 2.0, 3.0,
                            2.0, 4.0, 5.0,
                            3.0, 6.0, 7.0};
    factors = LU_decomposition(zero_column, 3, 3);
    factors_parallel = LU_decomposition_parallel(zero_column, 3, 3);
    check(valid_factors(factors, 3) && factorisation_error(factors, zero_column, 3) < TOLERANCE,
          "zero column at the second step: decomposed, L * U = P * A");
    check(same_factors(factors, factors_parallel, 3), "zero column at the second step: parallel gives the same factors");
    check(matrix_determinant(zero_column, 3, 3) == 0.0, "zero column at the second step: matrix_determinant = 0");
    LU_free(factors);
    LU_free(factors_parallel);

    printf("##################################### RANDOM MATRIX (300 x 300, NOT DIAGONALLY DOMINANT) #####################################\n");

    int n = 300;
    size_t nn = (size_t)n * n;
    double *A = generate_matrix_double(n, n);
    double *b = generate_matrix_double(n, 1);
    double *I = generate_identity_matrix(n);
    factors = LU_decomposition(A, n, n);
    factors_parallel = LU_decomposition_parallel(A, n, n);
    int swapped = 0;
    for (int i = 0; factors && i < n; i++) swapped += factors->P[i] != i;
    check(swapped > 0, "rows were swapped");
    check(valid_factors(factors, n), "L unit lower triangular with |L| <= 1, U upper triangular, P a permutation");
    check(factorisation_error(factors, A, n) < 1e-12, "L * U = P * A");
    check(same_factors(factors, factors_parallel, n), "LU_decomposition_parallel gives bit-identical factors");
    x = solve_LU_system(A, b, n);
    double *Ax = x ? sequential_vector_matrix_product(A, n, n, x, n) : NULL;
    check(relative_difference(b, Ax, n) < 1e-9, "solve_LU_system: A * x = b");
    inverse = matrix_inverse(A, n);
    double *A_inverse = inverse ? sequential_matrix_product(A, n, n, inverse, n, n) : NULL;
    check(relative_difference(I, A_inverse, nn) < 1e-9, "matrix_inverse: A * A^-1 = I");

    printf("##################################### SCALE INVARIANCE #####################################\n");

    /* The zero test on pivots is relative to the largest |A[i][j]|: multiplying a matrix by
       any nonzero factor must change neither which matrices are singular nor the results. */
    double base[] = {4.0, 1.0, 1.0, 3.0};             /* invertible, det = 11 */
    double scales[] = {1e-12, 1.0, 1e12};
    double expected_x[] = {1.0 / 11.0, 7.0 / 11.0};    /* solution of base * x = [1, 2] */
    double I2[] = {1.0, 0.0, 0.0, 1.0};
    char description[160];
    for (int t = 0; t < 3; t++) {
        double s = scales[t], scaled[4], scaled_b[2] = {s, 2.0 * s};
        for (int i = 0; i < 4; i++) scaled[i] = s * base[i];
        double determinant = matrix_determinant(scaled, 2, 2);
        double *xs = solve_LU_system(scaled, scaled_b, 2);
        double *inverse_s = matrix_inverse(scaled, 2);
        double *product = inverse_s ? sequential_matrix_product(scaled, 2, 2, inverse_s, 2, 2) : NULL;
        snprintf(description, sizeof description, "[[4, 1], [1, 3]] * %g: determinant = 11 * %g^2", s, s);
        check(fabs(determinant - 11.0 * s * s) <= TOLERANCE * 11.0 * s * s, description);
        snprintf(description, sizeof description, "[[4, 1], [1, 3]] * %g: solve_LU_system and matrix_inverse succeed", s);
        check(relative_difference(expected_x, xs, 2) < TOLERANCE && relative_difference(I2, product, 4) < TOLERANCE, description);
        free(xs);
        free(inverse_s);
        free(product);
    }

    /* Rank 2 (sum of two outer products): rounding leaves tiny nonzero pivots, whose size
       grows with the scale; an absolute threshold missed them at scale 1e6. */
    int r = 6;
    double *u = generate_matrix_double(r, 2);
    double *w = generate_matrix_double(2, r);
    double *rank_two = sequential_matrix_product(u, r, 2, w, 2, r);
    double ones6[] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    double rank_scales[] = {1e-6, 1.0, 1e6};
    for (int t = 0; rank_two && t < 3; t++) {
        double scaled[36];
        for (int i = 0; i < 36; i++) scaled[i] = rank_scales[t] * rank_two[i];
        snprintf(description, sizeof description, "rank-2 6 x 6 matrix * %g: determinant = 0, solve_LU_system and matrix_inverse -> NULL", rank_scales[t]);
        check(matrix_determinant(scaled, r, r) == 0.0 && solve_LU_system(scaled, ones6, r) == NULL
              && matrix_inverse(scaled, r) == NULL, description);
    }
    free(u);
    free(w);
    free(rank_two);

    double zero[9] = {0.0};
    LU *zero_factors = LU_decomposition(zero, 3, 3);
    check(valid_factors(zero_factors, 3) && factorisation_error(zero_factors, zero, 3) == 0.0 && matrix_determinant(zero, 3, 3) == 0.0,
          "all-zero 3 x 3 matrix: decomposed (no division by zero), determinant = 0");
    LU_free(zero_factors);

    printf("##################################### DETERMINANTS OUT OF THE RANGE OF A DOUBLE #####################################\n");

    /* The product of the pivots overflows (or underflows) on the way, the determinant does not. */
    int d = 400;
    double *diagonal = calloc((size_t)d * d, sizeof(double));
    if (diagonal) {
        for (int i = 0; i < d; i++) diagonal[(size_t)i * d + i] = i < d / 2 ? 100.0 : 0.01;
        check(fabs(matrix_determinant(diagonal, d, d) - 1.0) < TOLERANCE, "100 (200 times) then 0.01 (200 times): determinant = 1");
        for (int i = 0; i < d; i++) diagonal[(size_t)i * d + i] = i < d / 2 ? 0.01 : 100.0;
        diagonal[0] = -0.01;
        check(fabs(matrix_determinant(diagonal, d, d) + 1.0) < TOLERANCE, "0.01 (200 times) then 100 (200 times), one sign changed: determinant = -1");
        for (int i = 0; i < d; i++) diagonal[(size_t)i * d + i] = 100.0;
        check(matrix_determinant(diagonal, d, d) == INFINITY, "100 * I, 400 x 400: 1e800 is too large -> INFINITY");
        diagonal[0] = -100.0;
        check(matrix_determinant(diagonal, d, d) == -INFINITY, "same matrix, one sign changed: -INFINITY");
        for (int i = 0; i < d; i++) diagonal[(size_t)i * d + i] = 0.1;
        check(matrix_determinant(diagonal, d, d) == 0.0 && matrix_rank(diagonal, d, d) == d,
              "0.1 * I, 400 x 400: 1e-400 is too small -> 0, but the rank is 400");
    } else {
        check(0, "allocation of the 400 x 400 matrix");
    }
    free(diagonal);

    printf("%d check(s) failed.\n", failures);

    free(A);
    free(b);
    free(I);
    free(x);
    free(Ax);
    free(inverse);
    free(A_inverse);
    LU_free(factors);
    LU_free(factors_parallel);

    return failures;

}
