#include "helpers.h"

/*
 * Compares the matrix operations with results computed by hand. The matrices are not
 * square whenever possible: with a square one, mixing up rows and columns goes unnoticed.
 */

static int decreasing(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x < y) - (x > y);
}

int main(void) {

    double A[] = {1.0, -2.0, 3.0,
                  4.0, 5.0, -6.0};
    double B[] = {10.0, 20.0, 30.0,
                  40.0, 50.0, 60.0};

    printf("##################################### ENTRY BY ENTRY (2 x 3) #####################################\n");

    double sum[] = {11.0, 18.0, 33.0, 44.0, 55.0, 54.0};
    check_result(matrices_addition(A, B, 2, 3), sum, 6, "matrices_addition");
    double difference[] = {-9.0, -22.0, -27.0, -36.0, -45.0, -66.0};
    check_result(matrices_subtraction(A, B, 2, 3), difference, 6, "matrices_subtraction");
    double scaled[] = {-3.0, 6.0, -9.0, -12.0, -15.0, 18.0};
    check_result(matrix_scalar_multiplication(A, 2, 3, -3.0), scaled, 6, "matrix_scalar_multiplication by -3");
    double transpose[] = {1.0, 4.0, -2.0, 5.0, 3.0, -6.0};
    check_result(matrix_transpose(A, 2, 3), transpose, 6, "matrix_transpose of a 2 x 3 matrix");
    check_result(matrix_transpose(transpose, 3, 2), A, 6, "matrix_transpose of a 3 x 2 matrix");

    /* The same operations on tall matrices (3 x 2). */
    double tall_sum[] = {2.0, 8.0, -4.0, 10.0, 6.0, -12.0};
    check_result(matrices_addition(transpose, transpose, 3, 2), tall_sum, 6, "matrices_addition (3 x 2)");
    double zero[6] = {0.0};
    check_result(matrices_subtraction(transpose, transpose, 3, 2), zero, 6, "matrices_subtraction (3 x 2)");

    printf("##################################### TRACE AND NORMS #####################################\n");

    double C[] = {3.0, 2.0, 4.0,
                  2.0, 0.0, 2.0,
                  4.0, 2.0, -5.0};
    check_number(matrix_trace(C, 3), -2.0, "matrix_trace");
    check_number(matrix_norm(A, 2, 3), 9.0, "matrix_norm (2 x 3): largest column sum of absolute values");
    check_number(matrix_norm(transpose, 3, 2), 15.0, "matrix_norm (3 x 2)");
    double small[] = {0.25, 0.0, 0.0, -0.5};
    check_number(matrix_norm(small, 2, 2), 0.5, "matrix_norm below 1");
    check_number(frobenius_norm(A, 2, 3), sqrt(91.0), "frobenius_norm (2 x 3)");
    check_number(frobenius_norm(transpose, 3, 2), sqrt(91.0), "frobenius_norm (3 x 2)");

    printf("##################################### DETERMINANT #####################################\n");

    double singular[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0};
    check(matrix_determinant(singular, 3, 3) == 0.0, "[[1, 2, 3], [4, 5, 6], [7, 8, 9]] is singular: determinant 0");
    double D[] = {3.0, 2.0, 4.0, 2.0, 0.0, 2.0, 4.0, 2.0, 3.0};
    check_number(matrix_determinant(D, 3, 3), 8.0, "[[3, 2, 4], [2, 0, 2], [4, 2, 3]]: determinant 8");
    double one[] = {-7.0};
    check_number(matrix_determinant(one, 1, 1), -7.0, "[-7]: determinant -7");

    printf("##################################### EIGENVALUES AND CONVERGENCE #####################################\n");

    /* Roots of the characteristic polynomial, computed with LAPACK (dgeev). */
    double E[] = {12.0, -51.0, 4.0, 6.0, 167.0, -68.0, -4.0, 24.0, -41.0};
    double expected[] = {156.1366840619687, 16.05999093950039, -34.19667500146916};
    double *eigenvalues = matrix_eigenvalues(E, 3, 3, 1000, 1e-15);
    if (eigenvalues) qsort(eigenvalues, 3, sizeof(double), decreasing);
    check_result(eigenvalues, expected, 3, "matrix_eigenvalues (3 x 3, not symmetric)");
    double negative_below[] = {1.0, 2.0, -0.5, 3.0};
    check(has_converged(negative_below, 2, 1e-9) == 0, "has_converged: -0.5 below the diagonal -> 0");
    check(has_converged(negative_below, 2, 0.5) == 1, "has_converged: |-0.5| is within a tolerance of 0.5 -> 1");

    printf("%d check(s) failed.\n", failures);

    return failures;

}
