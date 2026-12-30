#include "helpers.h"

/* Compares solve_LU_system and matrix_inverse with results computed by hand. */

int main(void) {

    double A[] = {1.0, 1.0, 1.0, 3.0, 1.0, -3.0, 1.0, -2.0, -5.0};
    double b[] = {1.0, 5.0, 10.0};

    printf("##################################### SOLVE AND INVERSE #####################################\n");

    double x[] = {6.0, -7.0, 2.0};
    check_result(solve_LU_system(A, b, 3), x, 3, "solve_LU_system (3 x 3)");
    double inverse[] = {11.0 / 6.0, -0.5, 2.0 / 3.0,
                        -2.0, 1.0, -1.0,
                        7.0 / 6.0, -0.5, 1.0 / 3.0};
    check_result(matrix_inverse(A, 3), inverse, 9, "matrix_inverse (3 x 3)");

    double one[] = {-4.0}, one_b[] = {2.0}, one_x[] = {-0.5}, one_inverse[] = {-0.25};
    check_result(solve_LU_system(one, one_b, 1), one_x, 1, "solve_LU_system (1 x 1)");
    check_result(matrix_inverse(one, 1), one_inverse, 1, "matrix_inverse (1 x 1)");

    printf("%d check(s) failed.\n", failures);

    return failures;

}
