#include "helpers.h"

/* Compares sequential_vector_matrix_product (A * X) with results computed by hand. */

int main(void) {

    printf("##################################### MATRIX-VECTOR PRODUCT #####################################\n");

    double A[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0};
    double X[] = {1.0, 2.0, 3.0};
    double AX[] = {14.0, 32.0, 50.0};
    check_result(sequential_vector_matrix_product(A, 3, 3, X, 3), AX, 3, "(3 x 3) * vector");

    double A2[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0, 18.0, 19.0, 20.0};
    double X2[] = {1.0, 2.0, 3.0, 4.0};
    double A2X2[] = {30.0, 70.0, 110.0, 150.0, 190.0};
    check_result(sequential_vector_matrix_product(A2, 5, 4, X2, 4), A2X2, 5, "(5 x 4) * vector");

    double X3[] = {1.0, -1.0, 1.0, -1.0, 1.0};
    double A3X3[] = {3.0, 8.0, 13.0, 18.0};
    check_result(sequential_vector_matrix_product(A2, 4, 5, X3, 5), A3X3, 4, "(4 x 5) * vector with negative entries");

    double *identity = generate_identity_matrix(4);
    check_result(identity ? sequential_vector_matrix_product(identity, 4, 4, X2, 4) : NULL, X2, 4, "identity * vector: unchanged");
    free(identity);

    printf("%d check(s) failed.\n", failures);

    return failures;

}
