#include "helpers.h"

/* Compares sequential_matrix_product with results computed by hand. */

int main(void) {

    printf("##################################### MATRIX PRODUCT #####################################\n");

    double P[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0};
    double Q[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    double PQ[] = {22.0, 28.0, 49.0, 64.0, 76.0, 100.0};
    check_result(sequential_matrix_product(P, 3, 3, Q, 3, 2), PQ, 6, "(3 x 3) * (3 x 2)");

    double P2[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0, 18.0, 19.0, 20.0};
    double Q2[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0};
    double P2Q2[] = {95.0, 110.0, 220.0, 260.0, 345.0, 410.0, 470.0, 560.0};
    check_result(sequential_matrix_product(P2, 4, 5, Q2, 5, 2), P2Q2, 8, "(4 x 5) * (5 x 2)");

    double row[] = {2.0, -3.0}, column[] = {5.0, 4.0};
    double inner[] = {-2.0}, outer[] = {10.0, -15.0, 8.0, -12.0};
    check_result(sequential_matrix_product(row, 1, 2, column, 2, 1), inner, 1, "(1 x 2) * (2 x 1)");
    check_result(sequential_matrix_product(column, 2, 1, row, 1, 2), outer, 4, "(2 x 1) * (1 x 2)");

    double *identity = generate_identity_matrix(5);
    check_result(identity ? sequential_matrix_product(P2, 4, 5, identity, 5, 5) : NULL, P2, 20, "(4 x 5) * identity: unchanged");
    free(identity);

    printf("%d check(s) failed.\n", failures);

    return failures;

}
