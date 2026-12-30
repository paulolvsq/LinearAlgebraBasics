#include "helpers.h"

/* Compares a Cholesky decomposition with the one computed by hand. */

int main(void) {

    printf("##################################### CHOLESKY #####################################\n");

    double A[] = {1.0, 1.0, 1.0, 1.0,
                  1.0, 5.0, 5.0, 5.0,
                  1.0, 5.0, 14.0, 14.0,
                  1.0, 5.0, 14.0, 15.0};
    double L[] = {1.0, 0.0, 0.0, 0.0,
                  1.0, 2.0, 0.0, 0.0,
                  1.0, 2.0, 3.0, 0.0,
                  1.0, 2.0, 3.0, 1.0};
    double L_t[] = {1.0, 1.0, 1.0, 1.0,
                    0.0, 2.0, 2.0, 2.0,
                    0.0, 0.0, 3.0, 3.0,
                    0.0, 0.0, 0.0, 1.0};
    Cholesky *cholesky = Cholesky_decomposition(A, 4);
    check_values(cholesky ? cholesky->L : NULL, L, 16, "4 x 4: L");
    check_values(cholesky ? cholesky->L_t : NULL, L_t, 16, "4 x 4: L_t is the transpose of L");
    Cholesky_free(cholesky);

    double B[] = {4.0, -2.0, -2.0, 10.0};
    double B_L[] = {2.0, 0.0, -1.0, 3.0};
    cholesky = Cholesky_decomposition(B, 2);
    check_values(cholesky ? cholesky->L : NULL, B_L, 4, "2 x 2 with negative entries: L");
    Cholesky_free(cholesky);

    /* The tolerance is relative to the largest entry, here the last one (1e6): an asymmetry
       of 1e-5 is negligible. */
    double large_last[] = {1.0, 0.5, 0.50001, 1e6};
    cholesky = Cholesky_decomposition(large_last, 2);
    check(cholesky != NULL, "asymmetry of 1e-5 in a matrix whose largest entry is 1e6: accepted");
    Cholesky_free(cholesky);

    printf("%d check(s) failed.\n", failures);

    return failures;

}
