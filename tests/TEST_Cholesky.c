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

    /* Not positive definite. With entries of 1e308, L[3][2] is infinity - infinity = NaN, and so
       is the last pivot: it must be refused, as it is when the matrix is scaled down. */
    double overflow[] = {1e300, 0.0, 1e303, 1e308,
                         0.0, 1e300, 1e303, -1e308,
                         1e303, 1e303, 1e308, 0.0,
                         1e308, -1e308, 0.0, 1e308};
    cholesky = Cholesky_decomposition(overflow, 4);
    check(cholesky == NULL, "not positive definite, entries of 1e308 (overflow): refused");
    Cholesky_free(cholesky);

    for (int i = 0; i < 16; i++)
        overflow[i] *= 1e-300;
    cholesky = Cholesky_decomposition(overflow, 4);
    check(cholesky == NULL, "same matrix * 1e-300: refused");
    Cholesky_free(cholesky);

    printf("%d check(s) failed.\n", failures);

    return failures;

}
