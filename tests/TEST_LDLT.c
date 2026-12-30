#include "helpers.h"

/* Compares an LDLT decomposition with the one computed by hand (exact fractions). */

int main(void) {

    printf("##################################### LDLT #####################################\n");

    double A[] = {7.0, 3.0, -1.0, 2.0,
                  3.0, 8.0, 1.0, -4.0,
                  -1.0, 1.0, 4.0, -1.0,
                  2.0, -4.0, -1.0, 6.0};
    double L[] = {1.0, 0.0, 0.0, 0.0,
                  3.0 / 7.0, 1.0, 0.0, 0.0,
                  -1.0 / 7.0, 10.0 / 47.0, 1.0, 0.0,
                  2.0 / 7.0, -34.0 / 47.0, 15.0 / 167.0, 1.0};
    double D[] = {7.0, 0.0, 0.0, 0.0,
                  0.0, 47.0 / 7.0, 0.0, 0.0,
                  0.0, 0.0, 167.0 / 47.0, 0.0,
                  0.0, 0.0, 0.0, 315.0 / 167.0};
    double L_t[] = {1.0, 3.0 / 7.0, -1.0 / 7.0, 2.0 / 7.0,
                    0.0, 1.0, 10.0 / 47.0, -34.0 / 47.0,
                    0.0, 0.0, 1.0, 15.0 / 167.0,
                    0.0, 0.0, 0.0, 1.0};
    LDLT *ldlt = LDLT_decomposition(A, 4);
    check_values(ldlt ? ldlt->L : NULL, L, 16, "4 x 4: L");
    check_values(ldlt ? ldlt->D : NULL, D, 16, "4 x 4: D (1 x 1 blocks only)");
    check_values(ldlt ? ldlt->L_t : NULL, L_t, 16, "4 x 4: L_t is the transpose of L");
    check(ldlt && ldlt->P[0] == 0 && ldlt->P[1] == 1 && ldlt->P[2] == 2 && ldlt->P[3] == 3, "4 x 4: no swap needed, P is the identity");
    LDLT_free(ldlt);

    printf("%d check(s) failed.\n", failures);

    return failures;

}
