#include "helpers.h"

/* Compares the LU decomposition of two 3 x 3 matrices with the one computed by hand. */

static void check_LU(const double *A, const double *L, const double *U, const int *P, int sign, const char *name) {
    const char *versions[] = {"LU_decomposition", "LU_decomposition_parallel"};
    for (int v = 0; v < 2; v++) {
        LU *lu = v ? LU_decomposition_parallel(A, 3, 3) : LU_decomposition(A, 3, 3);
        char description[160];
        snprintf(description, sizeof description, "%s, %s: L", name, versions[v]);
        check_values(lu ? lu->L : NULL, L, 9, description);
        snprintf(description, sizeof description, "%s, %s: U", name, versions[v]);
        check_values(lu ? lu->U : NULL, U, 9, description);
        snprintf(description, sizeof description, "%s, %s: P and sign", name, versions[v]);
        check(lu && lu->P[0] == P[0] && lu->P[1] == P[1] && lu->P[2] == P[2] && lu->sign == sign, description);
        LU_free(lu);
    }
}

int main(void) {

    printf("##################################### LU DECOMPOSITION #####################################\n");

    double A[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0};
    double A_L[] = {1.0, 0.0, 0.0,
                    1.0 / 7.0, 1.0, 0.0,
                    4.0 / 7.0, 0.5, 1.0};
    double A_U[] = {7.0, 8.0, 9.0,
                    0.0, 6.0 / 7.0, 12.0 / 7.0,
                    0.0, 0.0, 0.0};
    int A_P[] = {2, 0, 1};
    check_LU(A, A_L, A_U, A_P, 1, "singular matrix");

    double B[] = {3.0, 2.0, 4.0, 2.0, 0.0, 2.0, 4.0, 2.0, 3.0};
    double B_L[] = {1.0, 0.0, 0.0,
                    0.5, 1.0, 0.0,
                    0.75, -0.5, 1.0};
    double B_U[] = {4.0, 2.0, 3.0,
                    0.0, -1.0, 0.5,
                    0.0, 0.0, 2.0};
    int B_P[] = {2, 1, 0};
    check_LU(B, B_L, B_U, B_P, -1, "invertible matrix");

    printf("%d check(s) failed.\n", failures);

    return failures;

}
