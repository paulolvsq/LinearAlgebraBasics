#include "helpers.h"

/* Compares the QR decomposition of a 3 x 3 and a 3 x 2 matrix with the one computed by hand. */

static void check_QR(const double *A, int rows, int columns, const double *Q, const double *R, const char *name) {
    const char *versions[] = {"QR_decomposition", "QR_decomposition_parallel"};
    for (int v = 0; v < 2; v++) {
        QR *qr = v ? QR_decomposition_parallel(A, rows, columns) : QR_decomposition(A, rows, columns);
        char description[160];
        snprintf(description, sizeof description, "%s, %s: Q", name, versions[v]);
        check_values(qr ? qr->Q : NULL, Q, (size_t)rows * columns, description);
        snprintf(description, sizeof description, "%s, %s: R", name, versions[v]);
        check_values(qr ? qr->R : NULL, R, (size_t)columns * columns, description);
        QR_free(qr);
    }
}

int main(void) {

    printf("##################################### QR DECOMPOSITION #####################################\n");

    double A[] = {12.0, -51.0, 4.0, 6.0, 167.0, -68.0, -4.0, 24.0, -41.0};
    double A_Q[] = {6.0 / 7.0, -69.0 / 175.0, -58.0 / 175.0,
                    3.0 / 7.0, 158.0 / 175.0, 6.0 / 175.0,
                    -2.0 / 7.0, 6.0 / 35.0, -33.0 / 35.0};
    double A_R[] = {14.0, 21.0, -14.0,
                    0.0, 175.0, -70.0,
                    0.0, 0.0, 35.0};
    check_QR(A, 3, 3, A_Q, A_R, "3 x 3");

    double B[] = {3.0, 1.0, 0.0, 2.0, 4.0, 3.0};
    double B_Q[] = {0.6, -0.8 / sqrt(5.0),
                    0.0, 2.0 / sqrt(5.0),
                    0.8, 0.6 / sqrt(5.0)};
    double B_R[] = {5.0, 3.0,
                    0.0, sqrt(5.0)};
    check_QR(B, 3, 2, B_Q, B_R, "3 x 2 (thin decomposition)");

    printf("%d check(s) failed.\n", failures);

    return failures;

}
