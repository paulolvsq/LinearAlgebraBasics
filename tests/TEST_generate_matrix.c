#include "helpers.h"

/* Checks the identity matrix, and the first random values of a fixed seed. */

int main(void) {

    /* putenv, not setenv: setenv is POSIX only and missing on Windows (MinGW). */
    putenv("LAB_SEED=2026");

    printf("##################################### GENERATED MATRICES #####################################\n");

    double identity[] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    check_result(generate_identity_matrix(3), identity, 9, "generate_identity_matrix (3 x 3)");

    /* Computed with an independent implementation of SplitMix64 (in Python). */
    double first[] = {85.78542230112181, 47.162738394145705};
    double next[] = {66.7344955216218, 38.47744192077052};
    check_result(generate_matrix_double(1, 2), first, 2, "generate_matrix_double: first values of seed 2026");
    check_result(generate_matrix_double(2, 1), next, 2, "generate_matrix_double: the second matrix continues the sequence");

    double *matrix = generate_matrix_double(30, 40);
    int in_range = matrix != NULL;
    for (int i = 0; matrix && i < 1200; i++)
        if (!(matrix[i] >= 0.0 && matrix[i] < 100.0)) in_range = 0;
    check(in_range, "generate_matrix_double (30 x 40): every value is in [0, 100)");
    free(matrix);

    printf("%d check(s) failed.\n", failures);

    return failures;

}
