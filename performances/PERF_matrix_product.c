#include "LinearAlgebraBasics.h"
#include <omp.h>

/* Largest accepted difference between the sequential and parallel results,
   relative to the largest absolute value of the sequential result. */
#define TOLERANCE 1e-8

/* max |X - Y| / max |X| over n values (absolute difference if X is all zeros);
   INFINITY if a value is NaN or infinite (fmax would silently ignore a NaN). */
static double relative_difference(const double *X, const double *Y, size_t n) {
    double difference = 0.0, scale = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (!isfinite(X[i]) || !isfinite(Y[i])) return INFINITY;
        difference = fmax(difference, fabs(X[i] - Y[i]));
        scale = fmax(scale, fabs(X[i]));
    }
    return scale > 0.0 ? difference / scale : difference;
}

/* Prints the timing summary and the check; returns 0 if difference <= TOLERANCE. */
static int report(double sequential, double parallel, const char *label, double difference) {
    printf("Speedup : %.2fx with %d thread(s).\n", sequential / parallel, omp_get_max_threads());
    printf("%s : %.3e -> %s\n", label, difference, difference <= TOLERANCE ? "OK" : "MISMATCH");
    return difference <= TOLERANCE ? 0 : 1;
}

int main(void) {

    int P_rows = 2000;
    int P_columns = 2000;
    int Q_rows = 2000;
    int Q_columns = 2000;

    double *P = generate_matrix_double(P_rows, P_columns);
    double *Q = generate_matrix_double(Q_rows, Q_columns);

    if (!P || !Q) {
        free(P);
        free(Q);
        return 1;
    }

    printf("##################################### TEST SEQUENTIAL MATRIX PRODUCT #####################################\n");

    double begin = omp_get_wtime();
    double *X_sequential = sequential_matrix_product(P, P_rows, P_columns, Q, Q_rows, Q_columns);
    double sequential = omp_get_wtime() - begin;

    printf("Elapsed time : %.3f s.\n", sequential);

    printf("##################################### TEST PARALLEL MATRIX PRODUCT #####################################\n");

    begin = omp_get_wtime();
    double *X_parallel = parallel_matrix_product(P, P_rows, P_columns, Q, Q_rows, Q_columns);
    double parallel = omp_get_wtime() - begin;

    printf("Elapsed time : %.3f s.\n", parallel);

    int status = 1;

    if (X_sequential && X_parallel)
        status = report(sequential, parallel, "Relative difference (parallel vs sequential)", relative_difference(X_sequential, X_parallel, (size_t)P_rows * Q_columns));
    else
        fprintf(stderr, "Error: matrix product failed in the benchmark.\n");

    free(P);
    free(Q);
    free(X_sequential);
    free(X_parallel);

    return status;

}
