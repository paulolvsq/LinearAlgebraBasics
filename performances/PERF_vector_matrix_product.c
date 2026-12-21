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

    /* 20000 x 20000 doubles = 3.2 GB. Indexes are int, so rows * columns must stay below 2^31. */
    int A_rows = 20000;
    int A_columns = 20000;
    int dimension = 20000;

    double *A = generate_matrix_double(A_rows, A_columns);
    double *X = generate_matrix_double(dimension, 1);

    if (!A || !X) {
        free(A);
        free(X);
        return 1;
    }

    printf("##################################### TEST SEQUENTIAL VECTOR MATRIX PRODUCT #####################################\n");

    double begin = omp_get_wtime();
    double *vector_sequential = sequential_vector_matrix_product(A, A_rows, A_columns, X, dimension);
    double sequential = omp_get_wtime() - begin;

    printf("Elapsed time : %.3f s.\n", sequential);

    printf("##################################### TEST PARALLEL VECTOR MATRIX PRODUCT #####################################\n");

    begin = omp_get_wtime();
    double *vector_parallel = parallel_vector_matrix_product(A, A_rows, A_columns, X, dimension);
    double parallel = omp_get_wtime() - begin;

    printf("Elapsed time : %.3f s.\n", parallel);

    int status = 1;

    if (vector_sequential && vector_parallel)
        status = report(sequential, parallel, "Relative difference (parallel vs sequential)", relative_difference(vector_sequential, vector_parallel, (size_t)A_rows));
    else
        fprintf(stderr, "Error: vector-matrix product failed in the benchmark.\n");

    free(vector_sequential);
    free(vector_parallel);
    free(X);
    free(A);

    return status;

}
