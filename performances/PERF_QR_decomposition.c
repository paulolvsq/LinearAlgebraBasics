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

    int rows = 2000;
    int columns = 2000;

    /* QR_decomposition works on its own copy of A, so both runs can share it. */
    double *A = generate_matrix_double(rows, columns);

    if (!A) return 1;

    printf("##################################### TEST QR DECOMPOSITION SEQUENTIAL #####################################\n");

    double begin = omp_get_wtime();
    QR *QR_sequential = QR_decomposition(A, rows, columns);
    double sequential = omp_get_wtime() - begin;

    printf("Elapsed time : %.3f s.\n", sequential);

    printf("##################################### TEST QR DECOMPOSITION PARALLEL #####################################\n");

    begin = omp_get_wtime();
    QR *QR_parallel = QR_decomposition_parallel(A, rows, columns);
    double parallel = omp_get_wtime() - begin;

    printf("Elapsed time : %.3f s.\n", parallel);

    if (!QR_sequential || !QR_parallel) {
        fprintf(stderr, "Error: QR decomposition failed in the benchmark.\n");
        QR_free(QR_sequential);
        QR_free(QR_parallel);
        free(A);
        return 1;
    }

    double difference = fmax(relative_difference(QR_sequential->Q, QR_parallel->Q, (size_t)rows * columns),
                             relative_difference(QR_sequential->R, QR_parallel->R, (size_t)columns * columns));
    int status = report(sequential, parallel, "Relative difference (parallel vs sequential)", difference);

    QR_free(QR_sequential);
    QR_free(QR_parallel);
    free(A);

    return status;

}
