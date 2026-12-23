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

/* ||L * U - P * A|| / ||A|| with max norms: how well a factorisation reproduces A.
   Each factorisation is checked through this residual, which does not depend on
   rounding details. Returns INFINITY if an allocation fails. */
static double residual(const LU *factors, const double *A, int n) {
    double *product = parallel_matrix_product(factors->L, n, n, factors->U, n, n);
    double *PA = malloc((size_t)n * n * sizeof(double));
    double value = INFINITY;
    if (product && PA) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) PA[(size_t)i * n + j] = A[(size_t)factors->P[i] * n + j];
        value = relative_difference(PA, product, (size_t)n * n);
    }
    free(product);
    free(PA);
    return value;
}

/* Prints the timing summary and the check; returns 0 if difference <= TOLERANCE. */
static int report(double sequential, double parallel, const char *label, double difference) {
    printf("Speedup : %.2fx with %d thread(s).\n", sequential / parallel, omp_get_max_threads());
    printf("%s : %.3e -> %s\n", label, difference, difference <= TOLERANCE ? "OK" : "MISMATCH");
    return difference <= TOLERANCE ? 0 : 1;
}

int main(void) {

    int rows = 3000;
    int columns = 3000;

    double *A = generate_matrix_double(rows, columns);

    if (!A) return 1;

    printf("##################################### TEST LU DECOMPOSITION SEQUENTIAL #####################################\n");

    double begin = omp_get_wtime();
    LU *LU_sequential = LU_decomposition(A, rows, columns);
    double sequential = omp_get_wtime() - begin;

    printf("Elapsed time : %.3f s.\n", sequential);

    printf("##################################### TEST LU DECOMPOSITION PARALLEL #####################################\n");

    begin = omp_get_wtime();
    LU *LU_parallel = LU_decomposition_parallel(A, rows, columns);
    double parallel = omp_get_wtime() - begin;

    printf("Elapsed time : %.3f s.\n", parallel);

    if (!LU_sequential || !LU_parallel) {
        fprintf(stderr, "Error: LU decomposition failed in the benchmark.\n");
        LU_free(LU_sequential);
        LU_free(LU_parallel);
        free(A);
        return 1;
    }

    double residual_sequential = residual(LU_sequential, A, rows);
    double residual_parallel = residual(LU_parallel, A, rows);

    printf("Residual ||LU - PA|| / ||A|| : sequential %.3e, parallel %.3e\n", residual_sequential, residual_parallel);

    int status = report(sequential, parallel, "Largest residual", fmax(residual_sequential, residual_parallel));

    LU_free(LU_sequential);
    LU_free(LU_parallel);
    free(A);

    return status;

}
