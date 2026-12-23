#include "LinearAlgebraBasics.h"

/*
 * Checks that indexes do not overflow in a matrix of more than INT_MAX (2^31 - 1)
 * entries: 50000 x 50000 = 2.5e9. When i * dimension + j was computed as an int, this
 * test crashed.
 *
 * Such a matrix takes 20 GB, but matrix_trace only reads its diagonal: on Linux and
 * macOS, the memory pages of a calloc that are never used take no physical memory, so
 * one page per row is enough (0.8 GB with the 16 KB pages of macOS, 0.2 GB with 4 KB
 * pages). This is why matrix_trace is the function tested here.
 *
 * The test is skipped (and succeeds) where this does not work: Windows reserves the 20
 * GB in full, AddressSanitizer (make debug) needs memory for the whole block, and the
 * system may refuse the allocation. Its output therefore depends on the machine, so it
 * is listed in NO_REFERENCE (tests/Makefile): only the exit code is checked.
 */

int main(void) {

#if defined(_WIN32) || defined(__SANITIZE_ADDRESS__)

    printf("skip - needs a sparse 20 GB allocation (Windows or AddressSanitizer)\n");
    return 0;

#else

    int n = 50000;
    double *A = calloc((size_t)n * n, sizeof(double));

    if (!A) {
        printf("skip - the system refused to reserve 20 GB\n");
        return 0;
    }

    /* A different value on each row: reading the wrong entry changes the sum. */
    for (int i = 0; i < n; i++)
        A[(size_t)i * n + i] = i + 1.0;

    /* 1 + 2 + ... + n, an integer far below 2^53: the sum is exact. */
    double expected = n * (n + 1.0) / 2.0;
    int success = matrix_trace(A, n) == expected;

    printf("%s - matrix_trace on a 50000 x 50000 matrix (more than INT_MAX entries)\n", success ? "ok  " : "FAIL");

    free(A);

    return success ? 0 : 1;

#endif

}
