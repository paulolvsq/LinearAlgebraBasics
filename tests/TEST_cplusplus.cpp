#include "LinearAlgebraBasics.h"

/*
 * Checks that the library can be used from C++. Without extern "C" in the header, this
 * program would compile but not link. One function of each kind is enough, since
 * extern "C" covers the whole header.
 * Prints "ok"/"FAIL" for each check; the exit code is the number of failures.
 */

static int failures = 0;

static void check(bool condition, const char *description) {
    printf("%s - %s\n", condition ? "ok  " : "FAIL", description);
    if (!condition) failures++;
}

int main() {

    /* 2 x + y = 3 and x + 3 y = 4: x = y = 1. */
    const double A[] = {2.0, 1.0, 1.0, 3.0};
    const double b[] = {3.0, 4.0};

    double *x = solve_LU_system(A, b, 2);
    check(x && fabs(x[0] - 1.0) < 1e-14 && fabs(x[1] - 1.0) < 1e-14, "function returning an array (solve_LU_system)");
    free(x);

    check(matrix_trace(A, 2) == 5.0, "function returning a number (matrix_trace)");

    LU *lu = LU_decomposition(A, 2, 2);
    check(lu && lu->rows == 2 && lu->U[0] == 2.0, "structure (LU_decomposition, LU_free)");
    LU_free(lu);

    printf("%d check(s) failed.\n", failures);

    return failures;

}
