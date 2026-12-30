/*
 * Helpers shared by the tests that compare a function with results computed by hand.
 * Each test prints "ok"/"FAIL" for each check, and main returns "failures".
 */

#ifndef HELPERS_H
#define HELPERS_H

#include "LinearAlgebraBasics.h"

/* Largest accepted error, relative to the largest expected value. */
#define TOLERANCE 1e-14

static int failures = 0;

static inline void check(int condition, const char *description) {
    printf("%s - %s\n", condition ? "ok  " : "FAIL", description);
    if (!condition) failures++;
}

/* Same check for a function returning a number. "!(... <= ...)" also catches a NaN. */
static inline void check_number(double result, double expected, const char *description) {
    check(fabs(result - expected) <= TOLERANCE * fabs(expected), description);
}

/* Checks n values: the largest error must be at most TOLERANCE times the largest expected
   value. Fails if result is NULL (the test goes on), or on a NaN or infinite value. The
   wrong values are printed. */
static inline void check_values(const double *result, const double *expected, size_t n, const char *description) {
    double scale = 0.0;
    int correct = result != NULL;
    for (size_t i = 0; i < n; i++)
        scale = fmax(scale, fabs(expected[i]));
    for (size_t i = 0; result && i < n; i++) {
        if (!(fabs(result[i] - expected[i]) <= TOLERANCE * scale)) {
            printf("       entry %d: %.17g, expected %.17g\n", (int)i, result[i], expected[i]);
            correct = 0;
        }
    }
    check(correct, description);
}

/* Same as check_values, then frees the result. */
static inline void check_result(double *result, const double *expected, size_t n, const char *description) {
    check_values(result, expected, n, description);
    free(result);
}

#endif /* HELPERS_H */
