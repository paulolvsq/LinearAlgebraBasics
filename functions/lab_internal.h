/*
 * Helpers shared by the library's source files. This header is private: it is
 * not copied next to the public header and is not part of the API.
 */

#ifndef LAB_INTERNAL_H
#define LAB_INTERNAL_H

#include "LinearAlgebraBasics.h"

/*
 * Returns 1 if the n values of M are all finite, 0 otherwise. On the first NaN
 * or infinite value, prints an error naming it as M[row][column] (columns =
 * number of columns of M) and the calling function.
 */
static inline int lab_all_finite(const double *M, size_t n, int columns, const char *caller) {
    for (size_t i = 0; i < n; i++) {
        if (!isfinite(M[i])) {
            fprintf(stderr, "Error: Non-finite entry A[%zu][%zu] in %s.\n", i / columns, i % columns, caller);
            return 0;
        }
    }
    return 1;
}

#endif /* LAB_INTERNAL_H */
