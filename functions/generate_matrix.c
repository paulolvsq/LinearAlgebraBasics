#include "LinearAlgebraBasics.h"
#include <stdint.h>

/* Upper bound (excluded) of the values drawn by generate_matrix_double. */
#define LAB_RANDOM_MAX 100.0

/*
 * SplitMix64 (Steele, Lea and Flood, 2014): a small, fast and well-tested
 * generator of 64-bit values. Each call adds a constant to the state and mixes
 * the result with shifts and multiplications; consecutive outputs look
 * independent. It replaces rand(), whose global state belongs to the calling
 * program and whose sequence differs between platforms.
 */
static uint64_t lab_random_state;

static uint64_t lab_random_next(void) {
    uint64_t z = (lab_random_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

/* Uniform double in [0, 1): the top 53 bits of a 64-bit value (a double has a
   53-bit mantissa) divided by 2^53. */
static double lab_random_unit(void) {
    return (double)(lab_random_next() >> 11) * (1.0 / 9007199254740992.0);
}

/**
 * @brief Generates a matrix with random double values in [0, 100).
 *
 * This function creates a matrix of size rows x columns, where each element
 * is a uniformly distributed random double value in the range [0, 100).
 *
 * The values come from a generator private to the library (SplitMix64): the C
 * library's rand() is neither seeded nor consumed, so a program that uses
 * srand()/rand() itself keeps its own random sequence. The generator is seeded
 * once, on the first call: with the LAB_SEED environment variable if it is set
 * (reproducible runs, e.g. LAB_SEED=42 ./program; the same seed gives the same
 * matrices on every platform), otherwise with the current time. Later calls
 * continue the same sequence, so two matrices generated in a row are different.
 * The generator state is shared: do not call this function from several threads
 * at once.
 *
 * @param rows Number of rows in the matrix (must be positive).
 * @param columns Number of columns in the matrix (must be positive).
 *
 * @return Pointer to the generated matrix on success, or NULL on failure due to invalid dimensions
 *         or memory allocation errors.
 */

double *generate_matrix_double (int rows, int columns) {

    if (rows <= 0 || columns <= 0) {
        fprintf(stderr, "Error: Invalid dimensions (rows=%d, columns=%d) in generate_matrix_double. Both must be strictly positive.\n", rows, columns);
        return NULL;
    }

    double *matrix = malloc((size_t)rows * columns * sizeof(double));

    if (!matrix) {
        fprintf(stderr, "Error: Memory allocation failed for a matrix of size %dx%d in generate_matrix_double.\n", rows, columns);
        return NULL;
    }

    static int seeded = 0;

    if (!seeded) {
        const char *seed = getenv("LAB_SEED");
        lab_random_state = seed ? (uint64_t)strtoull(seed, NULL, 10) : (uint64_t)time(NULL);
        seeded = 1;
    }

    for (size_t i = 0; i < (size_t)rows * columns; i++)
        matrix[i] = lab_random_unit() * LAB_RANDOM_MAX;

    return matrix;

}

/**
 * @brief Generates an identity matrix of given dimension.
 *
 * This function creates a square identity matrix of size dimension x dimension,
 * where all diagonal elements are 1.0 and all off-diagonal elements are 0.0.
 *
 * @param dimension Dimension of the identity matrix (must be positive).
 *
 * @return Pointer to the generated identity matrix on success, or NULL on failure due to invalid dimension
 *         or memory allocation errors.
 */

double *generate_identity_matrix (int dimension) {

    if (dimension <= 0) {
        fprintf(stderr, "Error: Invalid dimension (%d). Must be strictly positive.\n", dimension);
        return NULL;
    }

    double *matrix = malloc((size_t)dimension * dimension * sizeof(double));

    if (!matrix) {
        fprintf(stderr, "Error: Memory allocation failed for identity matrix of size %dx%d.\n", dimension, dimension);
        return NULL;
    }

    for (int i = 0; i < dimension; i++) {
	for (int j = 0; j < dimension; j++) {
	    if (i == j) matrix[(size_t)i * dimension + j] = 1.0;
	    else matrix[(size_t)i * dimension + j] = 0.0;
	}
    }
    
    return matrix;
    
}
	    
