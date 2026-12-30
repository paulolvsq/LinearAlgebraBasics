#include "lab_internal.h"
#include <string.h>

/**
 * @brief Allocates and initializes a Cholesky decomposition structure.
 *
 * This function creates a Cholesky decomposition structure for a given matrix A
 * and initializes its components (A, L, and Lᵀ). The input matrix A is copied into
 * the structure, and the matrices L and Lᵀ are initialized to zero.
 *
 * @param A Pointer to the input square matrix (size: size x size).
 * @param size Dimension of the square matrix A (must be positive).
 *
 * @return Pointer to the Cholesky structure on success, or NULL on failure due to
 *         invalid dimensions or memory allocation errors.
 */

Cholesky *create_Cholesky(const double *A, int size) {

    if (!A) {
	fprintf(stderr, "Error: Null pointer detected for input matrix A in create_Cholesky.\n");
	return NULL;
    }
    
    if (size <= 0) {
	fprintf(stderr, "Error: Invalid size (%d). Must be strictly positive.\n", size);
	return NULL;
    }
    
    Cholesky *Cholesky_decomposition = malloc(sizeof(Cholesky));

    if (!Cholesky_decomposition) {
        fprintf(stderr, "Error: Memory allocation failed for Cholesky structure.\n");
        return NULL;
    }

    Cholesky_decomposition->size = size;

    Cholesky_decomposition->A = malloc((size_t)size * size * sizeof(double));
    Cholesky_decomposition->L = calloc((size_t)size * size, sizeof(double));
    Cholesky_decomposition->L_t = calloc((size_t)size * size, sizeof(double));

    if (!Cholesky_decomposition->A || !Cholesky_decomposition->L || !Cholesky_decomposition->L_t) {
        fprintf(stderr, "Error: Memory allocation failed for matrices in Cholesky structure.\n");
        Cholesky_free(Cholesky_decomposition);
        return NULL;
    }

    memcpy(Cholesky_decomposition->A, A, (size_t)size * size * sizeof(double));

    return Cholesky_decomposition;

}

/**
 * @brief Performs Cholesky decomposition on a symmetric positive-definite matrix.
 *
 * This function decomposes a symmetric positive-definite matrix A into a lower triangular matrix L
 * such that A = L * Lᵀ. The resulting matrices L and Lᵀ are stored in the Cholesky structure.
 *
 * The function checks if the input matrix is symmetric (up to LAB_NOT_EQUAL) and positive definite before performing the decomposition.
 *
 * @param A Pointer to the input square matrix (size: size x size).
 * @param size Dimension of the square matrix A (must be positive).
 *
 * @return Pointer to the Cholesky structure containing matrices A, L, and Lᵀ on success,
 *         or NULL on failure due to invalid dimensions, a NaN or infinite entry, non-symmetric matrix,
 *         non-positive definite matrix, or memory allocation errors.
 */

Cholesky *Cholesky_decomposition(const double *A, int size) {

    if (!A) {
	fprintf(stderr, "Error: Null input matrix in Cholesky_decomposition.\n");
	return NULL;
    }
    
    if (size <= 0) {
	fprintf(stderr, "Error: Invalid size (%d) in Cholesky_decomposition.\n", size);
	return NULL;
    }

    if (!lab_all_finite(A, (size_t)size * size, size, __func__))
        return NULL;

    /* Scale of the relative tests below (see lab_max_abs in lab_internal.h). */
    double scale = lab_max_abs(A, (size_t)size * size);
    double zero_threshold = LAB_EPSILON * scale;

    for (int i = 0; i < size; i++) {
        for (int j = i + 1; j < size; j++) {
            if (LAB_NOT_EQUAL(A[(size_t)i * size + j], A[(size_t)j * size + i], scale)) {
                fprintf(stderr, "Error: Matrix is not symmetric in Cholesky_decomposition (A[%d][%d]=%g, A[%d][%d]=%g).\n",
                        i, j, A[(size_t)i * size + j], j, i, A[(size_t)j * size + i]);
                return NULL;
            }
        }
        if (A[(size_t)i * size + i] <= 0) {
            fprintf(stderr, "Error: Matrix is not positive definite in Cholesky_decomposition (A[%d][%d]=%g <= 0).\n", i, i, A[(size_t)i * size + i]);
            return NULL;
        }
    }

    Cholesky *Cholesky_decomp = create_Cholesky(A, size);
    
    if (!Cholesky_decomp) {
	fprintf(stderr, "Error: Failed to create Cholesky decomposition structure.\n");
	return NULL;
    }

    for (int i = 0; i < size; i++) {
        for (int j = 0; j <= i; j++) {
            double sum = 0.0;

            if (j == i) { 
                for (int k = 0; k < j; k++)
                    sum += Cholesky_decomp->L[(size_t)j * size + k] * Cholesky_decomp->L[(size_t)j * size + k];

                double diag_value = A[(size_t)j * size + j] - sum;
		
                /* Zero or negative up to rounding (relative to the scale of A): not positive definite.
                   Written with "!" to refuse a NaN too: with entries near 1e308, the sums above can
                   overflow to infinity - infinity. */
                if (!(diag_value > zero_threshold)) {
                    fprintf(stderr, "Error: Matrix is not positive definite in Cholesky_decomposition (row %d).\n", j);
                    Cholesky_free(Cholesky_decomp);
                    return NULL;
                }

                Cholesky_decomp->L[(size_t)j * size + j] = sqrt(diag_value);
            }
	    else { 
                for (int k = 0; k < j; k++)
                    sum += Cholesky_decomp->L[(size_t)i * size + k] * Cholesky_decomp->L[(size_t)j * size + k];

                Cholesky_decomp->L[(size_t)i * size + j] = (A[(size_t)i * size + j] - sum) / Cholesky_decomp->L[(size_t)j * size + j];
            }
        }
    }

    for (int i = 0; i < size; i++) {
	for (int j = 0; j < size; j++) {
	    Cholesky_decomp->L_t[(size_t)j * size + i] = Cholesky_decomp->L[(size_t)i * size + j];
	}
    }
    
    return Cholesky_decomp;
}

/**
 * @brief Solves A * x = b with a Cholesky decomposition already computed: A = L * L^T.
 *
 * The factors are not modified: decompose A once, then call this function for each b.
 * It costs O(n^2) operations, against O(n^3) for the decomposition.
 * A is symmetric positive definite, so it is never singular.
 *
 * A * x = b becomes L * (L^T * x) = b: solve L * y = b, then L^T * x = y.
 *
 * @param factors Pointer to a structure returned by Cholesky_decomposition
 *                (not by create_Cholesky, which does not compute the factors).
 * @param b Pointer to the right-hand side (size: size).
 *
 * @return Pointer to the solution x (size: size), to be freed by the caller, or NULL on
 *         failure due to a null pointer, a NaN or infinite entry in b, a
 *         result too large for a double, or memory allocation errors.
 */

double *Cholesky_solve(const Cholesky *factors, const double *b) {

    if (!factors || !b) {
        fprintf(stderr, "Error: Null pointer detected in Cholesky_solve.\n");
        return NULL;
    }

    if (!lab_finite_b(b, factors->size, __func__))
        return NULL;

    int n = factors->size;
    double *y = forward_substitution(factors->L, n, b);
    double *x = y ? backward_substitution(factors->L_t, n, y) : NULL;

    free(y);

    if (!x)
        fprintf(stderr, "Error: Substitution failed in Cholesky_solve.\n");

    if (x && !lab_no_overflow(x, n, __func__)) {
        free(x);
        return NULL;
    }

    return x;

}

/**
 * @brief Frees all memory associated with a Cholesky decomposition structure.
 *
 * This function releases the memory allocated for the matrices A, L, and Lᵀ,
 * as well as the Cholesky structure itself.
 *
 * @param Cholesky_decomposition Pointer to the Cholesky structure to free.
 */

void Cholesky_free(Cholesky *Cholesky_decomposition) {

    if (!Cholesky_decomposition) return;

    free(Cholesky_decomposition->A);
    free(Cholesky_decomposition->L);
    free(Cholesky_decomposition->L_t);

    free(Cholesky_decomposition);

}
    
