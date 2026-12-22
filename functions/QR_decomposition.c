#include "lab_internal.h"
#include <string.h>

/**
 * @brief Allocates and initializes a QR decomposition structure.
 *
 * This function creates a QR decomposition structure for a given matrix A
 * and initializes its components (Q, R, and A).
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive).
 * @param columns Number of columns in the matrix (must be positive).
 *
 * @return Pointer to the QR structure containing Q, R, and A matrices on success,
 *         or NULL on failure due to invalid dimensions or memory allocation errors.
 */

QR *create_QR(double *A, int rows, int columns) {

    if (rows <= 0 || columns <= 0) {
        fprintf(stderr, "Error: Invalid dimensions for QR decomposition (rows=%d, columns=%d). Both must be strictly positive.\n", rows, columns);
        return NULL;
    }

    if (!A) {
        fprintf(stderr, "Error: Null pointer detected for input matrix in create_QR.\n");
        return NULL;
    }

    QR *QR_decomposition = malloc(sizeof(QR));

    if (!QR_decomposition) {
        fprintf(stderr, "Error: Memory allocation failed for QR structure.\n");
        return NULL;
    }

    QR_decomposition->rows = rows;
    QR_decomposition->columns = columns;

    QR_decomposition->A = malloc((size_t)rows * columns * sizeof(double));
    QR_decomposition->Q = malloc((size_t)rows * columns * sizeof(double));
    QR_decomposition->R = calloc((size_t)columns * columns, sizeof(double));

    if (!QR_decomposition->A || !QR_decomposition->Q || !QR_decomposition->R) {
        fprintf(stderr, "Error: Memory allocation failed for matrices in create_QR.\n");
        free(QR_decomposition->A);
        free(QR_decomposition->Q);
        free(QR_decomposition->R);
        free(QR_decomposition);
        return NULL;
    }

    memcpy(QR_decomposition->A, A, (size_t)rows * columns * sizeof(double));
    
    return QR_decomposition;

}

/**
 * @brief Performs QR decomposition on a given matrix using the Modified Gram-Schmidt method.
 *
 * This function decomposes a matrix A into an orthogonal matrix Q
 * and an upper triangular matrix R such that A = Q * R.
 * The orthogonalisation runs in place in Q, which starts as a copy of A,
 * so QR->A keeps the original matrix.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive).
 * @param columns Number of columns in the matrix (must be positive).
 *
 * @return Pointer to the QR structure containing Q and R matrices on success,
 *         or NULL on failure due to invalid dimensions, a NaN or infinite entry, singular columns,
 *         or memory allocation errors.
 */

QR *QR_decomposition(double *A, int rows, int columns) {
    
    QR *QR_decomposition = create_QR(A, rows, columns);

    if (!QR_decomposition) {
        fprintf(stderr, "Error: Failed to create QR decomposition structure.\n");
        return NULL;
    }

    if (!lab_all_finite(A, (size_t)rows * columns, columns, __func__)) {
        QR_free(QR_decomposition);
        return NULL;
    }

    /* Modified Gram-Schmidt in place in Q, which starts as a copy of A: column k of Q
       is normalised, then removed from the columns i > k. QR->A is left untouched. */
    double *Q = QR_decomposition->Q;
    memcpy(Q, QR_decomposition->A, (size_t)rows * columns * sizeof(double));

    double val;
    
    for (int k = 0; k < columns; k++) {

	double s = 0.0;

	for (int j = 0; j < rows; j++) {
	    val = Q[j * columns + k];
	    s += val * val;
	}
	
	if (s < LAB_EPSILON) { 
            fprintf(stderr, "Error: Column %d is singular or zero during QR decomposition and s = %lf.\n", k, s);
            QR_free(QR_decomposition);
            return NULL;
        }
	
	QR_decomposition->R[k * columns + k] = sqrt(s);
	
	for (int j = 0; j < rows; j++) {
	    Q[j * columns + k] = Q[j * columns + k] / QR_decomposition->R[k * columns + k];
	}
	
	for (int i = k + 1; i < columns; i++) {
	    s = 0.0;
	    for (int j = 0; j < rows; j++) {
		s += Q[j * columns + i] * Q[j * columns + k];
	    }
	    QR_decomposition->R[k * columns + i] = s;
	    for (int j = 0; j < rows; j++) {
		Q[j * columns + i] = Q[j * columns + i] - QR_decomposition->R[k * columns + i] * Q[j * columns + k];
	    }
	}
	
    }

    return QR_decomposition;
    
}

/**
 * @brief Performs parallelized QR decomposition on a given matrix using OpenMP.
 *
 * This function decomposes a matrix A into an orthogonal matrix Q
 * and an upper triangular matrix R such that A = Q * R. The computation is
 * parallelized using OpenMP for improved performance on large matrices.
 * The orthogonalisation runs in place in Q, which starts as a copy of A,
 * so QR->A keeps the original matrix.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive).
 * @param columns Number of columns in the matrix (must be positive).
 *
 * @return Pointer to the QR structure containing Q and R matrices on success,
 *         or NULL on failure due to invalid dimensions, a NaN or infinite entry, singular columns,
 *         or memory allocation errors.
 */

QR *QR_decomposition_parallel(double *A, int rows, int columns) {
    
    QR *QR_decomposition = create_QR(A, rows, columns);

    if (!QR_decomposition) {
        fprintf(stderr, "Error: Failed to create parallelized QR decomposition structure.\n");
        return NULL;
    }

    if (!lab_all_finite(A, (size_t)rows * columns, columns, __func__)) {
        QR_free(QR_decomposition);
        return NULL;
    }

    /* Same in-place Modified Gram-Schmidt as QR_decomposition: Q starts as a copy of A,
       and QR->A is left untouched. */
    double *Q = QR_decomposition->Q;
    memcpy(Q, QR_decomposition->A, (size_t)rows * columns * sizeof(double));

    for (int k = 0; k < columns; k++) {

	double s = 0.0;

#pragma omp parallel for reduction(+:s) schedule(static)
        for (int j = 0; j < rows; j++) {
	    double val = Q[j * columns + k];
            s += val * val;
        }
	
	if (s < LAB_EPSILON) {
            fprintf(stderr, "Error: Singular column detected at column %d during QR decomposition.\n", k);
            QR_free(QR_decomposition);
            return NULL;
        }
	
        QR_decomposition->R[k * columns + k] = sqrt(s);

	/* R[k][k] >= sqrt(LAB_EPSILON) here, so the division is safe. */
#pragma omp parallel for schedule(static)
        for (int j = 0; j < rows; j++) {
            Q[j * columns + k] = Q[j * columns + k] / QR_decomposition->R[k * columns + k];
	}

	/* Once Q[:, k] is known, the columns i > k are updated independently: the
	   threads share out the columns (one parallel region per k), and each thread
	   runs over the rows of its columns sequentially. */
#pragma omp parallel for schedule(static)
        for (int i = k + 1; i < columns; i++) {
	    double dot = 0.0;
            for (int j = 0; j < rows; j++) {
                dot += Q[j * columns + i] * Q[j * columns + k];
            }
	    QR_decomposition->R[k * columns + i] = dot;
	    for (int j = 0; j < rows; j++) {
                Q[j * columns + i] -= dot * Q[j * columns + k];
            }
        }
	
    }

    return QR_decomposition;
}

/**
 * @brief Frees all memory associated with a QR decomposition structure.
 *
 * This function releases the memory allocated for the matrices Q, R, and A,
 * as well as the QR structure itself.
 *
 * @param QR_decomposition Pointer to the QR structure to free.
 */

void QR_free(QR *QR_decomposition) {

    if (!QR_decomposition) return;

    free(QR_decomposition->A);
    free(QR_decomposition->Q);
    free(QR_decomposition->R);

    free(QR_decomposition);

}
