#include "LinearAlgebraBasics.h"
#include <string.h>

// ASSERTION : THE USER WILL ALWAYS GIVE MATRICES OF THE RIGHT SIZE AS INPUT

/**
 * @brief Adds two matrices A and B of the same size (rows x columns).
 *
 * This function computes the element-wise sum of two matrices A and B
 * and stores the result in a new matrix.
 *
 * @param A Pointer to the first input matrix (size: rows x columns).
 * @param B Pointer to the second input matrix (size: rows x columns).
 * @param rows Number of rows in the matrices (must be positive).
 * @param columns Number of columns in the matrices (must be positive).
 *
 * @return Pointer to the resulting matrix on success, or NULL on failure due to invalid dimensions,
 *         null pointers, or memory allocation errors.
 */

double *matrices_addition(double *A, double *B, int rows, int columns) {

    if (rows <= 0 || columns <= 0) {
        fprintf(stderr, "Error: Invalid dimensions for matrix addition (rows=%d, columns=%d). Both must be strictly positive.\n", rows, columns);
        return NULL;
    }

    if (!A || !B) {
        fprintf(stderr, "Error: Null pointer detected for input matrices in matrices_addition.\n");
        return NULL;
    }

    double *matrix = malloc((size_t)rows * columns * sizeof(double));

    if (!matrix) {
        fprintf(stderr, "Error: Memory allocation failed for result matrix in matrices_addition.\n");
        return NULL;
    }

    for (int i = 0; i < rows; i++)
	for (int j = 0; j < columns; j++)
	    matrix[i * columns + j] = A[i * columns + j] + B[i * columns + j];

    return matrix;

}

/**
 * @brief Multiplies a matrix A by a scalar value.
 *
 * This function multiplies each element of a matrix A by a given scalar value
 * and stores the result in a new matrix.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the matrix (must be positive).
 * @param columns Number of columns in the matrix (must be positive).
 * @param scalar Scalar value to multiply each element by.
 *
 * @return Pointer to the resulting matrix on success, or NULL on failure due to invalid dimensions,
 *         null pointers, or memory allocation errors.
 */

double *matrix_scalar_multiplication(double *A, int rows, int columns, double scalar) {

    if (rows <= 0 || columns <= 0) {
        fprintf(stderr, "Error: Invalid dimensions for scalar multiplication (rows=%d, columns=%d). Both must be strictly positive.\n", rows, columns);
        return NULL;
    }

    if (!A) {
        fprintf(stderr, "Error: Null pointer detected for input matrix in matrix_scalar_multiplication.\n");
        return NULL;
    }

    double *matrix = malloc((size_t)rows * columns * sizeof(double));

    if (!matrix) {
        fprintf(stderr, "Error: Memory allocation failed for result matrix in matrix_scalar_multiplication.\n");
        return NULL;
    }
    
    for (int i = 0; i < rows; i++)
	for (int j = 0; j < columns; j++)
	    matrix[i * columns + j] = scalar * A[i * columns + j];

    return matrix;
	       
}

/**
 * @brief Computes the transpose of a given matrix A.
 *
 * This function creates a new matrix that is the transpose of the input matrix A.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the input matrix (must be positive).
 * @param columns Number of columns in the input matrix (must be positive).
 *
 * @return Pointer to the transposed matrix on success, or NULL on failure due to invalid dimensions,
 *         null pointers, or memory allocation errors.
 */

double *matrix_transpose(double *A, int rows, int columns) {

    if (rows <= 0 || columns <= 0) {
        fprintf(stderr, "Error: Invalid dimensions for transpose (rows=%d, columns=%d). Both must be strictly positive.\n", rows, columns);
        return NULL;
    }

    if (!A) {
        fprintf(stderr, "Error: Null pointer detected for input matrix in matrix_transpose.\n");
        return NULL;
    }

    double *matrix = malloc((size_t)rows * columns * sizeof(double));

    if (!matrix) {
        fprintf(stderr, "Error: Memory allocation failed for transposed matrix.\n");
        return NULL;
    }
    
    for (int i = 0; i < columns; i++)
	for (int j = 0; j < rows; j++)
	    matrix[i * rows + j] = A[j * columns + i];

    return matrix;

}

/**
 * @brief Computes the trace of a square matrix A.
 *
 * The trace is defined as the sum of the diagonal elements of a square matrix.
 *
 * @param A Pointer to the input square matrix (size: dimension x dimension).
 * @param dimension Dimension of the square matrix (must be positive).
 *
 * @return The trace of the matrix on success, or NAN on failure due to invalid dimensions
 *         or null pointers (test with isnan(): -1.0 is a valid trace).
 */

double matrix_trace(double *A, int dimension) {

    if (dimension <= 0) {
        fprintf(stderr, "Error: Invalid dimension (%d). Must be strictly positive.\n", dimension);
        return NAN;
    }

    if (!A) {
        fprintf(stderr, "Error: Null pointer detected for input square matrix in matrix_trace.\n");
        return NAN;
    }

    double trace = 0.0;

    for (int i = 0; i < dimension; i++) 
        trace += A[i * dimension + i];
	
    return trace;
    
}

/**
 * @brief Computes the 1-norm of a given matrix A.
 *
 * The 1-norm is defined as the maximum absolute column sum of a matrix.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the input matrix (must be positive).
 * @param columns Number of columns in the input matrix (must be positive).
 *
 * @return The 1-norm of the matrix on success, or -1.0 on failure due to invalid dimensions
 *         or null pointers.
 */

double matrix_norm(double *A, int rows, int columns) {

    // 1-NORM

    if (rows <= 0 || columns <= 0) {
        fprintf(stderr, "Error: Invalid dimensions for matrix norm computation (rows=%d, columns=%d). Both must be strictly positive.\n", rows, columns);
        return -1.0; 
    }

    if (!A) {
        fprintf(stderr, "Error: Null pointer detected for input matrix in matrix_norm.\n");
        return -1.0;
    }

    double max = 0.0;

    for (int j = 0; j < columns; j++) {
	double sum = 0.0;
	for (int i = 0; i < rows; i++) {
	    sum += fabs(A[i * columns + j]);
	}
	if (sum > max) max = sum;
    }

    return max;
    
}

/**
 * @brief Computes the Frobenius norm of a given matrix A.
 *
 * The Frobenius norm is defined as the square root of the sum of squares
 * of all elements in a matrix.
 *
 * @param A Pointer to the input matrix (size: rows x columns).
 * @param rows Number of rows in the input matrix (must be positive).
 * @param columns Number of columns in the input matrix (must be positive).
 *
 * @return The Frobenius norm of the matrix on success, or -1.0 on failure due to invalid dimensions
 *         or null pointers.
 */

double frobenius_norm(double *A, int rows, int columns) {

    if (rows <= 0 || columns <= 0) {
        fprintf(stderr, "Error: Invalid dimensions for Frobenius norm computation (rows=%d, columns=%d). Both must be strictly positive.\n", rows, columns);
        return -1.0;
    }

    if (!A) {
        fprintf(stderr, "Error: Null pointer detected for input matrix in Frobenius norm computation.\n");
        return -1.0; 
    }

    double frobenius = 0.0;

    for (int i = 0; i < rows; i++)
	for (int j = 0; j < columns; j++)
	    frobenius += pow(A[i * columns + j], 2.0);
    
    return sqrt(frobenius);
    
}

/**
 * @brief Computes the determinant of a square matrix A using LU decomposition.
 *
 * This function calculates the determinant by performing LU decomposition (P * A = L * U)
 * and multiplying the diagonal elements of U (the diagonal of L is all ones) by the
 * sign of the permutation P.
 *
 * @param A Pointer to the input square matrix (size: rows x rows).
 * @param rows Number of rows in the square matrix (must equal columns and be positive).
 * @param columns Number of columns in the square matrix (must equal rows and be positive).
 *
 * @return The determinant of the matrix on success, 0.0 if a diagonal entry of U is below
 *         LAB_EPSILON (singular matrix), or NAN on failure due to invalid dimensions, null pointers,
 *         or LU decomposition failure (e.g. a NaN or infinite entry). Test with isnan().
 */

double matrix_determinant(double *A, int rows, int columns) {

    if (rows <= 0 || columns <= 0 || rows != columns) {
        fprintf(stderr, "Error: Invalid dimensions for determinant computation (rows=%d, columns=%d). Must be a square matrix.\n", rows, columns);
        return NAN;
    }

    if (!A) {
        fprintf(stderr, "Error: Null pointer detected for input square matrix in determinant computation.\n");
        return NAN;
    }
    
    LU *LU_matrices = LU_decomposition(A, rows, columns);

    if (!LU_matrices) {
        fprintf(stderr, "Error: LU decomposition failed during determinant computation.\n");
        return NAN;
    }

    double determinant = LU_matrices->sign;
    
    for (int i = 0; i < rows; i++) {

        double pivot = LU_matrices->U[i * columns + i];

        if (fabs(pivot) < LAB_EPSILON) {
            LU_free(LU_matrices);
            return 0.0;
        }

        determinant *= pivot;
	
    }
    
    LU_free(LU_matrices);
    
    return determinant;

}

/**
 * @brief Checks if a square matrix H has converged based on a given tolerance.
 *
 * This function verifies whether all elements below the main diagonal are smaller than
 * a specified tolerance value. It assumes H is a square matrix.
 *
 * @param H Pointer to the square matrix (size: n x n).
 * @param n Dimension of the square matrix (must be positive).
 * @param tol Tolerance for convergence check (must be positive).
 *
 * @return 1 if converged, 0 if not converged, or -1 on failure due to invalid dimensions,
 *         null pointers, or invalid tolerance values.
 */

int has_converged(double *H, int n, double tol) {

    if (n <= 0) {
        fprintf(stderr, "Error: Invalid dimension (%d). Must be strictly positive.\n", n);
        return -1; 
    }

    if (tol <= 0) {
        fprintf(stderr, "Error: Invalid tolerance (%f). Must be strictly positive.\n", tol);
        return -1; 
    }

    if (!H) {
        fprintf(stderr, "Error: Null pointer detected for input matrix in has_converged.\n");
        return -1; 
    }

    // Suppose that we only use square matrix

    for (int i = 1; i < n; i++) {
        for (int j = 0; j < i; j++) {
            if (fabs(H[i * n + j]) > tol) {
                return 0;
            }
        }
    }
    
    return 1;
		 
}

/**
 * @brief Computes eigenvalues of a square matrix using QR decomposition with iterative refinement.
 *
 * This function uses QR decomposition iteratively until convergence is achieved within
 * a specified tolerance or until reaching a maximum number of iterations. Eigenvalues are extracted from
 * diagonal elements after convergence.
 *
 * @param A Pointer to the input square matrix (size: rows x columns).
 * @param rows Number of rows in the input matrix (must be positive).
 * @param columns Number of columns in the input matrix (must be positive).
 * @param max_iter Maximum number of iterations for convergence.
 * @param tol Tolerance for convergence check (must be positive).
 *
 * @return Pointer to an array containing eigenvalues on success, or NULL on failure due to invalid dimensions,
           null pointers, memory allocation errors, or lack of convergence within max_iter iterations.
 */

double *matrix_eigenvalues(double *A, int rows, int columns, int max_iter, double tol) {

    // A (rows * columns) ||| Q (rows * rows) ||| R (rows * columns)
    // A (m * n) ||| Q (m * m) ||| R (m * n)
    // m > n with rank(A) = n

    if (rows <= 0 || columns <= 0) {
        fprintf(stderr, "Error: Invalid dimensions for eigenvalue computation (rows=%d, columns=%d). Both must be strictly positive.\n", rows, columns);
        return NULL;
    }

    if (tol <= 0) {
        fprintf(stderr, "Error: Invalid tolerance (%f). Must be strictly positive.\n", tol);
        return NULL;
    }

    if (!A) {
        fprintf(stderr, "Error: Null pointer detected for input matrix in matrix_eigenvalues.\n");
        return NULL;
    }

    if (rows != columns) {
        fprintf(stderr, "Error: Matrix must be square for eigenvalue computation.\n");
        return NULL;
    }
    
    double *H = malloc((size_t)rows * columns * sizeof(double));

    if (!H) {
        fprintf(stderr, "Error: Memory allocation failed for intermediate matrix H.\n");
        return NULL;
    }
    
    memcpy(H, A, (size_t)rows * columns * sizeof(double));

    int iter = 0;
    
    while (iter < max_iter && !has_converged(H, rows, tol)) {

	QR *QR_H = QR_decomposition(H, rows, columns);

	if (!QR_H) {
            fprintf(stderr, "Error: QR decomposition failed during eigenvalue computation.\n");
            free(H);
            return NULL;
        }

	for (int i = 0; i < rows; i++) {
            for (int j = 0; j < columns; j++) {
		double sum = 0.0;
                for (int k = 0; k < columns; k++) {
                    sum += QR_H->R[i * columns + k] * QR_H->Q[k * columns + j];
                }
	        H[i * columns + j] = sum;
            }
        }

	QR_free(QR_H);
	
	iter++;
	
    }

    if (has_converged(H, rows, tol) != 1) {
        fprintf(stderr, "Error: No convergence after %d iteration(s) in matrix_eigenvalues.\n", max_iter);
        free(H);
        return NULL;
    }
    
    double *eigenvalues = malloc(rows * sizeof(double));

    if (!eigenvalues) {
	fprintf(stderr, "Allocation failed for eigenvalues.\n");
	free(H);
	return NULL;
    }
    
    for (int i = 0; i < rows; i++) {
        eigenvalues[i] = H[i * rows + i];
    }
    
    fprintf(stderr, "Info: matrix_eigenvalues converged in %d iteration(s).\n", iter);

    free(H);
    
    return eigenvalues;
    
}

/**
 * @brief Solves a lower triangular system Lc = b using forward substitution.
 *
 * This function computes the solution vector c such that Lc = b for a lower triangular matrix L.
 *
 * @param L Pointer to the lower triangular matrix (size: d x d).
 * @param d Dimension of the square matrix L and vector b (must be positive).
 * @param b Pointer to the right-hand side vector b (size: d).
 *
 * @return Pointer to the solution vector c on success, or NULL on failure due to invalid dimensions,
 *         null pointers, singular matrix detection, or memory allocation errors.
 */

double *forward_substitution(double *L, int d, double *b) {

    if (d <= 0) {
        fprintf(stderr, "Error: Invalid dimension (%d). Must be strictly positive.\n", d);
        return NULL;
    }

    if (!L || !b) {
        fprintf(stderr, "Error: Null pointer detected in forward_substitution.\n");
        return NULL;
    }

    double *c = malloc(d * sizeof(double));

    if (!c) {
        fprintf(stderr, "Error: Memory allocation failed for solution vector in forward_substitution.\n");
        return NULL;
    }

    for (int i = 0; i < d; i++)
	c[i] = 0.0;

    for (int i = 0; i < d; i++) {
	if (fabs(L[i * d + i]) < LAB_EPSILON) { 
            fprintf(stderr, "Error: Singular matrix detected in forward_substitution at row %d.\n", i);
            free(c);
            return NULL;
        }
	c[i] = b[i];
	for (int j = 0; j < i; j++) {
	    c[i] = c[i] - L[i * d + j] * c[j];
	}
	c[i] = c[i] / L[i * d + i];
    }

    return c;

}

/**
 * @brief Solves an upper triangular system Ux = c using backward substitution.
 *
 * This function computes the solution vector x such that Ux = c for an upper triangular matrix U.
 *
 * @param U Pointer to the upper triangular matrix (size: d x d).
 * @param d Dimension of the square matrix U and vector c (must be positive).
 * @param c Pointer to the right-hand side vector c (size: d).
 *
 * @return Pointer to the solution vector x on success, or NULL on failure due to invalid dimensions,
 *         null pointers, singular matrix detection, or memory allocation errors.
 */

double *backward_substitution(double *U, int d, double *c) {

    if (d <= 0) {
        fprintf(stderr, "Error: Invalid dimension (%d). Must be strictly positive.\n", d);
        return NULL;
    }

    if (!U || !c) {
        fprintf(stderr, "Error: Null pointer detected in backward_substitution.\n");
        return NULL;
    }

    double *x = malloc(d * sizeof(double));

    if (!x) {
        fprintf(stderr, "Error: Memory allocation failed for solution vector in backward_substitution.\n");
        return NULL;
    }

    for (int i = 0; i < d; i++)
	x[i] = 0.0;

    for (int i = d - 1; i >= 0; i--) {
	if (fabs(U[i * d + i]) < LAB_EPSILON) { 
            fprintf(stderr, "Error: Singular matrix detected in backward_substitution at row %d.\n", i);
            free(x);
            return NULL;
        }
	x[i] = c[i];
	for (int j = i + 1; j < d; j++) {
	    x[i] = x[i] - U[i * d + j] * x[j];
	}
	x[i] = x[i] / U[i * d + i];
    }

    return x;
    
}

/**
 * @brief Solves a linear system Ax = b using LU decomposition.
 *
 * This function computes the solution vector x for a square matrix A and right-hand side vector b
 * by performing LU decomposition (P * A = L * U) and solving Ly = Pb followed by Ux = y.
 *
 * @param A Pointer to the square matrix A (size: d x d).
 * @param b Pointer to the right-hand side vector b (size: d).
 * @param d Dimension of the square matrix A and vector b (must be positive).
 *
 * @return Pointer to the solution vector x on success, or NULL on failure due to invalid dimensions,
 *         null pointers, LU decomposition failure, a singular matrix, or memory allocation errors.
 */

double *solve_LU_system(double *A, double *b, int d) {

    if (d <= 0) {
        fprintf(stderr, "Error: Invalid dimension (%d). Must be strictly positive.\n", d);
        return NULL;
    }

    if (!A || !b) {
        fprintf(stderr, "Error: Null pointer detected in solve_LU_system.\n");
        return NULL;
    }

    LU *LU_matrix = LU_decomposition(A, d, d);

    if (!LU_matrix) {
        fprintf(stderr, "Error: LU decomposition failed in solve_LU_system.\n");
        return NULL;
    }
    
    // Pb: the rows of b in the pivoting order
    double *Pb = malloc(d * sizeof(double));

    if (!Pb) {
        fprintf(stderr, "Error: Memory allocation failed in solve_LU_system.\n");
        LU_free(LU_matrix);
        return NULL;
    }

    for (int i = 0; i < d; i++)
        Pb[i] = b[LU_matrix->P[i]];

    // Ly = Pb
    double *y = forward_substitution(LU_matrix->L, d, Pb);

    free(Pb);

    if (!y) {
        fprintf(stderr, "Error: Forward substitution failed in solve_LU_system.\n");
        LU_free(LU_matrix);
        return NULL;
    }
    
    // Ux = y
    double *x = backward_substitution(LU_matrix->U, d, y);

    if (!x) {
        fprintf(stderr, "Error: Backward substitution failed in solve_LU_system.\n");
        free(y);
        LU_free(LU_matrix);
        return NULL;
    }

    LU_free(LU_matrix);
    
    free(y);
    
    return x;
    
}

/**
 * @brief Computes the inverse of a square matrix A using LU decomposition.
 *
 * This function calculates the inverse of a square matrix A by solving multiple systems
 * Ax_i = e_i, where e_i are columns of the identity matrix. The result is stored in a new matrix.
 *
 * @param A Pointer to the square matrix A (size: d x d).
 * @param d Dimension of the square matrix A (must be positive).
 *
 * @return Pointer to the inverse matrix on success, or NULL on failure due to invalid dimensions,
 *         null pointers, LU decomposition failure, a singular matrix, or memory allocation errors.
 */

double *matrix_inverse(double *A, int d) {

    if (d <= 0) {
        fprintf(stderr, "Error: Invalid dimension (%d). Must be strictly positive.\n", d);
        return NULL;
    }

    if (!A) {
        fprintf(stderr, "Error: Null pointer detected for input matrix in matrix_inverse.\n");
        return NULL;
    }

    double *I = generate_identity_matrix(d);

    if (!I) {
        fprintf(stderr, "Error: Failed to generate identity matrix in matrix_inverse.\n");
        return NULL;
    }

    LU *LU_matrix = LU_decomposition(A, d, d);

    if (!LU_matrix) {
        fprintf(stderr, "Error: LU decomposition failed in matrix_inverse.\n");
        free(I);
        return NULL;
    }

    double *C = malloc((size_t)d * d * sizeof(double));
    double *inverse = malloc((size_t)d * d * sizeof(double));
    double *b_i = malloc(d * sizeof(double));

    if (!C || !inverse || !b_i) {
        fprintf(stderr, "Error: Memory allocation failed for matrices in matrix_inverse.\n");
        free(I);
        free(C);
        free(inverse);
        free(b_i);
        LU_free(LU_matrix);
        return NULL;
    }

    double *c_i;
    double *x_i;
    
    for (int i = 0; i < d; i++) {

	// Column i of P * I: Ax_i = e_i becomes L(Ux_i) = Pe_i
	for (int j = 0; j < d; j++) {
	    b_i[j] = I[LU_matrix->P[j] * d + i];
	}
	
	c_i = forward_substitution(LU_matrix->L, d, b_i);

	if (!c_i) {
            fprintf(stderr, "Error: Forward substitution failed in matrix_inverse.\n");
            free(I);
            free(C);
            free(inverse);
            free(b_i);
            LU_free(LU_matrix);
            return NULL;

	}
	
	for (int j = 0; j < d; j++) {
	    C[j * d + i] = c_i[j];
	}
	
	free(c_i);
	
    }

    for (int i = 0; i < d; i++) {

	for (int j = 0; j < d; j++) {
	    b_i[j] = C[j * d + i];

	}

	x_i = backward_substitution(LU_matrix->U, d, b_i);

	if (!x_i) {
	    fprintf(stderr, "Error: Backward substitution failed in matrix_inverse.\n");
	    free(I);
	    free(C);
	    free(inverse);
	    free(b_i);
	    LU_free(LU_matrix);
	    return NULL;

	}
	for (int j = 0; j < d; j++) {
	    inverse[j * d + i] = x_i[j];
	}

	free(x_i);

    }

    free(I);
    free(C);
    free(b_i);

    LU_free(LU_matrix);
    
    return inverse;
    
}
