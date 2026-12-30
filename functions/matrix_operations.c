#include "lab_internal.h"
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

double *matrices_addition(const double *A, const double *B, int rows, int columns) {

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
	    matrix[(size_t)i * columns + j] = A[(size_t)i * columns + j] + B[(size_t)i * columns + j];

    return matrix;

}

/**
 * @brief Subtracts matrix B from matrix A (A - B), both of the same size (rows x columns).
 *
 * This function computes the element-wise difference A - B of two matrices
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

double *matrices_subtraction(const double *A, const double *B, int rows, int columns) {

    if (rows <= 0 || columns <= 0) {
        fprintf(stderr, "Error: Invalid dimensions for matrix subtraction (rows=%d, columns=%d). Both must be strictly positive.\n", rows, columns);
        return NULL;
    }

    if (!A || !B) {
        fprintf(stderr, "Error: Null pointer detected for input matrices in matrices_subtraction.\n");
        return NULL;
    }

    double *matrix = malloc((size_t)rows * columns * sizeof(double));

    if (!matrix) {
        fprintf(stderr, "Error: Memory allocation failed for result matrix in matrices_subtraction.\n");
        return NULL;
    }

    for (int i = 0; i < rows; i++)
	for (int j = 0; j < columns; j++)
	    matrix[(size_t)i * columns + j] = A[(size_t)i * columns + j] - B[(size_t)i * columns + j];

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

double *matrix_scalar_multiplication(const double *A, int rows, int columns, double scalar) {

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
	    matrix[(size_t)i * columns + j] = scalar * A[(size_t)i * columns + j];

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

double *matrix_transpose(const double *A, int rows, int columns) {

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
	    matrix[(size_t)i * rows + j] = A[(size_t)j * columns + i];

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

double matrix_trace(const double *A, int dimension) {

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
        trace += A[(size_t)i * dimension + i];
	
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
 * @return The 1-norm of the matrix on success (NaN if A has a NaN entry), or -1.0 on failure
 *         due to invalid dimensions or null pointers.
 */

double matrix_norm(const double *A, int rows, int columns) {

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
	    sum += fabs(A[(size_t)i * columns + j]);
	}
	/* sum > max is false for a NaN: without isnan, its column would be ignored. */
	if (sum > max || isnan(sum)) max = sum;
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
 * @return The Frobenius norm of the matrix on success (NaN if A has a NaN entry), or -1.0 on
 *         failure due to invalid dimensions or null pointers.
 */

double frobenius_norm(const double *A, int rows, int columns) {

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
	    frobenius += pow(A[(size_t)i * columns + j], 2.0);
    
    return sqrt(frobenius);
    
}

/**
 * @brief Computes the determinant of a square matrix A using LU decomposition.
 *
 * This function calculates the determinant by performing LU decomposition (P * A = L * U)
 * and multiplying the diagonal elements of U (the diagonal of L is all ones) by the
 * sign of the permutation P. The product cannot overflow or underflow on the way: only the
 * determinant itself can be out of the range of a double, which is common for large
 * matrices (0.1 * I has a determinant of 1e-400 in dimension 400). It is then +-INFINITY
 * if it is too large, and 0.0 if it is too small. So 0.0 does not prove that a large
 * matrix is singular: use matrix_rank or matrix_condition_number for that.
 *
 * @param A Pointer to the input square matrix (size: rows x rows).
 * @param rows Number of rows in the square matrix (must equal columns and be positive).
 * @param columns Number of columns in the square matrix (must equal rows and be positive).
 *
 * @return The determinant of the matrix on success (+-INFINITY or 0.0 if it is out of the range
 *         of a double), 0.0 for a singular matrix (LU_decomposition sets a pivot to exactly 0
 *         when it is at most LAB_EPSILON times the largest |A[i][j]|),
 *         or NAN on failure due to invalid dimensions, null pointers, or LU decomposition failure
 *         (e.g. a NaN or infinite entry). Test with isnan().
 */

double matrix_determinant(const double *A, int rows, int columns) {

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

    /* The determinant is kept as mantissa * 2^exponent: the direct product of the pivots
       could overflow or underflow on the way even when the determinant is a normal number
       (100^200 * 0.01^200 = 1). frexp cuts a double into a mantissa in [0.5, 1) and a power
       of 2, without rounding. */
    double mantissa = LU_matrices->sign;
    long long exponent = 0;

    /* No threshold here: LU_decomposition has already set every negligible pivot
       (relative to the scale of A) to exactly 0. */
    for (int i = 0; i < rows; i++) {

        double pivot = LU_matrices->U[(size_t)i * columns + i];

        if (pivot == 0.0) {
            LU_free(LU_matrices);
            return 0.0;
        }

        int shift, shift_product;

        mantissa = frexp(mantissa * frexp(pivot, &shift), &shift_product);
        exponent += (long long)shift + shift_product;

    }

    LU_free(LU_matrices);

    /* ldexp takes an int. Beyond +-2000 the result is infinite or zero anyway. */
    if (exponent > 2000) exponent = 2000;
    if (exponent < -2000) exponent = -2000;

    return ldexp(mantissa, (int)exponent);

}

/**
 * @brief Checks if a square matrix H has converged based on a given tolerance.
 *
 * This function verifies whether all elements below the main diagonal are at most
 * tol in absolute value. It assumes H is a square matrix. Unlike the rest of the
 * library, tol is absolute here: scale it by the size of the entries of H if needed.
 * A NaN below the diagonal counts as not converged.
 * (matrix_eigenvalues does not use this function.)
 *
 * @param H Pointer to the square matrix (size: n x n).
 * @param n Dimension of the square matrix (must be positive).
 * @param tol Absolute tolerance for the convergence check (must be positive).
 *
 * @return 1 if converged, 0 if not converged, or -1 on failure due to invalid dimensions,
 *         null pointers, or an invalid tolerance (zero, negative or NaN).
 */

int has_converged(const double *H, int n, double tol) {

    if (n <= 0) {
        fprintf(stderr, "Error: Invalid dimension (%d). Must be strictly positive.\n", n);
        return -1; 
    }

    if (!(tol > 0)) {           /* written this way to refuse a NaN too */
        fprintf(stderr, "Error: Invalid tolerance in has_converged. Must be strictly positive.\n");
        return -1; 
    }

    if (!H) {
        fprintf(stderr, "Error: Null pointer detected for input matrix in has_converged.\n");
        return -1; 
    }

    // Suppose that we only use square matrix

    for (int i = 1; i < n; i++) {
        for (int j = 0; j < i; j++) {
            if (!(fabs(H[(size_t)i * n + j]) <= tol)) {      /* true for a NaN too */
                return 0;
            }
        }
    }
    
    return 1;
		 
}

/*
 * Reduces H (n x n, row-major) to upper Hessenberg form by a similarity
 * transform, which keeps the eigenvalues: H <- Q^T H Q with Q orthogonal, and
 * afterwards H[i][j] = 0 for every i > j + 1 (only one diagonal below the main
 * one is nonzero; a symmetric matrix becomes tridiagonal).
 *
 * Step k (k = 0 .. n-3) builds the Householder reflection (see lab_internal.h)
 * that zeroes column k below the subdiagonal, i.e. rows k+2 .. n-1, from the
 * vector H[k+1 .. n-1][k]. It is applied from the left (rows k+1 .. n-1) and
 * from the right (columns k+1 .. n-1): the right product leaves columns 0 .. k
 * alone, so the zeros already made are kept.
 *
 * Done once, in O(n^3). It is what makes each QR step O(n^2) instead of O(n^3):
 * a QR step maps a Hessenberg matrix to a Hessenberg matrix (see shifted_QR_step).
 * v needs n values, w needs n values.
 */

static void hessenberg_reduction(double *H, int n, double *v, double *w) {

    for (int k = 0; k < n - 2; k++) {

        int length = n - k - 1;                     /* rows k+1 .. n-1 */

        for (int i = 0; i < length; i++)
            v[i] = H[(size_t)(k + 1 + i) * n + k];

        lab_householder_vector(v, length);       /* v = 0 if the column is already zero */
        lab_reflect_rows(H, n, k + 1, n, k, n, v, w, 0);
        lab_reflect_columns(H, n, 0, n, k + 1, n, v, 0);

        /* What the reflection made zero up to rounding is set to exactly zero. */
        for (int i = k + 2; i < n; i++)
            H[(size_t)i * n + k] = 0.0;

    }

}

/*
 * One shifted QR step on the leading k x k block B of H (row stride n), where B
 * is upper Hessenberg:
 *     B - mu I = Q R,  then  B <- R Q + mu I.
 * Since R Q = Q^T (B - mu I) Q, the new B equals Q^T B Q: same eigenvalues.
 *
 * Because B is Hessenberg, column j has a single entry below the diagonal,
 * B[j+1][j]. Reflection j therefore only mixes rows j and j+1 (a vector of 2
 * values), so each reflection costs O(k) and the whole step O(k^2):
 *   - from the left, it changes rows j, j+1 in columns j .. k-1 (columns < j
 *     are already zero there);
 *   - from the right, it changes columns j, j+1 in rows 0 .. j+1 (the rows
 *     below are zero in those columns, R being upper triangular).
 * The result R Q is again upper Hessenberg. These are the same Householder
 * reflections as in QR_decomposition (see lab_internal.h): they keep Q
 * orthogonal even when B - mu I is singular, which is exactly what happens
 * when mu is an eigenvalue.
 * V needs 2 (k - 1) values (the k - 1 vectors of length 2), w needs k values.
 */

static void shifted_QR_step(double *H, int n, int k, double mu, double *V, double *w) {

    for (int i = 0; i < k; i++)
        H[(size_t)i * n + i] -= mu;

    /* B <- H_{k-2} ... H_0 B = R: reflection j zeroes B[j+1][j]. */
    for (int j = 0; j < k - 1; j++) {

        double *v = V + 2 * j;

        v[0] = H[(size_t)j * n + j];
        v[1] = H[(size_t)(j + 1) * n + j];

        lab_householder_vector(v, 2);
        lab_reflect_rows(H, n, j, j + 2, j, k, v, w, 0);
        H[(size_t)(j + 1) * n + j] = 0.0;                   /* zero up to rounding: made exact */

    }

    /* B <- R H_0 ... H_{k-2} = R Q: the same reflections, from the right. */
    for (int j = 0; j < k - 1; j++) {
        int last_row = (j + 2 < k) ? j + 2 : k;     /* rows 0 .. j+1 */
        lab_reflect_columns(H, n, 0, last_row, j, j + 2, V + 2 * j, 0);
    }

    for (int i = 0; i < k; i++)
        H[(size_t)i * n + i] += mu;

}

/*
 * Wilkinson shift: the eigenvalue of the trailing 2 x 2 block of the leading
 * (m + 1) x (m + 1) block of H that is closer to H[m][m]. If that 2 x 2 block has
 * complex eigenvalues, falls back to H[m][m].
 */

static double wilkinson_shift(const double *H, int n, int m) {

    double a = H[(size_t)(m - 1) * n + (m - 1)], b = H[(size_t)(m - 1) * n + m];
    double c = H[(size_t)m * n + (m - 1)], d = H[(size_t)m * n + m];
    double half = (a - d) / 2.0;
    double discriminant = half * half + b * c;

    if (discriminant < 0.0)
        return d;

    /* d + half - sign(half) * sqrt(discriminant), written without cancellation. */
    double denominator = half + (half >= 0.0 ? sqrt(discriminant) : -sqrt(discriminant));

    return denominator == 0.0 ? d : d - b * c / denominator;

}

/**
 * @brief Computes the eigenvalues of a square matrix with the shifted QR algorithm.
 *
 * The matrix is copied and first reduced to upper Hessenberg form (zeros below the
 * first subdiagonal; tridiagonal if A is symmetric) by Householder reflections,
 * once, in O(n^3). It is then repeatedly replaced by Q^T H Q (one QR step with a
 * Wilkinson shift), which keeps its eigenvalues and its Hessenberg form, so each
 * step costs O(n^2) and the whole computation O(n^3).
 * Each time every entry left of the diagonal in the last active row is at most
 * tol times the largest |A[i][j]| in absolute value, that diagonal entry is an
 * eigenvalue and the row is set aside (deflation). The tolerance is relative, so
 * multiplying A by any nonzero factor multiplies the eigenvalues by that factor
 * and nothing else (an absolute tolerance returned the diagonal of a matrix whose
 * entries were all below tol). Singular matrices and eigenvalues of opposite signs (e.g. 1
 * and -1) are handled.
 *
 * Only real eigenvalues can be found: a matrix with complex eigenvalues (e.g. a
 * rotation) does not converge and gives NULL. The same can happen to a non-symmetric
 * matrix whose eigenvalues are real but repeated: rounding errors can turn a repeated
 * eigenvalue into a pair of complex ones with a tiny imaginary part. When it succeeds,
 * repeated eigenvalues are also less accurate (about 1e-5 instead of 1e-10 in our trials).
 * Symmetric matrices do not have this problem. The eigenvalues are returned in the order
 * they appear on the diagonal, not sorted.
 *
 * The eigenvectors are not computed: for a symmetric matrix, see
 * SymmetricEigen_decomposition.
 *
 * @param A Pointer to the input square matrix (size: rows x columns).
 * @param rows Number of rows in the input matrix (must be positive and equal to columns).
 * @param columns Number of columns in the input matrix (must be positive and equal to rows).
 * @param max_iter Maximum total number of QR steps (must not be negative).
 * @param tol Relative tolerance: an entry left of the diagonal counts as zero when its absolute value
 *            is at most tol times the largest |A[i][j]| (must be positive, e.g. 1e-12).
 *
 * @return Pointer to an array of rows eigenvalues on success, or NULL on failure due to invalid dimensions,
 *         a non-square matrix, a negative max_iter, a non-positive tol, null pointers, a NaN or infinite entry,
 *         memory allocation errors, or no convergence within max_iter steps (complex eigenvalues, for instance).
 */

double *matrix_eigenvalues(const double *A, int rows, int columns, int max_iter, double tol) {

    if (rows <= 0 || columns <= 0) {
        fprintf(stderr, "Error: Invalid dimensions for eigenvalue computation (rows=%d, columns=%d). Both must be strictly positive.\n", rows, columns);
        return NULL;
    }

    if (rows != columns) {
        fprintf(stderr, "Error: Matrix must be square for eigenvalue computation (rows=%d, columns=%d).\n", rows, columns);
        return NULL;
    }

    if (max_iter < 0) {
        fprintf(stderr, "Error: Invalid maximum number of iterations (%d) in matrix_eigenvalues. Must not be negative.\n", max_iter);
        return NULL;
    }

    if (!(tol > 0.0)) {
        fprintf(stderr, "Error: Invalid tolerance (%g) in matrix_eigenvalues. Must be strictly positive.\n", tol);
        return NULL;
    }

    if (!A) {
        fprintf(stderr, "Error: Null pointer detected for input matrix in matrix_eigenvalues.\n");
        return NULL;
    }

    int n = rows;
    size_t size = (size_t)n * n;

    if (!lab_all_finite(A, size, n, __func__))
        return NULL;

    double *H = malloc(size * sizeof(double));
    double *V = malloc(2 * (size_t)n * sizeof(double));   /* reflection vectors */
    double *w = malloc(n * sizeof(double));
    double *eigenvalues = malloc(n * sizeof(double));

    if (!H || !V || !w || !eigenvalues) {
        fprintf(stderr, "Error: Memory allocation failed in matrix_eigenvalues.\n");
        free(H);
        free(V);
        free(w);
        free(eigenvalues);
        return NULL;
    }

    memcpy(H, A, size * sizeof(double));

    /* Once, O(n^3): H becomes upper Hessenberg, with the same eigenvalues as A. */
    hessenberg_reduction(H, n, V, w);

    /* tol is relative to the scale of A (see lab_max_abs in lab_internal.h). For an
       all-zero matrix the threshold is 0 and every row deflates at once ("<="). */
    double deflation_threshold = tol * lab_max_abs(A, size);

    int iter = 0, since_deflation = 0;
    int m = n - 1;                  /* last row of the active block H[0..m][0..m] */

    while (m > 0) {

        /* H is Hessenberg: the only entry left of the diagonal in row m is H[m][m-1]. */
        double largest = fabs(H[(size_t)m * n + (m - 1)]);

        if (largest <= deflation_threshold) {
            m--;                    /* H[m][m] is an eigenvalue */
            since_deflation = 0;
            continue;
        }

        if (iter >= max_iter) {
            fprintf(stderr, "Error: No convergence after %d iteration(s) in matrix_eigenvalues (complex eigenvalues?).\n", max_iter);
            free(H);
            free(V);
            free(w);
            free(eigenvalues);
            return NULL;
        }

        /* Every 10 steps without deflation, an exceptional shift breaks a possible cycle. */
        double mu = (since_deflation > 0 && since_deflation % 10 == 0)
            ? H[(size_t)m * n + m] + 0.75 * largest
            : wilkinson_shift(H, n, m);

        shifted_QR_step(H, n, m + 1, mu, V, w);
        iter++;
        since_deflation++;

    }

    for (int i = 0; i < n; i++)
        eigenvalues[i] = H[(size_t)i * n + i];

    free(H);
    free(V);
    free(w);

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
 *         null pointers, singular matrix detection (a diagonal entry at most LAB_EPSILON times
 *         the largest absolute value of the matrix), or memory allocation errors.
 */

double *forward_substitution(const double *L, int d, const double *b) {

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

    /* A diagonal entry counts as zero when it is at most LAB_EPSILON times the
       largest |L[i][j]| (relative test, see lab_max_abs in lab_internal.h). */
    double zero_threshold = LAB_EPSILON * lab_max_abs(L, (size_t)d * d);

    for (int i = 0; i < d; i++) {
	if (fabs(L[(size_t)i * d + i]) <= zero_threshold) {
            fprintf(stderr, "Error: Singular matrix detected in forward_substitution at row %d.\n", i);
            free(c);
            return NULL;
        }
	c[i] = b[i];
	for (int j = 0; j < i; j++) {
	    c[i] = c[i] - L[(size_t)i * d + j] * c[j];
	}
	c[i] = c[i] / L[(size_t)i * d + i];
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
 *         null pointers, singular matrix detection (a diagonal entry at most LAB_EPSILON times
 *         the largest absolute value of the matrix), or memory allocation errors.
 */

double *backward_substitution(const double *U, int d, const double *c) {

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

    /* A diagonal entry counts as zero when it is at most LAB_EPSILON times the
       largest |U[i][j]| (relative test, see lab_max_abs in lab_internal.h). */
    double zero_threshold = LAB_EPSILON * lab_max_abs(U, (size_t)d * d);

    for (int i = d - 1; i >= 0; i--) {
	if (fabs(U[(size_t)i * d + i]) <= zero_threshold) { 
            fprintf(stderr, "Error: Singular matrix detected in backward_substitution at row %d.\n", i);
            free(x);
            return NULL;
        }
	x[i] = c[i];
	for (int j = i + 1; j < d; j++) {
	    x[i] = x[i] - U[(size_t)i * d + j] * x[j];
	}
	x[i] = x[i] / U[(size_t)i * d + i];
    }

    return x;
    
}

/**
 * @brief Solves a linear system Ax = b using LU decomposition.
 *
 * This function computes the solution vector x for a square matrix A and right-hand side vector b
 * by performing LU decomposition (P * A = L * U) and solving Ly = Pb followed by Ux = y.
 * The decomposition is not kept: to solve several systems with the same A, call
 * LU_decomposition once, then LU_solve for each b.
 *
 * @param A Pointer to the square matrix A (size: d x d).
 * @param b Pointer to the right-hand side vector b (size: d).
 * @param d Dimension of the square matrix A and vector b (must be positive).
 *
 * @return Pointer to the solution vector x on success, or NULL on failure due to invalid dimensions,
 *         null pointers, a NaN or infinite entry in A or b, LU decomposition failure, a singular
 *         matrix (see LU_solve for a rare false alarm), a result too large for a double, or
 *         memory allocation errors.
 */

double *solve_LU_system(const double *A, const double *b, int d) {

    if (d <= 0) {
        fprintf(stderr, "Error: Invalid dimension (%d). Must be strictly positive.\n", d);
        return NULL;
    }

    if (!A || !b) {
        fprintf(stderr, "Error: Null pointer detected in solve_LU_system.\n");
        return NULL;
    }

    if (!lab_finite_b(b, d, __func__))
        return NULL;

    LU *LU_matrix = LU_decomposition(A, d, d);

    if (!LU_matrix) {
        fprintf(stderr, "Error: LU decomposition failed in solve_LU_system.\n");
        return NULL;
    }

    double *x = LU_solve(LU_matrix, b);

    if (!x)
        fprintf(stderr, "Error: LU_solve failed in solve_LU_system.\n");

    LU_free(LU_matrix);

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
 *         null pointers, LU decomposition failure, a singular matrix (see LU_solve for a rare
 *         false alarm), a result too large for a double, or memory allocation errors.
 */

double *matrix_inverse(const double *A, int d) {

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
	    b_i[j] = I[(size_t)LU_matrix->P[j] * d + i];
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
	    C[(size_t)j * d + i] = c_i[j];
	}
	
	free(c_i);
	
    }

    for (int i = 0; i < d; i++) {

	for (int j = 0; j < d; j++) {
	    b_i[j] = C[(size_t)j * d + i];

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
	    inverse[(size_t)j * d + i] = x_i[j];
	}

	free(x_i);

    }

    free(I);
    free(C);
    free(b_i);

    LU_free(LU_matrix);

    if (!lab_no_overflow(inverse, (size_t)d * d, __func__)) {
        free(inverse);
        return NULL;
    }

    return inverse;
    
}
