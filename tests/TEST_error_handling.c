#include "LinearAlgebraBasics.h"

/*
 * Checks how the library reports errors: NULL pointers, invalid sizes,
 * singular or non-symmetric matrices, NaN entries, results too large, no convergence.
 * Failed allocations are not tested.
 * Each check prints "ok" or "FAIL"; the exit code is the number of failures.
 * The library's own error messages (stderr) are part of the expected output.
 */

static int failures = 0;

static void check(int condition, const char *description) {
    printf("%s - %s\n", condition ? "ok  " : "FAIL", description);
    if (!condition) failures++;
}

int main(void) {

    /* Unbuffered stdout keeps the library's stderr messages next to the check that caused them. */
    setvbuf(stdout, NULL, _IONBF, 0);

    double A[] = {1.0, 2.0, 3.0, 4.0};
    double B[] = {5.0, 6.0, 7.0, 8.0};
    double singular[] = {1.0, 2.0, 2.0, 4.0};
    double with_nan[] = {1.0, NAN, 3.0, 4.0};
    double symmetric_nan[] = {4.0, NAN, NAN, 3.0};   /* LAB_NOT_EQUAL(NaN, NaN) is false: the symmetry test lets it through */
    double not_symmetric[] = {4.0, 2.0, 1.0, 3.0};
    double rotation[] = {0.0, -1.0, 1.0, 0.0};
    double b[] = {1.0, 2.0};

    printf("##################################### MATRIX OPERATIONS #####################################\n");

    check(matrices_addition(NULL, B, 2, 2) == NULL, "matrices_addition: NULL matrix -> NULL");
    check(matrices_addition(A, B, 0, 2) == NULL, "matrices_addition: zero rows -> NULL");
    check(matrices_subtraction(NULL, B, 2, 2) == NULL, "matrices_subtraction: NULL matrix -> NULL");
    check(matrices_subtraction(A, B, 2, 0) == NULL, "matrices_subtraction: zero columns -> NULL");
    check(matrix_scalar_multiplication(NULL, 2, 2, 1.0) == NULL, "matrix_scalar_multiplication: NULL matrix -> NULL");
    check(matrix_transpose(A, -1, 2) == NULL, "matrix_transpose: negative rows -> NULL");
    check(isnan(matrix_trace(NULL, 2)), "matrix_trace: NULL matrix -> NAN");
    check(isnan(matrix_trace(A, 0)), "matrix_trace: zero dimension -> NAN");
    check(matrix_norm(NULL, 2, 2) == -1.0, "matrix_norm: NULL matrix -> -1");
    check(frobenius_norm(A, 0, 2) == -1.0, "frobenius_norm: zero rows -> -1");
    check(isnan(matrix_norm(with_nan, 2, 2)), "matrix_norm: NaN entry in the last column -> NaN");
    double nan_first[] = {NAN, 1.0, 2.0, 3.0};
    check(isnan(matrix_norm(nan_first, 2, 2)), "matrix_norm: NaN entry in the first column -> NaN");
    check(isnan(frobenius_norm(with_nan, 2, 2)), "frobenius_norm: NaN entry -> NaN");
    check(isnan(matrix_determinant(A, 2, 3)), "matrix_determinant: non-square -> NAN");
    check(isnan(matrix_determinant(NULL, 2, 2)), "matrix_determinant: NULL matrix -> NAN");
    check(matrix_determinant(singular, 2, 2) == 0.0, "matrix_determinant: singular matrix -> 0");
    check(isnan(matrix_determinant(with_nan, 2, 2)), "matrix_determinant: NaN entry -> NAN");

    printf("##################################### CONVERGENCE AND EIGENVALUES #####################################\n");

    double upper[] = {1.0, 2.0, 0.0, 3.0};
    check(has_converged(NULL, 2, 1e-9) == -1, "has_converged: NULL matrix -> -1");
    check(has_converged(upper, 2, 0.0) == -1, "has_converged: zero tolerance -> -1");
    check(has_converged(upper, 2, NAN) == -1, "has_converged: NaN tolerance -> -1");
    double nan_below[] = {1.0, 2.0, NAN, 3.0};
    check(has_converged(nan_below, 2, 1e-9) == 0, "has_converged: NaN below the diagonal -> 0");
    check(has_converged(upper, 2, 1e-9) == 1, "has_converged: upper triangular -> 1");
    check(has_converged(A, 2, 1e-9) == 0, "has_converged: full matrix -> 0");
    check(matrix_eigenvalues(A, 2, 3, 100, 1e-9) == NULL, "matrix_eigenvalues: non-square -> NULL");
    check(matrix_eigenvalues(A, 2, 2, 100, 0.0) == NULL, "matrix_eigenvalues: zero tolerance -> NULL");
    check(matrix_eigenvalues(A, 2, 2, -1, 1e-9) == NULL, "matrix_eigenvalues: negative max_iter -> NULL");
    check(matrix_eigenvalues(with_nan, 2, 2, 100, 1e-9) == NULL, "matrix_eigenvalues: NaN entry -> NULL");
    check(matrix_eigenvalues(A, 2, 2, 0, 1e-9) == NULL, "matrix_eigenvalues: max_iter = 0 on a full matrix -> NULL");
    check(matrix_eigenvalues(rotation, 2, 2, 100, 1e-9) == NULL, "matrix_eigenvalues: complex eigenvalues, no convergence -> NULL");

    printf("##################################### SUBSTITUTIONS AND SOLVERS #####################################\n");

    double zero_diagonal[] = {0.0, 0.0, 1.0, 1.0};
    check(forward_substitution(zero_diagonal, 2, b) == NULL, "forward_substitution: zero on the diagonal -> NULL");
    check(forward_substitution(A, 0, b) == NULL, "forward_substitution: zero dimension -> NULL");
    check(backward_substitution(zero_diagonal, 2, b) == NULL, "backward_substitution: zero on the diagonal -> NULL");
    check(backward_substitution(A, 2, NULL) == NULL, "backward_substitution: NULL vector -> NULL");
    check(solve_LU_system(with_nan, b, 2) == NULL, "solve_LU_system: NaN entry -> NULL");
    double b_nan[] = {1.0, NAN};
    double b_infinite[] = {INFINITY, 1.0};
    check(solve_LU_system(A, b_nan, 2) == NULL, "solve_LU_system: NaN in the right-hand side -> NULL");
    check(solve_LU_system(A, b_infinite, 2) == NULL, "solve_LU_system: infinity in the right-hand side -> NULL");
    check(solve_LU_system(singular, b, 2) == NULL, "solve_LU_system: singular matrix -> NULL");
    check(matrix_inverse(singular, 2) == NULL, "matrix_inverse: singular matrix -> NULL");
    double tiny_entry[] = {1e-309};
    check(matrix_inverse(tiny_entry, 1) == NULL, "matrix_inverse: 1 / 1e-309 is too large for a double -> NULL");
    check(matrix_inverse(NULL, 2) == NULL, "matrix_inverse: NULL matrix -> NULL");

    printf("##################################### PRODUCTS AND VECTORS #####################################\n");

    double M23[] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    check(sequential_matrix_product(M23, 2, 3, A, 2, 2) == NULL, "sequential_matrix_product: size mismatch -> NULL");
    check(parallel_matrix_product(M23, 2, 3, A, 2, 2) == NULL, "parallel_matrix_product: size mismatch -> NULL");
    check(sequential_vector_matrix_product(M23, 2, 3, b, 2) == NULL, "sequential_vector_matrix_product: size mismatch -> NULL");
    check(parallel_vector_matrix_product(M23, 2, 3, b, 2) == NULL, "parallel_vector_matrix_product: size mismatch -> NULL");
    check(vectors_addition(A, B, 0) == NULL, "vectors_addition: zero dimension -> NULL");
    check(vectors_subtraction(A, B, 0) == NULL, "vectors_subtraction: zero dimension -> NULL");
    check(vectors_subtraction(A, NULL, 2) == NULL, "vectors_subtraction: NULL vector -> NULL");
    check(vector_scalar_multiplication(A, -1, 2.0) == NULL, "vector_scalar_multiplication: negative dimension -> NULL");
    check(vector_scalar_multiplication(NULL, 2, 2.0) == NULL, "vector_scalar_multiplication: NULL vector -> NULL");
    check(vectors_hadamard_product(NULL, B, 2) == NULL, "vectors_hadamard_product: NULL vector -> NULL");
    check(isnan(dot_product(NULL, B, 2)), "dot_product: NULL vector -> NAN");
    check(isnan(dot_product(A, B, 0)), "dot_product: zero dimension -> NAN");
    check(dot_product(A, B, 2) == 17.0, "dot_product: [1, 2] . [5, 6] = 17");
    check(vector_product(A, NULL) == NULL, "vector_product: NULL vector -> NULL");
    check(vector_norm(NULL, 2) == -1.0, "vector_norm: NULL vector -> -1");
    check(generate_matrix_double(0, 3) == NULL, "generate_matrix_double: zero rows -> NULL");
    check(generate_identity_matrix(-2) == NULL, "generate_identity_matrix: negative dimension -> NULL");

    printf("##################################### DECOMPOSITIONS #####################################\n");

    check(create_LU(M23, 2, 3) == NULL, "create_LU: non-square -> NULL");
    check(create_LU(NULL, 2, 2) == NULL, "create_LU: NULL matrix -> NULL");
    LU *LU_valid = create_LU(A, 2, 2);
    check(LU_valid && LU_valid->A[3] == A[3], "create_LU: valid matrix -> structure holding a copy of A");
    LU_free(LU_valid);
    check(LU_decomposition(with_nan, 2, 2) == NULL, "LU_decomposition: NaN entry -> NULL");
    check(LU_decomposition_parallel(with_nan, 2, 2) == NULL, "LU_decomposition_parallel: NaN entry -> NULL");

    check(create_QR(A, 0, 2) == NULL, "create_QR: zero rows -> NULL");
    QR *QR_valid = create_QR(A, 2, 2);
    check(QR_valid && QR_valid->A[3] == A[3], "create_QR: valid matrix -> structure holding a copy of A");
    QR_free(QR_valid);
    check(create_QR(M23, 2, 3) == NULL, "create_QR: rows < columns -> NULL");
    check(QR_decomposition(M23, 2, 3) == NULL, "QR_decomposition: rows < columns -> NULL");
    check(QR_decomposition_parallel(M23, 2, 3) == NULL, "QR_decomposition_parallel: rows < columns -> NULL");
    check(QR_decomposition(with_nan, 2, 2) == NULL, "QR_decomposition: NaN entry -> NULL");
    check(QR_decomposition_parallel(with_nan, 2, 2) == NULL, "QR_decomposition_parallel: NaN entry -> NULL");

    double not_positive_definite[] = {1.0, 2.0, 2.0, 1.0};
    check(create_Cholesky(NULL, 2) == NULL, "create_Cholesky: NULL matrix -> NULL");
    Cholesky *Cholesky_valid = create_Cholesky(A, 2);
    check(Cholesky_valid && Cholesky_valid->A[3] == A[3], "create_Cholesky: valid matrix -> structure holding a copy of A");
    Cholesky_free(Cholesky_valid);
    check(Cholesky_decomposition(not_symmetric, 2) == NULL, "Cholesky_decomposition: not symmetric -> NULL");
    check(Cholesky_decomposition(not_positive_definite, 2) == NULL, "Cholesky_decomposition: not positive definite -> NULL");
    check(Cholesky_decomposition(symmetric_nan, 2) == NULL, "Cholesky_decomposition: NaN entry (symmetric) -> NULL");

    check(create_LDLT(A, 0) == NULL, "create_LDLT: zero size -> NULL");
    LDLT *LDLT_valid = create_LDLT(A, 2);
    check(LDLT_valid && LDLT_valid->A[3] == A[3], "create_LDLT: valid matrix -> structure holding a copy of A");
    LDLT_free(LDLT_valid);
    check(LDLT_decomposition(not_symmetric, 2) == NULL, "LDLT_decomposition: not symmetric -> NULL");
    check(LDLT_decomposition(symmetric_nan, 2) == NULL, "LDLT_decomposition: NaN entry (symmetric) -> NULL");

    check(create_SVD(NULL, 2, 2) == NULL, "create_SVD: NULL matrix -> NULL");
    check(create_SVD(A, 2, 0) == NULL, "create_SVD: zero columns -> NULL");
    SVD *SVD_valid = create_SVD(A, 2, 2);
    check(SVD_valid && SVD_valid->A[3] == A[3], "create_SVD: valid matrix -> structure holding a copy of A");
    SVD_free(SVD_valid);
    check(SVD_decomposition(NULL, 2, 2) == NULL, "SVD_decomposition: NULL matrix -> NULL");
    check(SVD_decomposition_parallel(A, -1, 2) == NULL, "SVD_decomposition_parallel: negative rows -> NULL");
    check(SVD_decomposition(with_nan, 2, 2) == NULL, "SVD_decomposition: NaN entry -> NULL");
    check(SVD_decomposition_parallel(with_nan, 2, 2) == NULL, "SVD_decomposition_parallel: NaN entry -> NULL");
    double huge[] = {1.7e308, 1.7e308, 1.7e308, 1.7e308};
    check(SVD_decomposition(huge, 2, 2) == NULL, "SVD_decomposition: singular value too large for a double -> NULL");

    printf("##################################### RANK, CONDITION NUMBER, PSEUDO-INVERSE, LEAST SQUARES #####################################\n");

    check(matrix_rank(NULL, 2, 2) == -1, "matrix_rank: NULL matrix -> -1");
    check(matrix_rank(A, 0, 2) == -1, "matrix_rank: zero rows -> -1");
    check(matrix_rank(with_nan, 2, 2) == -1, "matrix_rank: NaN entry -> -1");
    check(matrix_condition_number(NULL, 2, 2) == -1.0, "matrix_condition_number: NULL matrix -> -1");
    check(matrix_condition_number(with_nan, 2, 2) == -1.0, "matrix_condition_number: NaN entry -> -1");
    check(matrix_pseudo_inverse(NULL, 2, 2) == NULL, "matrix_pseudo_inverse: NULL matrix -> NULL");
    check(matrix_pseudo_inverse(A, 2, -1) == NULL, "matrix_pseudo_inverse: negative columns -> NULL");
    check(matrix_pseudo_inverse(with_nan, 2, 2) == NULL, "matrix_pseudo_inverse: NaN entry -> NULL");
    double tiny[] = {1e-310};
    check(matrix_pseudo_inverse(tiny, 1, 1) == NULL, "matrix_pseudo_inverse: 1 / 1e-310 is too large for a double -> NULL");
    check(solve_least_squares(NULL, 2, 2, b) == NULL, "solve_least_squares: NULL matrix -> NULL");
    check(solve_least_squares(A, 2, 2, NULL) == NULL, "solve_least_squares: NULL right-hand side -> NULL");
    check(solve_least_squares(A, 2, 0, b) == NULL, "solve_least_squares: zero columns -> NULL");
    check(solve_least_squares(with_nan, 2, 2, b) == NULL, "solve_least_squares: NaN in the matrix -> NULL");
    check(solve_least_squares(A, 2, 2, b_nan) == NULL, "solve_least_squares: NaN in the right-hand side -> NULL");
    check(solve_least_squares(tiny, 1, 1, b) == NULL, "solve_least_squares: 1 / 1e-310 is too large for a double -> NULL");

    printf("##################################### EIGENVECTORS (SYMMETRIC MATRICES ONLY) #####################################\n");

    check(create_SymmetricEigen(NULL, 2) == NULL, "create_SymmetricEigen: NULL matrix -> NULL");
    check(create_SymmetricEigen(A, 0) == NULL, "create_SymmetricEigen: zero size -> NULL");
    SymmetricEigen *eigen_valid = create_SymmetricEigen(A, 2);
    check(eigen_valid && eigen_valid->A[3] == A[3], "create_SymmetricEigen: valid matrix -> structure holding a copy of A");
    SymmetricEigen_free(eigen_valid);
    check(SymmetricEigen_decomposition(NULL, 2) == NULL, "SymmetricEigen_decomposition: NULL matrix -> NULL");
    check(SymmetricEigen_decomposition(not_symmetric, 2) == NULL, "SymmetricEigen_decomposition: not symmetric -> NULL");
    check(SymmetricEigen_decomposition(symmetric_nan, 2) == NULL, "SymmetricEigen_decomposition: NaN entry (symmetric) -> NULL");
    check(SymmetricEigen_decomposition(huge, 2) == NULL, "SymmetricEigen_decomposition: eigenvalue too large for a double -> NULL");

    printf("##################################### SOLVING WITH A DECOMPOSITION ALREADY COMPUTED #####################################\n");

    double positive_definite[] = {4.0, 1.0, 1.0, 3.0};
    LU *lu = LU_decomposition(positive_definite, 2, 2), *lu_singular = LU_decomposition(singular, 2, 2);
    QR *qr = QR_decomposition(positive_definite, 2, 2), *qr_singular = QR_decomposition(singular, 2, 2);
    Cholesky *cholesky = Cholesky_decomposition(positive_definite, 2);
    LDLT *ldlt = LDLT_decomposition(positive_definite, 2), *ldlt_singular = LDLT_decomposition(singular, 2);
    double tiny_b[] = {1e-200}, huge_b[] = {1e200};
    LU *lu_tiny = LU_decomposition(tiny_b, 1, 1);
    QR *qr_tiny = QR_decomposition(tiny_b, 1, 1);
    Cholesky *cholesky_tiny = Cholesky_decomposition(tiny_b, 1);
    LDLT *ldlt_tiny = LDLT_decomposition(tiny_b, 1);

    check(LU_solve(NULL, b) == NULL, "LU_solve: NULL factors -> NULL");
    check(LU_solve(lu, NULL) == NULL, "LU_solve: NULL right-hand side -> NULL");
    check(LU_solve(lu, b_nan) == NULL, "LU_solve: NaN in the right-hand side -> NULL");
    check(LU_solve(lu_singular, b) == NULL, "LU_solve: singular matrix -> NULL");
    check(LU_solve(lu_tiny, huge_b) == NULL, "LU_solve: 1e200 / 1e-200 is too large for a double -> NULL");
    check(QR_solve(NULL, b) == NULL, "QR_solve: NULL factors -> NULL");
    check(QR_solve(qr, NULL) == NULL, "QR_solve: NULL right-hand side -> NULL");
    check(QR_solve(qr, b_nan) == NULL, "QR_solve: NaN in the right-hand side -> NULL");
    check(QR_solve(qr_singular, b) == NULL, "QR_solve: dependent columns -> NULL");
    check(QR_solve(qr_tiny, huge_b) == NULL, "QR_solve: 1e200 / 1e-200 is too large for a double -> NULL");
    check(Cholesky_solve(NULL, b) == NULL, "Cholesky_solve: NULL factors -> NULL");
    check(Cholesky_solve(cholesky, NULL) == NULL, "Cholesky_solve: NULL right-hand side -> NULL");
    check(Cholesky_solve(cholesky, b_nan) == NULL, "Cholesky_solve: NaN in the right-hand side -> NULL");
    check(Cholesky_solve(cholesky_tiny, huge_b) == NULL, "Cholesky_solve: 1e200 / 1e-200 is too large for a double -> NULL");
    check(LDLT_solve(NULL, b) == NULL, "LDLT_solve: NULL factors -> NULL");
    check(LDLT_solve(ldlt, NULL) == NULL, "LDLT_solve: NULL right-hand side -> NULL");
    check(LDLT_solve(ldlt, b_nan) == NULL, "LDLT_solve: NaN in the right-hand side -> NULL");
    check(LDLT_solve(ldlt_singular, b) == NULL, "LDLT_solve: singular matrix -> NULL");
    check(LDLT_solve(ldlt_tiny, huge_b) == NULL, "LDLT_solve: 1e200 / 1e-200 is too large for a double -> NULL");

    LU_free(lu);
    LU_free(lu_singular);
    LU_free(lu_tiny);
    QR_free(qr);
    QR_free(qr_singular);
    QR_free(qr_tiny);
    Cholesky_free(cholesky);
    Cholesky_free(cholesky_tiny);
    LDLT_free(ldlt);
    LDLT_free(ldlt_singular);
    LDLT_free(ldlt_tiny);

    printf("##################################### INVALID INPUTS NOT COVERED ABOVE #####################################\n");

    check(matrices_addition(A, NULL, 2, 2) == NULL, "matrices_addition: NULL second matrix -> NULL");
    check(matrices_addition(A, B, 2, 0) == NULL, "matrices_addition: zero columns -> NULL");
    check(matrices_subtraction(A, B, 0, 2) == NULL, "matrices_subtraction: zero rows -> NULL");
    check(matrix_scalar_multiplication(A, 0, 2, 1.0) == NULL, "matrix_scalar_multiplication: zero rows -> NULL");
    check(matrix_scalar_multiplication(A, 2, 0, 1.0) == NULL, "matrix_scalar_multiplication: zero columns -> NULL");
    check(matrix_transpose(NULL, 2, 2) == NULL, "matrix_transpose: NULL matrix -> NULL");
    check(matrix_transpose(A, 2, 0) == NULL, "matrix_transpose: zero columns -> NULL");
    check(matrix_norm(A, 0, 2) == -1.0, "matrix_norm: zero rows -> -1");
    check(matrix_norm(A, 2, 0) == -1.0, "matrix_norm: zero columns -> -1");
    check(frobenius_norm(NULL, 2, 2) == -1.0, "frobenius_norm: NULL matrix -> -1");
    check(frobenius_norm(A, 2, 0) == -1.0, "frobenius_norm: zero columns -> -1");
    check(isnan(matrix_determinant(A, 0, 0)), "matrix_determinant: zero dimension -> NAN");
    check(has_converged(A, 0, 1e-9) == -1, "has_converged: zero dimension -> -1");
    check(matrix_eigenvalues(NULL, 2, 2, 100, 1e-9) == NULL, "matrix_eigenvalues: NULL matrix -> NULL");
    check(matrix_eigenvalues(A, 0, 0, 100, 1e-9) == NULL, "matrix_eigenvalues: zero dimension -> NULL");
    check(forward_substitution(NULL, 2, b) == NULL, "forward_substitution: NULL matrix -> NULL");
    check(forward_substitution(A, 2, NULL) == NULL, "forward_substitution: NULL vector -> NULL");
    check(backward_substitution(NULL, 2, b) == NULL, "backward_substitution: NULL matrix -> NULL");
    check(backward_substitution(A, 0, b) == NULL, "backward_substitution: zero dimension -> NULL");
    check(solve_LU_system(A, b, 0) == NULL, "solve_LU_system: zero dimension -> NULL");
    check(solve_LU_system(NULL, b, 2) == NULL, "solve_LU_system: NULL matrix -> NULL");
    check(solve_LU_system(A, NULL, 2) == NULL, "solve_LU_system: NULL right-hand side -> NULL");
    check(matrix_inverse(A, 0) == NULL, "matrix_inverse: zero dimension -> NULL");
    check(matrix_inverse(NULL, 2) == NULL, "matrix_inverse: NULL matrix -> NULL");
    check(matrix_inverse(with_nan, 2) == NULL, "matrix_inverse: NaN entry -> NULL");
    double tiny_last[] = {1e-307, 0.0, 0.0, 1e-309};
    check(matrix_inverse(tiny_last, 2) == NULL, "matrix_inverse: only the last entry is too large -> NULL");
    double tiny_column[] = {0.0, 1e-309};
    check(matrix_pseudo_inverse(tiny_column, 2, 1) == NULL, "matrix_pseudo_inverse: only the last entry is too large -> NULL");

    /* The four products check the same things: every dimension, the mismatch, both pointers. */
    double *(*matrix_products[])(const double *, int, int, const double *, int, int) = {sequential_matrix_product, parallel_matrix_product};
    double *(*vector_products[])(const double *, int, int, const double *, int) = {sequential_vector_matrix_product, parallel_vector_matrix_product};
    const char *versions[] = {"sequential", "parallel"};
    char description[160];
    for (int v = 0; v < 2; v++) {
        double *(*product)(const double *, int, int, const double *, int, int) = matrix_products[v];
        snprintf(description, sizeof description, "%s_matrix_product: each dimension zero in turn -> NULL", versions[v]);
        check(product(A, 0, 2, B, 2, 2) == NULL && product(A, 2, 0, B, 2, 2) == NULL
              && product(A, 2, 2, B, 0, 2) == NULL && product(A, 2, 2, B, 2, 0) == NULL
              && product(A, 2, 0, B, 0, 2) == NULL, description);
        snprintf(description, sizeof description, "%s_matrix_product: each matrix NULL in turn -> NULL", versions[v]);
        check(product(NULL, 2, 2, B, 2, 2) == NULL && product(A, 2, 2, NULL, 2, 2) == NULL, description);
        /* The dimensions are only read here: the size is refused before A and B are. */
        snprintf(description, sizeof description, "%s_matrix_product: result of 1.8e19 bytes, more than a size_t holds -> NULL", versions[v]);
        check(product(A, 1518500250, 1, B, 1, 1518500250) == NULL, description);

        double *(*vector_product_version)(const double *, int, int, const double *, int) = vector_products[v];
        snprintf(description, sizeof description, "%s_vector_matrix_product: each dimension zero in turn -> NULL", versions[v]);
        check(vector_product_version(A, 0, 2, b, 2) == NULL && vector_product_version(A, 2, 0, b, 2) == NULL
              && vector_product_version(A, 2, 2, b, 0) == NULL && vector_product_version(A, 2, 0, b, 0) == NULL, description);
        snprintf(description, sizeof description, "%s_vector_matrix_product: NULL matrix or vector -> NULL", versions[v]);
        check(vector_product_version(NULL, 2, 2, b, 2) == NULL && vector_product_version(A, 2, 2, NULL, 2) == NULL, description);
    }
    check(generate_matrix_double(1518500250, 1518500250) == NULL, "generate_matrix_double: 1.8e19 bytes, more than a size_t holds -> NULL");
    check(generate_identity_matrix(1518500250) == NULL, "generate_identity_matrix: 1.8e19 bytes, more than a size_t holds -> NULL");
    check(generate_matrix_double(3, 0) == NULL, "generate_matrix_double: zero columns -> NULL");

    check(vectors_addition(NULL, B, 2) == NULL, "vectors_addition: NULL first vector -> NULL");
    check(vectors_addition(A, NULL, 2) == NULL, "vectors_addition: NULL second vector -> NULL");
    check(vector_scalar_multiplication(A, 0, 2.0) == NULL, "vector_scalar_multiplication: zero dimension -> NULL");
    check(vectors_hadamard_product(A, B, 0) == NULL, "vectors_hadamard_product: zero dimension -> NULL");
    check(vector_norm(A, 0) == -1.0, "vector_norm: zero dimension -> -1");

    double overflowing[] = {1e308, 1e308, -1e308, 1e308};      /* 1e308 + 1e308 in the elimination */
    double tall_nan[] = {1.0, 2.0, 3.0, 4.0, 5.0, NAN};
    double negative_diagonal[] = {-1.0, 0.0, 0.0, 1.0};
    check(create_LU(A, 0, 0) == NULL, "create_LU: zero dimension -> NULL");
    check(create_LU(A, 0, 2) == NULL, "create_LU: zero rows -> NULL");
    check(LU_decomposition(NULL, 2, 2) == NULL, "LU_decomposition: NULL matrix -> NULL");
    check(LU_decomposition(overflowing, 2, 2) == NULL, "LU_decomposition: overflow in the elimination -> NULL");
    check(create_QR(NULL, 2, 2) == NULL, "create_QR: NULL matrix -> NULL");
    check(QR_decomposition(tall_nan, 3, 2) == NULL, "QR_decomposition: NaN in the last entry of a 3 x 2 matrix -> NULL");
    check(create_Cholesky(A, 0) == NULL, "create_Cholesky: zero size -> NULL");
    check(Cholesky_decomposition(NULL, 2) == NULL, "Cholesky_decomposition: NULL matrix -> NULL");
    check(Cholesky_decomposition(A, 0) == NULL, "Cholesky_decomposition: zero size -> NULL");
    check(Cholesky_decomposition(negative_diagonal, 2) == NULL, "Cholesky_decomposition: negative diagonal entry -> NULL");
    check(create_LDLT(NULL, 2) == NULL, "create_LDLT: NULL matrix -> NULL");
    check(LDLT_decomposition(NULL, 2) == NULL, "LDLT_decomposition: NULL matrix -> NULL");
    check(LDLT_decomposition(A, 0) == NULL, "LDLT_decomposition: zero size -> NULL");

    /* The factors of a decomposition cannot make this fail, but a structure filled by hand can. */
    Cholesky *by_hand = create_Cholesky(positive_definite, 2);     /* L = 0 */
    check(by_hand && Cholesky_solve(by_hand, b) == NULL, "Cholesky_solve: factors never computed (create_Cholesky) -> NULL");
    Cholesky_free(by_hand);

    printf("##################################### FREE FUNCTIONS #####################################\n");

    LU_free(NULL);
    QR_free(NULL);
    Cholesky_free(NULL);
    LDLT_free(NULL);
    SVD_free(NULL);
    SymmetricEigen_free(NULL);
    check(1, "LU_free, QR_free, Cholesky_free, LDLT_free, SVD_free, SymmetricEigen_free: NULL is accepted");

    printf("##################################### SUMMARY #####################################\n");
    printf("%d check(s) failed.\n", failures);

    return failures;

}
