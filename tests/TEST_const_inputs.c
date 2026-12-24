#include "LinearAlgebraBasics.h"

/*
 * Checks that every function accepts const inputs and does not modify them.
 *
 * - If a parameter lost its const, this file would not compile (-Werror).
 * - The inputs are "static const": they are normally stored in read-only memory, where
 *   a library function writing to them would crash.
 * Prints "ok"/"FAIL" for each check; the exit code is the number of failures.
 */

static const double A[] = {4.0, 1.0, 1.0, 3.0};      /* symmetric positive definite */
static const double B[] = {1.0, 2.0, 0.0, 5.0};      /* upper triangular */
static const double L[] = {2.0, 0.0, 1.0, 3.0};      /* lower triangular */
static const double X[] = {1.0, 2.0, 3.0};
static const double Y[] = {4.0, 5.0, 6.0};

static int failures = 0;

static void check(int condition, const char *description) {
    printf("%s - %s\n", condition ? "ok  " : "FAIL", description);
    if (!condition) failures++;
}

/* Checks that a function returned a result, and frees it. */
static void check_result(double *result, const char *name) {
    check(result != NULL, name);
    free(result);
}

int main(void) {

    printf("##################################### FUNCTIONS RETURNING AN ARRAY #####################################\n");

    check_result(vectors_addition(X, Y, 3), "vectors_addition");
    check_result(vectors_subtraction(X, Y, 3), "vectors_subtraction");
    check_result(vector_scalar_multiplication(X, 3, 2.0), "vector_scalar_multiplication");
    check_result(vectors_hadamard_product(X, Y, 3), "vectors_hadamard_product");
    check_result(vector_product(X, Y), "vector_product");
    check_result(matrices_addition(A, B, 2, 2), "matrices_addition");
    check_result(matrices_subtraction(A, B, 2, 2), "matrices_subtraction");
    check_result(matrix_scalar_multiplication(A, 2, 2, 2.0), "matrix_scalar_multiplication");
    check_result(matrix_transpose(A, 2, 2), "matrix_transpose");
    check_result(sequential_matrix_product(A, 2, 2, B, 2, 2), "sequential_matrix_product");
    check_result(parallel_matrix_product(A, 2, 2, B, 2, 2), "parallel_matrix_product");
    check_result(sequential_vector_matrix_product(A, 2, 2, X, 2), "sequential_vector_matrix_product");
    check_result(parallel_vector_matrix_product(A, 2, 2, X, 2), "parallel_vector_matrix_product");
    check_result(forward_substitution(L, 2, X), "forward_substitution");
    check_result(backward_substitution(B, 2, X), "backward_substitution");
    check_result(solve_LU_system(A, X, 2), "solve_LU_system");
    check_result(solve_least_squares(A, 2, 2, X), "solve_least_squares");
    check_result(matrix_inverse(A, 2), "matrix_inverse");
    check_result(matrix_pseudo_inverse(A, 2, 2), "matrix_pseudo_inverse");
    check_result(matrix_eigenvalues(A, 2, 2, 1000, 1e-12), "matrix_eigenvalues");

    printf("##################################### FUNCTIONS RETURNING A NUMBER #####################################\n");

    check(dot_product(X, Y, 3) == 32.0, "dot_product");
    check(vector_norm(X, 3) > 0.0, "vector_norm");
    check(matrix_trace(A, 2) == 7.0, "matrix_trace");
    check(matrix_norm(A, 2, 2) == 5.0, "matrix_norm");
    check(frobenius_norm(A, 2, 2) > 0.0, "frobenius_norm");
    check(matrix_determinant(A, 2, 2) > 0.0, "matrix_determinant");
    check(has_converged(B, 2, 1e-9) == 1, "has_converged");
    check(matrix_rank(A, 2, 2) == 2, "matrix_rank");
    check(matrix_condition_number(A, 2, 2) > 1.0, "matrix_condition_number");

    printf("##################################### DECOMPOSITIONS #####################################\n");

    LU *lu = LU_decomposition(A, 2, 2), *lu_parallel = LU_decomposition_parallel(A, 2, 2), *lu_empty = create_LU(A, 2, 2);
    check(lu && lu_parallel && lu_empty, "LU");
    const LU *const_lu = lu;
    check_result(LU_solve(const_lu, X), "LU_solve");
    LU_free(lu);
    LU_free(lu_parallel);
    LU_free(lu_empty);

    QR *qr = QR_decomposition(A, 2, 2), *qr_parallel = QR_decomposition_parallel(A, 2, 2), *qr_empty = create_QR(A, 2, 2);
    check(qr && qr_parallel && qr_empty, "QR");
    const QR *const_qr = qr;
    check_result(QR_solve(const_qr, X), "QR_solve");
    QR_free(qr);
    QR_free(qr_parallel);
    QR_free(qr_empty);

    Cholesky *cholesky = Cholesky_decomposition(A, 2), *cholesky_empty = create_Cholesky(A, 2);
    check(cholesky && cholesky_empty, "Cholesky");
    const Cholesky *const_cholesky = cholesky;
    check_result(Cholesky_solve(const_cholesky, X), "Cholesky_solve");
    Cholesky_free(cholesky);
    Cholesky_free(cholesky_empty);

    LDLT *ldlt = LDLT_decomposition(A, 2), *ldlt_empty = create_LDLT(A, 2);
    check(ldlt && ldlt_empty, "LDLT");
    const LDLT *const_ldlt = ldlt;
    check_result(LDLT_solve(const_ldlt, X), "LDLT_solve");
    LDLT_free(ldlt);
    LDLT_free(ldlt_empty);

    SVD *svd = SVD_decomposition(A, 2, 2), *svd_parallel = SVD_decomposition_parallel(A, 2, 2), *svd_empty = create_SVD(A, 2, 2);
    check(svd && svd_parallel && svd_empty, "SVD");
    SVD_free(svd);
    SVD_free(svd_parallel);
    SVD_free(svd_empty);

    SymmetricEigen *eigen = SymmetricEigen_decomposition(A, 2), *eigen_empty = create_SymmetricEigen(A, 2);
    check(eigen && eigen_empty, "SymmetricEigen");
    SymmetricEigen_free(eigen);
    SymmetricEigen_free(eigen_empty);

    printf("%d check(s) failed.\n", failures);

    return failures;

}
