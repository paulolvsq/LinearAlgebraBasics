#include "helpers.h"

/* Compares the vector operations with results computed by hand. */

int main(void) {

    /* No entry equal to 1 and different signs, so that a wrong operation cannot go unnoticed. */
    double X[] = {2.0, -3.0, 5.0};
    double Y[] = {-7.0, 4.0, 3.0};

    printf("##################################### VECTOR OPERATIONS #####################################\n");

    double sum[] = {-5.0, 1.0, 8.0};
    check_result(vectors_addition(X, Y, 3), sum, 3, "vectors_addition");
    double difference[] = {9.0, -7.0, 2.0};
    check_result(vectors_subtraction(X, Y, 3), difference, 3, "vectors_subtraction");
    double scaled[] = {-5.0, 7.5, -12.5};
    check_result(vector_scalar_multiplication(X, 3, -2.5), scaled, 3, "vector_scalar_multiplication by -2.5");
    double hadamard[] = {-14.0, -12.0, 15.0};
    check_result(vectors_hadamard_product(X, Y, 3), hadamard, 3, "vectors_hadamard_product");
    double cross[] = {-29.0, -41.0, -13.0};
    check_result(vector_product(X, Y), cross, 3, "vector_product (cross product)");
    double opposite_cross[] = {29.0, 41.0, 13.0};
    check_result(vector_product(Y, X), opposite_cross, 3, "vector_product: Y x X = -(X x Y)");
    check_number(dot_product(X, Y, 3), -11.0, "dot_product");
    check_number(vector_norm(X, 3), sqrt(38.0), "vector_norm");

    double one_X[] = {-4.0}, one_Y[] = {0.5}, one_sum[] = {-3.5};
    check_result(vectors_addition(one_X, one_Y, 1), one_sum, 1, "vectors_addition in dimension 1");
    check_number(vector_norm(one_X, 1), 4.0, "vector_norm in dimension 1");

    printf("%d check(s) failed.\n", failures);

    return failures;

}
