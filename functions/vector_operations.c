#include "LinearAlgebraBasics.h"

/**
 * @brief Computes the element-wise addition of two vectors X and Y.
 *
 * This function calculates the vector result = X + Y, where X and Y are vectors
 * of the same dimension.
 *
 * @param X Pointer to the first input vector (size: dimension).
 * @param Y Pointer to the second input vector (size: dimension).
 * @param dimension Dimension of the vectors (must be positive).
 *
 * @return Pointer to the resulting vector on success, or NULL on failure due to invalid dimension,
 *         null pointers, or memory allocation errors.
 */

double *vectors_addition(const double *X, const double *Y, int dimension) {

    if (dimension <= 0) {
        fprintf(stderr, "Error: Invalid dimension (%d). Must be strictly positive.\n", dimension);
        return NULL;
    }

    if (!X || !Y) {
        fprintf(stderr, "Error: Null pointer detected in vectors_addition.\n");
        return NULL;
    }

    double *vector = malloc(dimension * sizeof(double));

    if (!vector) {
        fprintf(stderr, "Error: Memory allocation failed for vectors_addition (dimension=%d).\n", dimension);
        return NULL;
    }

    for (int i = 0; i < dimension; i++)
	vector[i] = X[i] + Y[i];

    return vector;
    
}

/**
 * @brief Computes the element-wise subtraction of two vectors, X - Y.
 *
 * This function calculates the vector result = X - Y, where X and Y are vectors
 * of the same dimension.
 *
 * @param X Pointer to the first input vector (size: dimension).
 * @param Y Pointer to the second input vector (size: dimension).
 * @param dimension Dimension of the vectors (must be positive).
 *
 * @return Pointer to the resulting vector on success, or NULL on failure due to invalid dimension,
 *         null pointers, or memory allocation errors.
 */

double *vectors_subtraction(const double *X, const double *Y, int dimension) {

    if (dimension <= 0) {
        fprintf(stderr, "Error: Invalid dimension (%d). Must be strictly positive.\n", dimension);
        return NULL;
    }

    if (!X || !Y) {
        fprintf(stderr, "Error: Null pointer detected in vectors_subtraction.\n");
        return NULL;
    }

    double *vector = malloc(dimension * sizeof(double));

    if (!vector) {
        fprintf(stderr, "Error: Memory allocation failed for vectors_subtraction (dimension=%d).\n", dimension);
        return NULL;
    }

    for (int i = 0; i < dimension; i++)
	vector[i] = X[i] - Y[i];

    return vector;
    
}

/**
 * @brief Multiplies a vector X by a scalar value.
 *
 * This function calculates the vector result = scalar * X.
 *
 * @param X Pointer to the input vector (size: dimension).
 * @param dimension Dimension of the vector (must be positive).
 * @param scalar Scalar value to multiply each element by.
 *
 * @return Pointer to the resulting vector on success, or NULL on failure due to invalid dimension,
 *         a null pointer, or memory allocation errors.
 */

double *vector_scalar_multiplication(const double *X, int dimension, double scalar) {

    if (dimension <= 0) {
        fprintf(stderr, "Error: Invalid dimension (%d) in vector_scalar_multiplication. Must be strictly positive.\n", dimension);
        return NULL;
    }

    if (!X) {
        fprintf(stderr, "Error: Null pointer detected in vector_scalar_multiplication.\n");
        return NULL;
    }

    double *vector = malloc(dimension * sizeof(double));

    if (!vector) {
        fprintf(stderr, "Error: Memory allocation failed for vector_scalar_multiplication (dimension=%d).\n", dimension);
        return NULL;
    }

    for (int i = 0; i < dimension; i++)
        vector[i] = scalar * X[i];

    return vector;

}

/**
 * @brief Computes the element-wise (Hadamard) product of two vectors X and Y.
 *
 * This function calculates the vector result = X .* Y, where .* denotes
 * element-wise multiplication: result[i] = X[i] * Y[i]. For the scalar
 * (dot) product, which returns a number, see dot_product.
 *
 * @param X Pointer to the first input vector (size: dimension).
 * @param Y Pointer to the second input vector (size: dimension).
 * @param dimension Dimension of the vectors (must be positive).
 *
 * @return Pointer to the resulting vector on success, or NULL on failure due to invalid dimension,
 *         null pointers, or memory allocation errors.
 */

double *vectors_hadamard_product(const double *X, const double *Y, int dimension) {

    if (dimension <= 0) {
        fprintf(stderr, "Error: Invalid dimension (%d). Must be strictly positive.\n", dimension);
        return NULL;
    }

    if (!X || !Y) {
        fprintf(stderr, "Error: Null pointer detected in vectors_hadamard_product.\n");
        return NULL;
    }

    double *vector = malloc(dimension * sizeof(double));

    if (!vector) {
        fprintf(stderr, "Error: Memory allocation failed for vectors_hadamard_product (dimension=%d).\n", dimension);
        return NULL;
    }
    
    for (int i = 0; i < dimension; i++)
	vector[i] = X[i] * Y[i];

    return vector;

}

/**
 * @brief Computes the scalar (dot) product of two vectors X and Y.
 *
 * This function calculates X . Y = sum of X[i] * Y[i] for i = 0 .. dimension - 1.
 *
 * @param X Pointer to the first input vector (size: dimension).
 * @param Y Pointer to the second input vector (size: dimension).
 * @param dimension Dimension of the vectors (must be positive).
 *
 * @return The dot product on success, or NAN on failure due to invalid dimension
 *         or null pointers (a dot product can be negative, so -1 is not an error value).
 *         Test with isnan().
 */

double dot_product(const double *X, const double *Y, int dimension) {

    if (dimension <= 0) {
        fprintf(stderr, "Error: Invalid dimension (%d) in dot_product. Must be strictly positive.\n", dimension);
        return NAN;
    }

    if (!X || !Y) {
        fprintf(stderr, "Error: Null pointer detected in dot_product.\n");
        return NAN;
    }

    double sum = 0.0;

    for (int i = 0; i < dimension; i++)
        sum += X[i] * Y[i];

    return sum;

}

/**
 * @brief Computes the cross product of two 3-dimensional vectors X and Y.
 *
 * This function calculates the vector result = X x Y, where x denotes
 * the cross product. It assumes that both input vectors are 3-dimensional.
 *
 * @param X Pointer to the first input vector (size: 3).
 * @param Y Pointer to the second input vector (size: 3).
 *
 * @return Pointer to the resulting vector (size: 3) on success, or NULL on failure due to null pointers
 *         or memory allocation errors.
 */

double *vector_product(const double *X, const double *Y) {

    // ONLY IN DIMENSION 3

    const int dimension = 3;

    if (!X || !Y) {
        fprintf(stderr, "Error: Null pointer detected in vector_product.\n");
        return NULL;
    }

    double *vector = malloc(dimension * sizeof(double));

    if (!vector) {
        fprintf(stderr, "Error: Memory allocation failed for vector_product.\n");
        return NULL;
    }

    vector[0] = X[1] * Y[2] - X[2] * Y[1];
    vector[1] = X[2] * Y[0] - X[0] * Y[2];
    vector[2] = X[0] * Y[1] - X[1] * Y[0];

    return vector;
       
}

/**
 * @brief Computes the Euclidean norm (length) of a given vector X.
 *
 * This function calculates the norm ||X|| = sqrt(X_1^2 + X_2^2 + ... + X_n^2),
 * where n is the dimension of the vector.
 *
 * @param X Pointer to the input vector (size: dimension).
 * @param dimension Dimension of the vector (must be positive).
 *
 * @return The Euclidean norm of the vector on success, or -1.0 on failure due to invalid dimension
 *         or null pointers.
 */

double vector_norm(const double *X, int dimension) {

    if (dimension <= 0) {
        fprintf(stderr, "Error: Invalid dimension (%d). Must be strictly positive.\n", dimension);
	return -1.0; 
    }

    if (!X) {
        fprintf(stderr, "Error: Null pointer detected in vector_norm.\n");
        return -1.0; 
    }

    double sum = 0.0;

    for (int i = 0; i < dimension; i++)
	sum += X[i] * X[i];

    return sqrt(sum);

}
