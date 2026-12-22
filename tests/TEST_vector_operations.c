#include "LinearAlgebraBasics.h"

int main() {

    double X[] = {2.0, 3.0, 1.0};
    double Y[] = {1.0, 2.0, 3.0};

    int dimension = 3;

    double *result_vectors_addition = vectors_addition(X, Y, dimension);
    
    printf("##################################### TEST 1 #####################################\n");
    
    for (int i = 0; i < dimension; i++)
	printf("%lf\t", result_vectors_addition[i]);

    printf("\n");

    free(result_vectors_addition);

    double *result_hadamard_product = vectors_hadamard_product(X, Y, dimension);

    printf("##################################### TEST 2 #####################################\n");
    
    for (int i = 0; i < dimension; i++)
	printf("%lf\t", result_hadamard_product[i]);

    printf("\n");

    free(result_hadamard_product);

    double *result_vector_product = vector_product(X, Y);
    
    printf("##################################### TEST 3 #####################################\n");
    
    for (int i = 0; i < dimension; i++)
	printf("%lf\t", result_vector_product[i]);

    printf("\n");

    free(result_vector_product);
    
    double norm = vector_norm(X, 3);
    
    printf("##################################### TEST 4 #####################################\n");

    printf("Norm = %lf\n", norm);

    double dot = dot_product(X, Y, dimension);

    printf("##################################### TEST 5 #####################################\n");

    printf("Dot product = %lf\n", dot);

    return 0;

}


