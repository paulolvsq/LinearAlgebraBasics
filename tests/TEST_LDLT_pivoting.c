#include "LinearAlgebraBasics.h"
#include <string.h>

/*
 * Checks the Bunch-Kaufman pivoting of the LDLT decomposition
 * (P * A * P^T = L * D * L^T, D block diagonal with 1 x 1 and 2 x 2 blocks):
 * symmetric matrices that are not positive definite, with a zero or tiny
 * diagonal (which made LDLT fail or lose 9 digits without pivoting), singular
 * matrices, scale invariance and a random symmetric indefinite matrix. Besides
 * the reconstruction, Sylvester's law of inertia gives an independent check: A
 * and D have the same numbers of positive, negative and zero eigenvalues.
 * Prints "ok"/"FAIL" for each check; the exit code is the number of failures.
 */

/* Largest accepted error of L D L^T against P A P^T, relative to max |A|. */
#define TOLERANCE 1e-13

static int failures = 0;

static void check(int condition, const char *description) {
    printf("%s - %s\n", condition ? "ok  " : "FAIL", description);
    if (!condition) failures++;
}

/* max |L D L^T - P A P^T| / max |A| ((P A P^T)[i][j] = A[P[i]][P[j]]); INFINITY if f is
   NULL or a value is NaN or infinite. */
static double reconstruction_error(const LDLT *f, const double *A, int n) {
    if (!f) return INFINITY;
    double *LD = sequential_matrix_product(f->L, n, n, f->D, n, n);
    double *LDLt = LD ? sequential_matrix_product(LD, n, n, f->L_t, n, n) : NULL;
    double error = LDLt ? 0.0 : INFINITY, scale = 0.0;
    for (int i = 0; LDLt && i < n; i++)
        for (int j = 0; j < n; j++) {
            double a = A[f->P[i] * n + f->P[j]], x = LDLt[i * n + j];
            if (!isfinite(x)) error = INFINITY;
            else error = fmax(error, fabs(x - a));
            scale = fmax(scale, fabs(a));
        }
    free(LD);
    free(LDLt);
    return scale > 0.0 ? error / scale : error;
}

/* Structure of the factors: L unit lower triangular, L_t its transpose, D symmetric
   block diagonal (D[k+1][k] != 0 starts a 2 x 2 block; blocks do not overlap), and P a
   permutation of 0 .. n-1. */
static int valid_factors(const LDLT *f, int n) {
    if (!f) return 0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double l = f->L[i * n + j];
            if ((i == j && l != 1.0) || (j > i && l != 0.0) || f->L_t[j * n + i] != l) return 0;
            if (f->D[i * n + j] != f->D[j * n + i]) return 0;
            if (abs(i - j) > 1 && f->D[i * n + j] != 0.0) return 0;
        }
    for (int k = 0; k + 1 < n; k++) {
        if (f->D[(k + 1) * n + k] != 0.0) {
            if (k + 2 < n && f->D[(k + 2) * n + (k + 1)] != 0.0) return 0;  /* overlapping 2 x 2 blocks */
            if (f->L[(k + 1) * n + k] != 0.0) return 0;                       /* no multiplier inside a block */
        }
    }
    int *seen = calloc(n, sizeof(int));
    int valid = seen != NULL;
    for (int i = 0; valid && i < n; i++) {
        if (f->P[i] < 0 || f->P[i] >= n || seen[f->P[i]]) valid = 0;
        else seen[f->P[i]] = 1;
    }
    free(seen);
    return valid;
}

/* Numbers of positive, negative and zero eigenvalues of D (its inertia). A 2 x 2 block
   [[a, b], [b, c]] has eigenvalues of opposite signs when its determinant is negative. */
static void inertia_of_D(const LDLT *f, int n, int *positive, int *negative, int *zero) {
    *positive = *negative = *zero = 0;
    for (int k = 0; k < n; k++) {
        if (k + 1 < n && f->D[(k + 1) * n + k] != 0.0) {
            double a = f->D[k * n + k], b = f->D[(k + 1) * n + k], c = f->D[(k + 1) * n + (k + 1)];
            double det = a * c - b * b;
            if (det < 0.0) { (*positive)++; (*negative)++; }
            else if (a + c > 0.0) *positive += 2;
            else *negative += 2;
            k++;
        } else {
            double d = f->D[k * n + k];
            if (d > 0.0) (*positive)++;
            else if (d < 0.0) (*negative)++;
            else (*zero)++;
        }
    }
}

/* det(D), equal to det(A) since det(P)^2 = det(L) = 1. */
static double determinant_of_D(const LDLT *f, int n) {
    double det = 1.0;
    for (int k = 0; k < n; k++) {
        if (k + 1 < n && f->D[(k + 1) * n + k] != 0.0) {
            det *= f->D[k * n + k] * f->D[(k + 1) * n + (k + 1)] - f->D[(k + 1) * n + k] * f->D[(k + 1) * n + k];
            k++;
        } else {
            det *= f->D[k * n + k];
        }
    }
    return det;
}

int main(void) {

    /* Unbuffered stdout keeps the library's stderr messages next to the check that caused them. */
    setvbuf(stdout, NULL, _IONBF, 0);

    /* Fixed seed: the same random matrices on every run (must precede the first generate_matrix_double). */
    /* putenv, not setenv: setenv is POSIX only and missing on Windows (MinGW). */
    putenv("LAB_SEED=2026");

    printf("##################################### ZERO DIAGONAL: [[0, 1], [1, 0]] #####################################\n");

    double swap[] = {0.0, 1.0, 1.0, 0.0};
    LDLT *f = LDLT_decomposition(swap, 2);
    check(f != NULL, "LDLT_decomposition succeeds (it returned NULL without pivoting)");
    check(f && f->D[2] == 1.0 && f->D[0] == 0.0 && f->D[3] == 0.0, "D is one 2 x 2 block [[0, 1], [1, 0]]");
    check(valid_factors(f, 2) && reconstruction_error(f, swap, 2) == 0.0, "L * D * L^T = P * A * P^T exactly");
    check(f && determinant_of_D(f, 2) == -1.0, "det(D) = det(A) = -1");
    LDLT_free(f);

    printf("##################################### TINY DIAGONAL #####################################\n");

    double tiny[] = {1e-9, 1.0, 1.0, 1.0};
    f = LDLT_decomposition(tiny, 2);
    check(f && f->P[0] == 1 && f->P[1] == 0, "[[1e-9, 1], [1, 1]]: rows and columns 0 and 1 swapped");
    check(valid_factors(f, 2) && reconstruction_error(f, tiny, 2) < TOLERANCE, "[[1e-9, 1], [1, 1]]: L * D * L^T = P * A * P^T");
    LDLT_free(f);

    /* Without pivoting: max |L| = 2e9 and an error of 1.6e-7 relative to max |A|. */
    double tiny3[] = {1e-9, 1.0, 2.0,
                      1.0, 1.0, 3.0,
                      2.0, 3.0, 1.0};
    f = LDLT_decomposition(tiny3, 3);
    double largest_L = 0.0;
    for (int i = 0; f && i < 9; i++) largest_L = fmax(largest_L, fabs(f->L[i]));
    check(valid_factors(f, 3) && reconstruction_error(f, tiny3, 3) < TOLERANCE, "3 x 3 with A[0][0] = 1e-9: L * D * L^T = P * A * P^T to 1e-13 (1.6e-7 before)");
    /* Bunch-Kaufman keeps L moderate here (1.25, from the 2 x 2 block) but, unlike rook
       pivoting, does not bound it in general: only this matrix is checked. */
    check(f && largest_L < 2.0, "3 x 3 with A[0][0] = 1e-9: max |L| < 2 (2e9 before)");
    check(f && fabs(determinant_of_D(f, 3) - matrix_determinant(tiny3, 3, 3)) < TOLERANCE * fabs(matrix_determinant(tiny3, 3, 3)),
          "3 x 3 with A[0][0] = 1e-9: det(D) = det(A)");
    LDLT_free(f);

    printf("##################################### NEGATIVE ENTRIES, LARGEST ENTRY NOT THE FIRST #####################################\n");

    /* The pivots are chosen by absolute value. */
    double negative_swap[] = {0.0, -1.0, -1.0, 0.0};
    f = LDLT_decomposition(negative_swap, 2);
    check(f && f->D[2] == -1.0 && f->D[0] == 0.0 && f->D[3] == 0.0, "[[0, -1], [-1, 0]]: D is one 2 x 2 block");
    check(valid_factors(f, 2) && reconstruction_error(f, negative_swap, 2) == 0.0, "[[0, -1], [-1, 0]]: L * D * L^T = P * A * P^T exactly");
    LDLT_free(f);
    double negative_pivot[] = {0.0, 1.0, 1.0, -5.0};
    f = LDLT_decomposition(negative_pivot, 2);
    check(f && f->P[0] == 1 && f->D[0] == -5.0 && f->D[2] == 0.0 && fabs(f->D[3] - 0.2) < TOLERANCE,
          "[[0, 1], [1, -5]]: -5 is the first pivot, D = diag(-5, 0.2)");
    LDLT_free(f);
    /* Asymmetry of 1e-5, negligible compared with 1e6 but not with the first entry. */
    double large_last[] = {1.0, 0.5, 0.50001, 1e6};
    f = LDLT_decomposition(large_last, 2);
    check(f != NULL, "asymmetry of 1e-5 in a matrix whose largest entry is 1e6 (the last one): accepted");
    LDLT_free(f);

    printf("##################################### SINGULAR MATRICES #####################################\n");

    double ones[] = {1.0, 1.0, 1.0, 1.0};
    f = LDLT_decomposition(ones, 2);
    int positive, negative, zero;
    if (f) inertia_of_D(f, 2, &positive, &negative, &zero);
    check(valid_factors(f, 2) && reconstruction_error(f, ones, 2) == 0.0 && positive == 1 && zero == 1,
          "[[1, 1], [1, 1]]: decomposed, D = diag(1, 0)");
    LDLT_free(f);

    /* u u^T - v v^T, 6 x 6: rank 2, one positive and one negative eigenvalue. */
    double *u = generate_matrix_double(6, 1), *v = generate_matrix_double(6, 1);
    double rank_two[36];
    for (int i = 0; u && v && i < 6; i++)
        for (int j = 0; j < 6; j++) rank_two[i * 6 + j] = u[i] * u[j] - v[i] * v[j];
    f = (u && v) ? LDLT_decomposition(rank_two, 6) : NULL;
    if (f) inertia_of_D(f, 6, &positive, &negative, &zero);
    check(valid_factors(f, 6) && reconstruction_error(f, rank_two, 6) < TOLERANCE, "u u^T - v v^T (6 x 6, rank 2): L * D * L^T = P * A * P^T");
    check(f && positive == 1 && negative == 1 && zero == 4, "u u^T - v v^T: inertia of D = 1 positive, 1 negative, 4 zero");
    LDLT_free(f);
    free(u);
    free(v);

    printf("##################################### SCALE INVARIANCE #####################################\n");

    double scales[] = {1e-12, 1e12};
    char description[160];
    for (int t = 0; t < 2; t++) {
        double scaled[9];
        for (int i = 0; i < 9; i++) scaled[i] = scales[t] * tiny3[i];
        f = LDLT_decomposition(scaled, 3);
        snprintf(description, sizeof description, "3 x 3 with A[0][0] = 1e-9, * %g: L * D * L^T = P * A * P^T", scales[t]);
        check(valid_factors(f, 3) && reconstruction_error(f, scaled, 3) < TOLERANCE, description);
        LDLT_free(f);
    }

    printf("##################################### RANDOM SYMMETRIC INDEFINITE (120 x 120) #####################################\n");

    /* B + B^T - 100 I: symmetric, with eigenvalues of both signs. */
    int n = 120;
    double *B = generate_matrix_double(n, n);
    double *Bt = B ? matrix_transpose(B, n, n) : NULL;
    double *S = (B && Bt) ? matrices_addition(B, Bt, n, n) : NULL;
    for (int i = 0; S && i < n; i++) S[i * n + i] -= 100.0;
    f = S ? LDLT_decomposition(S, n) : NULL;
    check(valid_factors(f, n), "L unit lower triangular, D symmetric block diagonal, P a permutation");
    check(reconstruction_error(f, S, n) < TOLERANCE, "L * D * L^T = P * A * P^T");
    check(f && memcmp(f->A, S, (size_t)n * n * sizeof(double)) == 0, "LDLT->A is still A");

    /* Sylvester's law of inertia: same signs of eigenvalues for A and D. */
    double *eigenvalues = S ? matrix_eigenvalues(S, n, n, 100000, 1e-13) : NULL;
    int eigen_positive = 0, eigen_negative = 0;
    for (int i = 0; eigenvalues && i < n; i++) {
        if (eigenvalues[i] > 0.0) eigen_positive++;
        else if (eigenvalues[i] < 0.0) eigen_negative++;
    }
    if (f) inertia_of_D(f, n, &positive, &negative, &zero);
    snprintf(description, sizeof description, "inertia of D = inertia of A (%d positive, %d negative eigenvalues)", eigen_positive, eigen_negative);
    check(f && eigenvalues && eigen_positive > 0 && eigen_negative > 0 && positive == eigen_positive && negative == eigen_negative && zero == 0,
          description);

    printf("%d check(s) failed.\n", failures);

    LDLT_free(f);
    free(B);
    free(Bt);
    free(S);
    free(eigenvalues);

    return failures;

}
