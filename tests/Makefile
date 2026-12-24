include ../config.mk

CFLAGS += $(WARNINGS)

TESTS := TEST_generate_matrix \
         TEST_sequential_matrix_product \
         TEST_sequential_vector_matrix_product \
         TEST_vector_operations \
         TEST_matrix_operations \
         TEST_LU_decomposition \
         TEST_LU_pivoting \
         TEST_eigenvalues \
         TEST_QR_decomposition \
         TEST_QR_householder \
         TEST_matrix_inverse \
         TEST_parallel_vector_matrix_product \
         TEST_parallel_matrix_product \
         TEST_Cholesky \
         TEST_LDLT \
         TEST_LDLT_pivoting \
         TEST_SVD \
         TEST_SVD_applications \
         TEST_symmetric_eigen \
         TEST_solve \
         TEST_const_inputs \
         TEST_large_matrix \
         TEST_error_handling \
         TEST_properties

# The header must also work in C++. Skipped if there is no C++ compiler (CXX, see config.mk).
ifneq ($(shell $(CXX) -dumpversion 2>/dev/null),)
    TESTS += TEST_cplusplus
endif

# Tests whose output is random or depends on the machine: only their exit code is checked.
NO_REFERENCE := TEST_generate_matrix TEST_large_matrix

export NO_REFERENCE

.PHONY: all references clean

# Build, run each test and compare its output with expected/TEST_xxx.txt.
all: $(TESTS)
	@./run_tests.sh $(TESTS)

# Record the current outputs as references (run this only once a new
# output has been checked and is correct).
references: $(TESTS)
	@./run_tests.sh --update $(TESTS)

TEST_%: TEST_%.c $(LIB) $(HEADER)
	$(CC) $(CFLAGS) $(EXE_LDFLAGS) -o $@ $< ./$(LIB) $(LDLIBS)

TEST_%: TEST_%.cpp $(LIB) $(HEADER)
	$(CXX) $(CFLAGS) $(EXE_LDFLAGS) -o $@ $< ./$(LIB) $(LDLIBS)

# The library and header are copied here by functions/Makefile.
$(LIB) $(HEADER):
	@echo "Error: $@ not found. Build the library first: make -C ../functions" >&2
	@exit 1

clean:
	rm -f *.o *~ $(LIB) $(HEADER) $(TESTS)
	rm -rf *.dSYM
	rm -rf results
