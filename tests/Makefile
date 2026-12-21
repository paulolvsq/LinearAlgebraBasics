include ../config.mk

CFLAGS += $(WARNINGS)

TESTS := TEST_generate_matrix \
         TEST_sequential_matrix_product \
         TEST_sequential_vector_matrix_product \
         TEST_vector_operations \
         TEST_matrix_operations \
         TEST_LU_decomposition \
         TEST_QR_decomposition \
         TEST_matrix_inverse \
         TEST_parallel_vector_matrix_product \
         TEST_parallel_matrix_product \
         TEST_Cholesky \
         TEST_LDLT

.PHONY: all clean

# Compile puis exécute chaque test dans l'ordre ; on s'arrête au premier échec.
all: $(TESTS)
	@for test in $(TESTS); do \
		echo "./$$test"; \
		./$$test || exit 1; \
	done

TEST_%: TEST_%.c $(LIB) $(HEADER)
	$(CC) $(CFLAGS) -o $@ $< ./$(LIB) $(LDLIBS)

clean:
	rm -f *.o *~ $(LIB) $(HEADER) $(TESTS)
