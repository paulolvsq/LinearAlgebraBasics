include ../config.mk

PERFS := PERF_LU_decomposition \
         PERF_QR_decomposition \
         PERF_vector_matrix_product \
         PERF_matrix_product

.PHONY: all clean

# Compile puis exécute chaque mesure de performance dans l'ordre.
all: $(PERFS)
	@for perf in $(PERFS); do \
		echo "./$$perf"; \
		./$$perf || exit 1; \
	done

PERF_%: PERF_%.c $(LIB) $(HEADER)
	$(CC) $(CFLAGS) -o $@ $< ./$(LIB) $(LDLIBS)

clean:
	rm -f *.o *~ $(LIB) $(HEADER) $(PERFS)
