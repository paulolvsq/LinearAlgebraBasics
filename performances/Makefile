include ../config.mk

CFLAGS += $(WARNINGS)

PERFS := PERF_LU_decomposition \
         PERF_QR_decomposition \
         PERF_SVD_decomposition \
         PERF_vector_matrix_product \
         PERF_matrix_product

.PHONY: all clean

# Build, then run each benchmark in order.
all: $(PERFS)
	@for perf in $(PERFS); do \
		echo "./$$perf"; \
		./$$perf || exit 1; \
	done

PERF_%: PERF_%.c $(LIB) $(HEADER)
	$(CC) $(CFLAGS) $(EXE_LDFLAGS) -o $@ $< ./$(LIB) $(LDLIBS)

# The library and header are copied here by functions/Makefile.
$(LIB) $(HEADER):
	@echo "Error: $@ not found. Build the library first: make -C ../functions" >&2
	@exit 1

clean:
	rm -f *.o *~ $(LIB) $(HEADER) $(PERFS)
	rm -rf *.dSYM
