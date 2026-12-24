include ../config.mk

CFLAGS += $(WARNINGS) -fPIC

OBJECTS := generate_matrix.o \
           sequential_matrix_product.o \
           sequential_vector_matrix_product.o \
           parallel_matrix_product.o \
           parallel_vector_matrix_product.o \
           vector_operations.o \
           matrix_operations.o \
           LU_decomposition.o \
           QR_decomposition.o \
           Cholesky_decomposition.o \
           LDLT_decomposition.o \
           SVD_decomposition.o \
           SVD_applications.o \
           SymmetricEigen_decomposition.o

# Directories that receive a copy of the library and the header.
DESTINATIONS := .. ../tests ../performances

.PHONY: all clean

all: $(LIB) $(HEADER)
	@for dest in $(DESTINATIONS); do \
		echo "cp $^ $$dest"; \
		cp $^ $$dest || exit 1; \
	done

$(LIB): $(OBJECTS)
	$(CC) $(CFLAGS) -shared $(LIB_LDFLAGS) $^ -o $@ $(LDLIBS)

# Empty file naming the current build mode: when the mode changes, it is
# recreated, which makes every object out of date.
MODE_STAMP := .build-$(BUILD_MODE)

$(MODE_STAMP):
	@rm -f .build-*
	@touch $@

%.o: %.c $(HEADER) lab_internal.h $(MODE_STAMP)
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -f *.o *~ $(LIB) .build-*
