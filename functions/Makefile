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

# Empty file naming the current build mode. When the mode changes, every object is deleted,
# before make looks at them. (Comparing dates is not enough: some versions of make only see
# whole seconds, and kept the objects of a build made less than a second earlier.)
MODE_STAMP := .build-$(BUILD_MODE)

ifeq ($(wildcard $(MODE_STAMP)),)
    $(shell rm -f .build-* *.o $(LIB); touch $(MODE_STAMP))
endif

%.o: %.c $(HEADER) lab_internal.h
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -f *.o *~ $(LIB) .build-*
