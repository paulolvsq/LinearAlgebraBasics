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
           LDLT_decomposition.o

# Dossiers qui reçoivent une copie de la bibliothèque et de l'en-tête.
DESTINATIONS := .. ../tests ../performances

.PHONY: all clean

all: $(LIB) $(HEADER)
	@for dest in $(DESTINATIONS); do \
		echo "cp $^ $$dest"; \
		cp $^ $$dest || exit 1; \
	done

$(LIB): $(OBJECTS)
	$(CC) $(CFLAGS) -shared $^ -o $@ $(LDLIBS)

%.o: %.c $(HEADER)
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -f *.o *~ $(LIB)
