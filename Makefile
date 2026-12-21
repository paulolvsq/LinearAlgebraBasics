SUBDIRS := functions tests performances

# Parallel build by default; use "make JOBS=" to build serially.
JOBS ?= -j

.PHONY: all install clean

all: install

# Order matters: functions/ provides the library to the other two directories.
install:
	@for dir in $(SUBDIRS); do \
		$(MAKE) $(JOBS) -C $$dir || exit 1; \
	done

clean:
	rm -f *.o *~ *.so LinearAlgebraBasics.h
	@for dir in $(SUBDIRS); do \
		$(MAKE) -C $$dir clean || exit 1; \
	done
