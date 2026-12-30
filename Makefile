SUBDIRS := functions tests performances

# Parallel build by default; use "make JOBS=" to build serially.
JOBS ?= -j

.PHONY: all perf debug docs install clean

# Default: build the library, then build and run the tests.
# Order matters: functions/ provides the library to tests/ and performances/.
all:
	$(MAKE) $(JOBS) -C functions
	$(MAKE) $(JOBS) -C tests

# Benchmarks (slow, and the vector benchmark needs about 3.2 GB of RAM).
perf:
	$(MAKE) $(JOBS) -C functions
	$(MAKE) $(JOBS) -C performances

# Same as "all", built with debug symbols, AddressSanitizer and UBSan.
# A later plain "make" rebuilds the library without them.
debug:
	$(MAKE) DEBUG=1 all

# HTML documentation in docs/html, regenerated from scratch (needs doxygen and graphviz).
# The files removed at the end are working files of doxygen: no page uses them.
docs:
	rm -rf docs/html
	doxygen Doxyfile
	rm -f docs/html/*.md5 docs/html/*.map docs/html/*.cmapx

# Kept for compatibility with the former default: library, tests and benchmarks.
install:
	$(MAKE) all
	$(MAKE) perf

clean:
	rm -f *.o *~ *.so LinearAlgebraBasics.h
	@for dir in $(SUBDIRS); do \
		$(MAKE) -C $$dir clean || exit 1; \
	done
