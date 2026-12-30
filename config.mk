# Shared configuration, included by functions/, tests/ and performances/.

LIB    := LinearAlgebraBasics.so
HEADER := LinearAlgebraBasics.h

WARNINGS := -Wall -Wextra -Werror

# No optimisation flag on purpose: the benchmarks measure the unoptimised code.

UNAME_S := $(shell uname -s)

ifeq ($(UNAME_S),Darwin)
    # Apple clang does not support -fopenmp: use the newest Homebrew gcc.
    CC := $(shell ls /opt/homebrew/bin/gcc-[0-9]* 2>/dev/null | sort -V | tail -n 1)
    ifeq ($(CC),)
        CC := gcc
    endif
    SDK_PATH := $(shell xcrun --show-sdk-path)
    CFLAGS   := -isysroot $(SDK_PATH) -fopenmp
    # No -lgomp: -fopenmp already links libgomp.
    LDLIBS   := -lm
    # Executables look for the library in their own directory, wherever they are run from.
    LIB_LDFLAGS := -Wl,-install_name,@rpath/$(LIB)
    # Homebrew gcc already adds -rpath @loader_path (ld would warn about a duplicate).
    ifeq ($(shell $(CC) -dumpspecs 2>/dev/null | grep -c @loader_path),0)
        EXE_LDFLAGS := -Wl,-rpath,@loader_path
    endif
else
    CC     := gcc
    CFLAGS := -fopenmp
    LDLIBS := -lm
    LIB_LDFLAGS := -Wl,-soname,$(LIB)
    EXE_LDFLAGS := -Wl,-rpath,'$$ORIGIN'
endif

# make LAB_EPSILON=1e-12 changes the tolerance of the zero tests (see LinearAlgebraBasics.h).
# Do not pass it through CFLAGS on the command line: that would replace every flag set
# here, -fopenmp included, and the parallel functions would silently run on one thread.
ifdef LAB_EPSILON
    CFLAGS += -DLAB_EPSILON=$(LAB_EPSILON)
endif

# C++ compiler matching CC (gcc-16 -> g++-16), only used to test the header in C++.
CXX := $(patsubst gcc%,g++%,$(notdir $(CC)))
ifneq ($(dir $(CC)),./)
    CXX := $(dir $(CC))$(CXX)
endif

# make DEBUG=1 (or "make debug" at the top level): debug symbols and sanitizers.
# Undefined behaviour aborts instead of only printing a message, so a test fails.
ifdef DEBUG
    CFLAGS += -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all
    ifeq ($(UNAME_S),Darwin)
        # LeakSanitizer hangs at exit on macOS.
        export ASAN_OPTIONS := detect_leaks=0
    endif
endif

# Changing DEBUG or LAB_EPSILON rebuilds the library (see functions/Makefile).
BUILD_MODE := $(if $(DEBUG),debug,normal)$(if $(LAB_EPSILON),-epsilon-$(LAB_EPSILON))
