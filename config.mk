# Shared configuration, included by functions/, tests/ and performances/.

LIB    := LinearAlgebraBasics.so
HEADER := LinearAlgebraBasics.h

WARNINGS := -Wall -Wextra -Werror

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
else
    CC     := gcc
    CFLAGS := -fopenmp
    LDLIBS := -lm
endif
