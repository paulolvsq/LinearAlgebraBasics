# Configuration commune, incluse par functions/, tests/ et performances/.

LIB    := LinearAlgebraBasics.so
HEADER := LinearAlgebraBasics.h

WARNINGS := -Wall -Werror

UNAME_S := $(shell uname -s)

ifeq ($(UNAME_S),Darwin)
    # Clang d'Apple ne gère pas -fopenmp : on prend le gcc Homebrew le plus récent.
    CC := $(shell ls /opt/homebrew/bin/gcc-[0-9]* 2>/dev/null | sort -V | tail -n 1)
    ifeq ($(CC),)
        CC := gcc
    endif
    SDK_PATH := $(shell xcrun --show-sdk-path)
    CFLAGS   := -isysroot $(SDK_PATH) -fopenmp
    # Pas de -lgomp : -fopenmp lie déjà libgomp.
    LDLIBS   := -lm
else
    CC     := gcc
    CFLAGS := -fopenmp
    LDLIBS := -lm
endif
