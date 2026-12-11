# MCL (pairing library) is downloaded and built once, outside this folder.
MCL_DIR ?= $(HOME)/mcl
MCL_VERSION = v4.46
MCL_LIB = $(MCL_DIR)/lib/libmcl.a

UNAME := $(shell uname -s)
ifeq ($(UNAME),Darwin)
  CFLAGS = -O3
  CXXLIB = -lc++
  MCL_OPT = CXX=clang++
else
  CFLAGS = -O3 -march=native
  CXXLIB = -lstdc++
  MCL_OPT =
endif

CFLAGS += -std=gnu11 -Wall -Wextra -I$(MCL_DIR)/include
LIBS = $(MCL_LIB) $(CXXLIB) -lm

SRC = src/common.c src/sha2.c src/bbs_nibs.c src/ih_nibs.c src/bhy.c
HDR = $(wildcard src/*.h)

ITERS ?= 100
PAUSE ?= 2
# uses the local virtual environment if there is one (see README)
PYTHON ?= $(if $(wildcard .venv/bin/python3),.venv/bin/python3,python3)

all: tests bench

$(MCL_LIB):
	@if [ ! -d "$(MCL_DIR)" ]; then \
		git -c advice.detachedHead=false clone -q --depth 1 --branch $(MCL_VERSION) https://github.com/herumi/mcl.git "$(MCL_DIR)"; \
	fi
	$(MAKE) -C "$(MCL_DIR)" -j4 lib/libmcl.a $(MCL_OPT)

tests: $(SRC) src/tests.c $(HDR) $(MCL_LIB)
	$(CC) $(CFLAGS) -o $@ $(SRC) src/tests.c $(LIBS)

bench: $(SRC) src/bench.c $(HDR) $(MCL_LIB)
	$(CC) $(CFLAGS) -o $@ $(SRC) src/bench.c $(LIBS)

# runs the benchmark, saves its output to results.txt and draws the two graphs
plot: bench
	./bench $(ITERS) $(PAUSE) > results.txt
	$(PYTHON) plot.py results.txt

clean:
	rm -f tests bench

.PHONY: all clean plot