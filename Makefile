CC ?= cc
CFLAGS ?= -std=c99 -O2 -Wall -Wextra -Iinclude
LDFLAGS ?= -lm

SRC := $(wildcard src/*.c)
OBJ := $(SRC:.c=.o)

LIB := libns3d.a

.PHONY: all clean test examples

all: $(LIB)

$(LIB): $(OBJ)
	ar rcs $@ $(OBJ)

src/%.o: src/%.c src/ns3d_internal.h include/ns3d.h
	$(CC) $(CFLAGS) -c $< -o $@

examples: $(LIB)
	$(CC) $(CFLAGS) examples/duct_rotor_demo.c -L. -lns3d $(LDFLAGS) -o examples/duct_rotor_demo

TESTS := tests/test_dense_small tests/test_divergence_free tests/test_poisson_manufactured

test: $(LIB) $(TESTS)
	@for t in $(TESTS); do echo "== $$t =="; ./$$t || exit 1; done
	@echo "all tests passed"

tests/%: tests/%.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lns3d $(LDFLAGS) -o $@

clean:
	rm -f src/*.o $(LIB) examples/duct_rotor_demo $(TESTS)
