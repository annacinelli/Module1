CC = gcc
CFLAGS = -Wall -Wextra -O3 -Iinclude
# Opzionale: make NATIVE=1 (compilare sul nodo di calcolo compatibile)
ifeq ($(NATIVE),1)
CFLAGS += -march=native
endif
LDLIBS = -lm
SRC = src/ising.c src/geometry.c src/random.c src/pcg32min.c
HEADERS = $(wildcard include/*.h)
.PHONY: all clean help run-main run-tau_exp_main
.DEFAULT_GOAL := help
all: main epsilon_main tau_exp_main generate_params
main: main.c $(SRC) src/utils.c $(HEADERS)
	$(CC) $(CFLAGS) $(filter %.c,$^) $(LDLIBS) -o $@
epsilon_main: epsilon_main.c $(SRC) $(HEADERS)
	$(CC) $(CFLAGS) $(filter %.c,$^) $(LDLIBS) -o $@
tau_exp_main: tau_exp_main.c $(SRC) $(HEADERS)
	$(CC) $(CFLAGS) $(filter %.c,$^) $(LDLIBS) -o $@
generate_params: generate_params.c src/utils.c $(HEADERS)
	$(CC) $(CFLAGS) $(filter %.c,$^) $(LDLIBS) -o $@
run-main: main
	./main $(L) $(BETA)
run-tau_exp_main: tau_exp_main
	./tau_exp_main $(L) $(EPSILON) $(SWEEPS) $(SEED)
clean:
	rm -f main epsilon_main tau_exp_main generate_params *.o
help:
	@echo 'make all | make epsilon_main | make tau_exp_main | make main | make generate_params'
	@echo 'make NATIVE=1 epsilon_main (opzionale; make -B per ricompilare)'
.PHONY: test-incremental
test-incremental: test/test_incremental.c $(SRC) $(HEADERS)
	$(CC) $(CFLAGS) $(filter %.c,$^) $(LDLIBS) -o test_incremental
	./test_incremental
	rm -f test_incremental
