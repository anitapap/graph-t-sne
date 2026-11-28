# Χτίζει και τις τέσσερις εκδόσεις και το direct O(n^2).
#   make            όλα
#   make serial     μόνο το σειριακό (ομοίως: omp, pthreads, cilk, direct)
#   make clean      σβήνει τα εκτελέσιμα
CC       = gcc
CILKCC  ?= /opt/opencilk-3.0.0/bin/clang
CFLAGS  ?= -O3 -Wall
LIBS     = -lmatio -lm
DATA     = starter/data.c

all: serial omp pthreads cilk direct

serial:   serial/run_serial
omp:      omp/run_omp
pthreads: pthreads/run_pthreads
cilk:     cilk/run_cilk
direct:   omp/direct

serial/run_serial: serial/*.c serial/*.h $(DATA)
	$(CC) $(CFLAGS) -Istarter -Iserial -o $@ serial/run_serial.c serial/prob.c serial/attract.c serial/bh.c $(DATA) $(LIBS)

omp/run_omp: omp/run_omp.c omp/prob.c omp/attract.c omp/bh.c omp/*.h $(DATA)
	$(CC) $(CFLAGS) -fopenmp -Istarter -Iomp -o $@ omp/run_omp.c omp/prob.c omp/attract.c omp/bh.c $(DATA) $(LIBS)

omp/direct: omp/direct.c omp/bh.c omp/bh.h $(DATA)
	$(CC) $(CFLAGS) -fopenmp -Istarter -Iomp -o $@ omp/direct.c omp/bh.c $(DATA) $(LIBS)

pthreads/run_pthreads: pthreads/*.c pthreads/*.h $(DATA)
	$(CC) $(CFLAGS) -pthread -Istarter -Ipthreads -o $@ pthreads/run_pthreads.c pthreads/prob.c pthreads/attract.c pthreads/bh.c pthreads/par.c $(DATA) $(LIBS)

cilk/run_cilk: cilk/*.c cilk/*.h $(DATA)
	$(CILKCC) $(CFLAGS) -fopencilk -Istarter -Icilk -o $@ cilk/run_cilk.c cilk/prob.c cilk/attract.c cilk/bh.c $(DATA) $(LIBS)

clean:
	rm -f serial/run_serial omp/run_omp omp/direct pthreads/run_pthreads cilk/run_cilk

.PHONY: all serial omp pthreads cilk direct clean
