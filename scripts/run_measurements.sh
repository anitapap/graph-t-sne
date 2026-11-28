#!/bin/bash
# run_measurements.sh -- ξαναπαράγει τα CSV των μετρήσεων στο results/.
#
#   bash scripts/run_measurements.sh            όλα (σειριακό + 3 μοντέλα)
#   bash scripts/run_measurements.sh serial     μόνο ένα από: serial omp pthreads cilk leaf
#
# Κάθε μέτρηση γίνεται 5 φορές (τα διαγράμματα παίρνουν τον διάμεσο).
# Νήματα p = 1, 2, 4, 8. Παράμετροι: θ = 0.5, m = 16 (u = 10 από τα δεδομένα).
# Πριν: make
set -e
GRAPHS="k49_norm_10NN com-Amazon coPapersDBLP"
REPS=5
THREADS="1 2 4 8"
HEADER="graph,n,nnz,theta,m,t_P,t_attr,t_build,t_com,t_walk,t_grad,t_total,err_beta,err_Fattr,err_Frep_rel,err_Z_rel"
what=${1:-all}

if [ "$what" = all ] || [ "$what" = serial ]; then
  echo "$HEADER" > results/serial.csv
  for g in $GRAPHS; do for r in $(seq $REPS); do
    ./serial/run_serial data/$g 0.5 16 2>/dev/null >> results/serial.csv
  done; done
  echo "results/serial.csv"
fi

# $1 = μοντέλο, $2 = εκτελέσιμο, $3 = μεταβλητή περιβάλλοντος για τα νήματα
parallel() {
  echo "model,p,$HEADER" > results/$1.csv
  for p in $THREADS; do for g in $GRAPHS; do for r in $(seq $REPS); do
    env $3=$p $2 data/$g 0.5 16 2>/dev/null >> results/$1.csv
  done; done; done
  echo "results/$1.csv"
}
if [ "$what" = all ] || [ "$what" = omp ];      then parallel omp      ./omp/run_omp             OMP_NUM_THREADS; fi
if [ "$what" = all ] || [ "$what" = pthreads ]; then parallel pthreads ./pthreads/run_pthreads   NTHREADS;        fi
if [ "$what" = all ] || [ "$what" = cilk ];     then parallel cilk     ./cilk/run_cilk           CILK_NWORKERS;   fi

# Μέγεθος φύλλου (σειριακό, 3 επαναλήψεις ανά m). Δεν τρέχει με το "all": είναι αργό.
if [ "$what" = leaf ]; then
  echo "$HEADER" > results/leaf_capacity.csv
  for g in $GRAPHS; do for m in 1 2 4 8 16 32 64 128; do for r in 1 2 3; do
    ./serial/run_serial data/$g 0.5 $m 2>/dev/null >> results/leaf_capacity.csv
  done; done; done
  echo "results/leaf_capacity.csv"
fi
