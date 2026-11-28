#!/bin/bash
# criterion.sh -- σύγκριση κριτηρίου αποδοχής κελιού: πλευρά (λάθος) vs διαγώνιος (σωστό).
# Φτιάχνει ένα αντίγραφο του serial/bh.c όπου diagonal = size (χωρίς sqrt(2)),
# το μεταγλωττίζει χωριστά, και τρέχει και τις δύο εκδόσεις 3 φορές σε κάθε γράφο.
# Χρόνος άπωσης = build + com + walk (διάμεσος 3 εκτελέσεων). Σφάλμα = err_Frep_rel.
# Χρήση (από τον βασικό φάκελο του repo):  bash scripts/criterion.sh > results/criterion.csv
set -e

# 1. αντίγραφο του bh.c με το λάθος κριτήριο (το serial/bh.c ΔΕΝ αλλάζει)
sed 's/node->size \* sqrt(2.0)/node->size/' serial/bh.c > /tmp/bh_side.c
if cmp -s serial/bh.c /tmp/bh_side.c; then
  echo "ΣΦΑΛΜΑ: δεν βρέθηκε η γραμμή 'node->size * sqrt(2.0)' στο serial/bh.c" >&2
  exit 1
fi

# 2. compile: σωστή έκδοση και έκδοση με την πλευρά
gcc -O3 -Wall -Istarter -Iserial -o serial/run_serial serial/run_serial.c serial/prob.c serial/attract.c serial/bh.c starter/data.c -lmatio -lm
gcc -O3 -Wall -Istarter -Iserial -o /tmp/run_side serial/run_serial.c serial/prob.c serial/attract.c /tmp/bh_side.c starter/data.c -lmatio -lm

median3() { sort -g | sed -n 2p; }

echo "graph,criterion,t_rep,err_Frep_rel"
for g in k49_norm_10NN com-Amazon coPapersDBLP; do
  for crit in side diagonal; do
    if [ "$crit" = side ]; then prog=/tmp/run_side; else prog=./serial/run_serial; fi
    times=""; err=""
    for r in 1 2 3; do
      line=$($prog data/$g 0.5 16 2>/dev/null | grep "^data/")
      t=$(echo "$line" | awk -F, '{printf "%.4f", $8+$9+$10}')   # build + com + walk
      err=$(echo "$line" | cut -d, -f15)
      times="$times$t\n"
    done
    t_med=$(printf "$times" | median3)
    echo "$g,$crit,$t_med,$err"
  done
done
