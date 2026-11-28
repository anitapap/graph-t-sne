# Graph t-SNE με Barnes–Hut

**Παράλληλα και Διανεμημένα Συστήματα 2026 — Εργασία 1**
Αναστασία-Ιωάννα Παπαλαζάρου · ΑΕΜ 11323

Υπολογισμός μίας κλίσης του t-SNE σε μεγάλους αραιούς γράφους: πιθανότητες $P$
(διχοτόμηση στο $\beta_i$ και συμμετρικοποίηση), έλξη (αραιός × πυκνός),
άπωση και $Z$ με quadtree και Barnes–Hut, κλίση $4(F^{\text{attr}} - F^{\text{rep}})$.
Τέσσερις εκδόσεις: σειριακή, OpenMP, Pthreads, OpenCilk.

- Αναφορά: [`report/report.pdf`](report/report.pdf)
- Εκφώνηση: [`ASSIGNMENT.md`](ASSIGNMENT.md)

## Δομή

| Φάκελος | Περιεχόμενο |
|---|---|
| `serial/` | σειριακή έκδοση: `prob.c` ($\beta$, $P$), `attract.c` (έλξη), `bh.c` (quadtree, κέντρα μάζας, walk), `run_serial.c` |
| `omp/` | ίδια αρχεία με OpenMP, και `direct.c` (άμεσο $O(n^2)$ έναντι Barnes–Hut) |
| `pthreads/` | ίδια αρχεία με Pthreads, και `par.c` (παράλληλος βρόχος με δυναμική κατανομή) |
| `cilk/` | ίδια αρχεία με OpenCilk |
| `starter/` | ανάγνωση των δεδομένων (`data.c`) |
| `results/` | όλες οι μετρήσεις (CSV), οι έλεγχοι συμφωνίας (`check_*.txt`), η πρόβλεψη, τα $\beta$, $F^{\text{attr}}$, $F^{\text{rep}}$, κλίση (`*.bin`) και $Z$ (`*_Z.txt`) |
| `scripts/` | μετρήσεις, σύγκριση αποτελεσμάτων, διαγράμματα |
| `report/` | η αναφορά (LaTeX) και τα σχήματά της |

## Build

```
make            # και οι τέσσερις εκδόσεις και το direct
make serial     # ή: omp, pthreads, cilk, direct
```

Χρειάζονται gcc, matio και OpenCilk 3.0 (το `env/setup.sh` τα εγκαθιστά).
Αν ο compiler του OpenCilk είναι αλλού: `make cilk CILKCC=/path/to/clang`.

## Εκτέλεση

```
./serial/run_serial data/k49_norm_10NN 0.5 16 results/k49        # θ, m, πρόθεμα αρχείων εξόδου
OMP_NUM_THREADS=4 ./omp/run_omp           data/com-Amazon 0.5 16
NTHREADS=4        ./pthreads/run_pthreads data/com-Amazon 0.5 16
CILK_NWORKERS=4   ./cilk/run_cilk         data/com-Amazon 0.5 16
OMP_NUM_THREADS=4 ./omp/direct data/k49_norm_10NN > results/direct_vs_bh.csv
```

Κάθε εκτέλεση τυπώνει στο stderr τους χρόνους ανά φάση και τα σφάλματα απέναντι
στο reference, και στο stdout μία γραμμή CSV. Με πρόθεμα, γράφει και τα
`<πρόθεμα>_{beta,Fattr,Frep,grad}.bin` και `<πρόθεμα>_Z.txt`.

## Αναπαραγωγή μετρήσεων και διαγραμμάτων

| Αρχείο | Πώς φτιάχνεται |
|---|---|
| `results/serial.csv`, `omp.csv`, `pthreads.csv`, `cilk.csv` | `bash scripts/run_measurements.sh` |
| `results/leaf_capacity.csv` | `bash scripts/run_measurements.sh leaf` |
| `results/criterion.csv` | `bash scripts/criterion.sh > results/criterion.csv` |
| `results/direct_vs_bh.csv` | `OMP_NUM_THREADS=4 ./omp/direct data/k49_norm_10NN` |
| `results/check_*.txt` | `python3 scripts/compare.py results/k49 results/omp4_k49` (και αντίστοιχα) |
| `report/figures/serial_phases.pdf` | `python3 scripts/plot_serial_phases.py results/serial.csv report/figures/serial_phases.pdf` |
| `report/figures/leaf_capacity.pdf` | `python3 scripts/plot_leaf_capacity.py results/leaf_capacity.csv report/figures/leaf_capacity.pdf` |
| `report/figures/speedup_*.pdf` | `python3 scripts/plot_scaling.py results report/figures` |

Αναφορά: `cd report && pdflatex report.tex && pdflatex report.tex`.

Μηχάνημα των μετρήσεων: GitHub Codespace, AMD EPYC 7763 (2 φυσικοί πυρήνες × 2
νήματα υλικού), 15 GiB RAM, gcc 13.3.0 `-O3`, OpenCilk 3.0.0 `clang -O3`.
