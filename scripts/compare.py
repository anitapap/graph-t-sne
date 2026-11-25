"""Σύγκριση δύο σετ αποτελεσμάτων (.bin): μέγιστη σχετική διαφορά ανά πίνακα και στο Z.
Μόνο καθαρή Python, χωρίς numpy.
 
Χρήση: python3 scripts/compare.py results/k49 results/omp4_k49
"""
import sys
from array import array
 
 
def load(path):
    a = array("d")                       # πίνακας από double (8 bytes ο καθένας)
    with open(path, "rb") as f:
        a.frombytes(f.read())
    return a
 
 
a, b = sys.argv[1], sys.argv[2]
for name in ["beta", "Fattr", "Frep", "grad"]:
    x = load(f"{a}_{name}.bin")
    y = load(f"{b}_{name}.bin")
    if len(x) != len(y):
        sys.exit(f"{name}: διαφορετικό μέγεθος ({len(x)} και {len(y)})")
    scale = max(max(abs(v) for v in x), 1e-300)
    diff = max(abs(u - v) for u, v in zip(x, y))
    print(f"{name:6s} max|diff|/max|x| = {diff / scale:.2e}")
 
za = float(open(f"{a}_Z.txt").read())
zb = float(open(f"{b}_Z.txt").read())
print(f"Z      rel diff = {abs(za - zb) / za:.2e}")
 