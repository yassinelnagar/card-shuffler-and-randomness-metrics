"""
Independent check of the Eulerian / Bayer-Diaconis machinery used in
src/validation.h, computed here in exact rational arithmetic with Python
big integers rather than in floating point.

Bayer & Diaconis (1992) give the exact total variation distance between a
52-card deck after k GSR riffle shuffles and the uniform distribution:

    k :  1  2  3  4    5     6     7     8     9    10
  TVD :  1  1  1  1  .924  .614  .334  .167  .085  .043

If this script reproduces those numbers, the closed form implemented in
validation.h (which uses lgamma to stay inside double range) is correct.

Run:  python3 verify_eulerian_table.py
"""
from math import comb, factorial
from fractions import Fraction

N = 52

# ---- Eulerian numbers <n,d> = number of permutations of n with d descents ----
def eulerian_row(n):
    row = [1]  # n=1: <1,0> = 1
    for m in range(2, n + 1):
        new = [0] * m
        for k in range(m):
            a = (k + 1) * (row[k] if k < len(row) else 0)
            b = (m - k) * (row[k - 1] if k - 1 >= 0 else 0)
            new[k] = a + b
        row = new
    return row  # row[d] = <n,d>, d = 0..n-1

E = eulerian_row(N)
assert sum(E) == factorial(N), "Eulerian row must sum to n!"
print(f"Eulerian row for n={N}: sums to n! OK")

# A permutation has r rising sequences iff its inverse has r-1 descents,
# so the number of permutations with r rising sequences is <n, r-1>.

# ---- Bayer-Diaconis exact: P_k(pi) = C(2^k + n - r, n) / 2^(kn) ----
# TVD = 0.5 * sum_r  A(n,r) * | C(2^k+n-r, n)/2^(kn) - 1/n! |
def bd_tvd(k, n=N):
    two_k = 2 ** k
    denom = 2 ** (k * n)
    nfact = factorial(n)
    total = Fraction(0)
    for r in range(1, n + 1):
        A = E[r - 1]                                   # perms with r rising sequences
        p = Fraction(comb(two_k + n - r, n), denom)    # P_k of each such permutation
        total += A * abs(p - Fraction(1, nfact))
    return float(total / 2)

print("\nk   computed    published (Bayer-Diaconis 1992)")
published = {5: .924, 6: .614, 7: .334, 8: .167, 9: .085, 10: .043}
for k in range(1, 13):
    v = bd_tvd(k)
    pub = published.get(k, 1.0 if k <= 4 else None)
    print(f"{k:<3} {v:.4f}      {pub if pub is not None else ''}")
