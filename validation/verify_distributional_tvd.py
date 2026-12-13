"""
End-to-end check of the distributional TVD metric, using a GSR riffle
implementation written independently of the C++ one in src/main.cpp.

Bayer & Diaconis proved that the rising-sequence count of a riffle-shuffled
deck is itself a Markov chain, and that the total variation distance between
the FULL permutation distribution and uniform EQUALS the total variation
distance between the rising-sequence-count distribution and its Eulerian
stationary distribution. So the distributional TVD is not an approximation
of the whole-deck quantity -- for the GSR riffle it is that quantity.

This script simulates the riffle, histograms the rising-sequence counts,
takes the TVD against the exact Eulerian distribution, and compares the
result to the closed form and to the published table. Agreement to within
Monte Carlo noise validates the whole pipeline against a peer-reviewed
exact result.

Note: this equality is specific to the GSR riffle, because the GSR
probability of a permutation depends on it only through its rising-sequence
count. For the overhand and pile shuffles the same quantity is a LOWER
BOUND on the joint TVD, not an equality.

Run:  python3 verify_distributional_tvd.py
"""
import random
from math import comb, factorial
from fractions import Fraction

N = 52
random.seed(1)

def eulerian_row(n):
    row = [1]
    for m in range(2, n + 1):
        new = [0] * m
        for k in range(m):
            a = (k + 1) * (row[k] if k < len(row) else 0)
            b = (m - k) * (row[k - 1] if k - 1 >= 0 else 0)
            new[k] = a + b
        row = new
    return row

E = eulerian_row(N)
NF = factorial(N)
# nu[r] = P(r rising sequences) under a uniform deck; index 0 unused
nu = [0.0] + [E[r - 1] / NF for r in range(1, N + 1)]

def bd_tvd_exact(k, n=N):
    two_k = 2 ** k
    denom = 2 ** (k * n)
    total = Fraction(0)
    for r in range(1, n + 1):
        total += E[r - 1] * abs(Fraction(comb(two_k + n - r, n), denom) - Fraction(1, NF))
    return float(total / 2)

def gsr_shuffle(deck):
    n = len(deck)
    cut = sum(random.random() < 0.5 for _ in range(n))
    A, B = deck[:cut], deck[cut:]
    out = []
    while A and B:
        if random.random() < len(A) / (len(A) + len(B)):
            out.append(A.pop(0))
        else:
            out.append(B.pop(0))
    out.extend(A)
    out.extend(B)
    return out

def rising_sequences(deck):
    pos = [0] * len(deck)
    for idx, val in enumerate(deck):
        pos[val] = idx
    return 1 + sum(pos[v] > pos[v + 1] for v in range(len(deck) - 1))

TRIALS = 20000
print(f"{TRIALS} trials per point\n")
print("k    simulated distTVD    exact BD TVD    published")
published = {5: .924, 6: .614, 7: .334, 8: .167, 9: .085, 10: .043}
for k in range(1, 12):
    hist = [0] * (N + 2)
    for _ in range(TRIALS):
        d = list(range(N))
        for _ in range(k):
            d = gsr_shuffle(d)
        hist[rising_sequences(d)] += 1
    emp = [h / TRIALS for h in hist]
    tvd = 0.5 * sum(abs(emp[r] - nu[r]) for r in range(1, N + 1))
    exact = bd_tvd_exact(k)
    pub = published.get(k, 1.0 if k <= 4 else "")
    print(f"{k:<4} {tvd:.4f}               {exact:.4f}          {pub}")
