"""
Checks that "rising sequences" is being counted the way Bayer & Diaconis
define it, and not confused with the count of left-to-right descents.

Cards v and v+1 belong to the same rising sequence iff v appears BEFORE
v+1 in the deck, which requires inverting the permutation first:

    rising sequences = 1 + #{ v : position(v) > position(v+1) }

Counting descents instead -- #{ i : deck[i] < deck[i-1] } + 1 -- gives a
statistic with the same mean (26.5) on a uniformly random deck, so the two
look identical if you only check the average. They diverge sharply on a
partly shuffled deck.

The test: after k GSR riffle shuffles from a sorted deck, the number of
rising sequences is AT MOST 2^k. One shuffle can produce at most 2, two
shuffles at most 4, and so on. Descents obey no such bound and sit near 14
after a single shuffle. Only the rising-sequence version connects to the
Bayer-Diaconis theory.

Run:  python3 verify_rising_sequences.py
"""
import random

N = 52
random.seed(0)

def gsr_shuffle(deck):
    """One GSR riffle: binomial cut, drop with probability proportional to pile size."""
    n = len(deck)
    cut = sum(random.random() < 0.5 for _ in range(n))   # Binomial(n, 1/2)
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

def descents_plus_one(deck):
    """The statistic that is easy to mistake for rising sequences."""
    return 1 + sum(deck[i] < deck[i - 1] for i in range(1, len(deck)))

def rising_sequences(deck):
    """The Bayer-Diaconis definition, via the inverted permutation."""
    pos = [0] * len(deck)
    for idx, val in enumerate(deck):
        pos[val] = idx
    return 1 + sum(pos[v] > pos[v + 1] for v in range(len(deck) - 1))

print("k   descents+1   true RS    max possible RS (2^k)")
for k in range(1, 8):
    dsum = rsum = 0
    trials = 3000
    for _ in range(trials):
        d = list(range(N))
        for _ in range(k):
            d = gsr_shuffle(d)
        dsum += descents_plus_one(d)
        rsum += rising_sequences(d)
    print(f"{k}   {dsum/trials:8.3f}   {rsum/trials:8.3f}   {min(2**k, N)}")
