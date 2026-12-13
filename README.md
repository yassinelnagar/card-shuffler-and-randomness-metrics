# Card Shuffling and Randomness Metrics

> **Active research project.** This is the simulation and analysis code behind a
> paper in preparation on randomness-metric disagreement in digital shuffling
> algorithms. The code is complete and validated against published exact
> results; the write-up is in progress. Findings below are current as of the
> run in `results/`, and the limitations section states what is still open.

A C++ harness that simulates four card-shuffling algorithms and measures how
random the resulting deck is under seven different criteria — then checks
whether those criteria agree with each other.

They do not. A deck can satisfy every metric in standard use while remaining
provably far from uniform, and the disagreements are systematic rather than
noise: they follow from what class of structure each metric is built to detect.

---

## Research status

The work addresses a question raised by the disagreement in the literature over
how many riffle shuffles randomize a deck — seven by the Bayer-Diaconis total
variation criterion, six by the Trefethen information-theoretic one. That
disagreement turns on metric choice rather than on the shuffle itself, which
raises the question of how far metric choice can be pushed before two criteria
return opposite verdicts on the same deck.

| | |
|---|---|
| **Status** | Code complete and validated; paper in preparation |
| **Target venues** | arXiv (cs.DS / stat.CO), then a peer-reviewed journal |
| **Validated against** | Bayer & Diaconis (1992), exact Table 1 values |
| **Still open** | Full-scale production run, parameter sensitivity sweep, empirical error bars |

This repository is the complete computational component. It is not a snapshot
of a finished study — the analysis is ongoing, and the conclusions recorded
here are those the current code and run support.

---

## What it measures

Four shuffles, for shuffle counts 1 through 15, 10,000 Monte Carlo trials per
data point:

| Algorithm | Model | Role |
|---|---|---|
| **Fisher-Yates** (Durstenfeld variant) | Uniform permutation in one pass | Control — should be random at n=1 |
| **Riffle** | Gilbert-Shannon-Reeds, Binomial(52, ½) cut | The one with exact published theory to check against |
| **Overhand** | Geometric packet sizes, mean 4 cards | Known to mix very slowly |
| **Pile** | Deterministic deal into N piles, random collection order | Default N=7 |

Seven metrics, each with the value a uniformly random 52-card deck takes:

| Metric | Random-deck target | Detects |
|---|---|---|
| Distributional TVD | 0 | Whole-permutation distance (see below) |
| Mean marginal TVD | 0 | Per-card position distribution |
| Shannon entropy | log₂52 ≈ 5.7004 bits | Per-card position uncertainty |
| Mean per-card chi-squared | 51 (its degrees of freedom) | Per-card uniformity |
| Rising sequences | (n+1)/2 = 26.5 | Card ordering |
| Descent count + 1 | 26.5 | Card ordering, inverse-free |
| Monotone run count | (2n−1)/3 ≈ 34.33 | Direction changes |

Plus two things that are not metrics but bound them: a **Monte Carlo noise
floor**, below which no measurement can resolve anything at a given trial
count, and a **state-space counting bound**, which is a hard lower bound on TVD
derived from how many orderings an algorithm can reach at all.

---

## Why distributional TVD is the strict one

Six of the seven metrics are marginal or averaged — they ask whether one aspect
of the deck looks right on average. The whole-permutation question is stricter,
and marginal statistics converge to their targets before the joint distribution
does.

Bayer & Diaconis proved that for the GSR riffle the rising-sequence count is
itself a Markov chain, and that the total variation distance between the full
permutation distribution and uniform **equals** the TVD between the
rising-sequence-count distribution and its Eulerian stationary distribution. So
`dist_tvd` is not an approximation of the whole-deck quantity — for the riffle,
it is that quantity.

That equality is specific to the GSR riffle, because GSR probability depends on
a permutation only through its rising-sequence count. For the overhand and pile
shuffles the same number is a **lower bound** on the joint TVD, not an equality.

---

## Validation

The riffle implementation reproduces the exact table from Bayer & Diaconis
(1992), which is the main evidence that the harness is correct:

| Shuffles | Simulated | Published |
|---|---|---|
| 5 | 0.9228 | 0.924 |
| 6 | 0.6166 | 0.614 |
| 7 | 0.3281 | 0.334 |
| 8 | 0.1799 | 0.167 |
| 9 | 0.0743 | 0.085 |
| 10 | 0.0496 | 0.043 |

Beyond n≈11 the simulated values flatten at the Monte Carlo noise floor
(≈0.0122 at 10,000 trials) while the exact curve keeps falling — the expected
behaviour when a measurement runs out of resolution, not a divergence.

Three further checks, all in `validation/`:

- **Rising sequences obey the 2^k bound.** After k GSR shuffles a deck has at
  most 2^k rising sequences. Measured: 2.000, 4.000, 7.944, 14.079 for k=1..4,
  sitting exactly on the ceiling.
- **The overhand shuffle matches a hand trace.** Five fixed-packet cases on a
  6-card deck, including the round trip: two passes with identical packet
  boundaries return the deck to its starting order.
- **The Eulerian closed form is computed two ways.** `src/validation.h` uses
  `lgamma` to stay inside double range; `validation/verify_eulerian_table.py`
  redoes it in exact rational arithmetic with Python big integers.

Fisher-Yates sits at the noise floor on every metric at every shuffle count,
with a counting bound of 0 throughout, which is what a correct control looks
like.

---

## Results

Three ways a randomness verdict can be wrong, one per row of the run log in
`results/run_10000_trials.txt`:

**Unreachability.** Pile shuffle with 7 piles makes exactly 7! = 5,040 distinct
outcomes per pass, because the deal is deterministic and only the collection
order is random. By n=9 all seven metrics are indistinguishable from the
Fisher-Yates control — by measurement the deck is random. But 5,040ⁿ does not reach 52!
until n ≈ 19, so at n=15 the deck has reached 10^55.5 of 10^67.9 orderings and
its true TVD is at least 0.9999999999996. Every metric agrees, and every metric
is wrong.

**Reachability without uniformity.** The riffle reaches every ordering from n=6
(2⁶ = 64 > 52, so the counting bound drops to zero) but its measured
distributional TVD is still 0.617 there. Reaching all states and weighting them
correctly are different things, and the counting bound goes silent exactly when
the interesting part begins.

**Equal reachability, unequal mixing.** Riffle and overhand have almost
identical state-space curves — one binary choice per card versus one per gap
between cards, 2⁵² against 2⁵¹ — and both effectively saturate by n=5. Counting
rates them equivalent. Measurement rates them opposite: riffle converges around
n=11–12, overhand has not converged by n=15.

**Two metrics, same deck, opposite verdicts.** At pile n=1, rising sequences
reads 26.48 against a target of 26.5 — apparently perfect. The descent count
reads exactly 7.000, with zero variance across all 10,000 trials. Both are
descent-based statistics with the same mean on a random deck; they disagree
completely on a deck that is provably in one of 5,040 states. Zero variance in a
randomness statistic is a direct demonstration of determinism.

**Overhand parity.** Distributional TVD alternates with the parity of the
shuffle count — 0.033 at n=11 against 0.200 at n=12, across seven consecutive
pairs. Each overhand pass reverses packet order, so even passes partially undo
odd ones; the round-trip test in `validation/verify_overhand.cpp` shows the
mechanism directly. Rising sequences, descents and distributional TVD all see
it. Marginal TVD, entropy, chi-squared and monotone runs are perfectly monotone
and miss it entirely.

---

## Build and run

Requires a C++17 compiler with pthreads. The trial loop is parallelised across
available cores.

```bash
make            # builds bin/shuffle
make run        # runs the full sweep
```

Or directly:

```bash
g++ -O3 -std=c++17 -pthread -o shuffle src/main.cpp
./shuffle
```

On Windows with MinGW, `-pthread` is required or the build fails to link, and
`-O3` matters a great deal for runtime.

This writes one CSV per algorithm into the working directory:
`FisherYates_results.csv`, `Riffle_results.csv`, `Overhand_results.csv`,
`Pile7_results.csv`.

### Figures

```bash
pip install -r requirements.txt
python3 tools/plot_results.py      # run from the directory holding the CSVs
```

Produces six figures as both PDF and PNG: metrics per algorithm, algorithms per
metric, shuffles-to-convergence, the Bayer-Diaconis validation plot, reachable
state space, and parameter sensitivity.

Convergence in the third figure is defined as the first shuffle count at which a
metric enters the Fisher-Yates control band (mean ± 3 SD across all tested
counts), rather than an arbitrary percentage rule — the control is uniformly
random by construction, so its spread is each metric's resolution limit. Bars
are hatched where the counting bound proves the verdict wrong at that point.

### Validation suite

```bash
make validate
```

### Sensitivity sweep

Two modelling choices have no measured-human data behind them: the overhand
packet parameter and the pile count. Set `RUN_SENSITIVITY = true` in `main()` to
sweep both. This adds 72 configurations on top of the main run, so start at a
reduced trial count.

---

## Project structure

```
src/
  main.cpp                        shuffle algorithms, metrics, threaded runner, CSV output
  validation.h                    rising sequences, Eulerian distribution, distributional
                                  TVD, exact Bayer-Diaconis reference, noise floor,
                                  state-space counting
tools/
  plot_results.py                 reads the CSVs, writes six figures
validation/
  verify_overhand.cpp             hand-checkable 6-card trace of the overhand shuffle
  verify_eulerian_table.py        exact-arithmetic reproduction of the published table
  verify_rising_sequences.py      rising sequences vs descents, against the 2^n bound
  verify_distributional_tvd.py    independent GSR implementation, end to end
results/
  run_10000_trials.txt            console output from a 10,000-trial run
```

---

## Known limitations

- **Distributional TVD equals the joint TVD only for the GSR riffle.** For
  overhand and pile it is a lower bound. A pile value at the noise floor does
  not mean the deck is jointly random — the counting bound says it is not.
- **The overhand packet parameter (0.25, mean packet 4) and the pile count (7)
  are not derived from measured human shuffling.** The sensitivity sweep exists
  to test whether conclusions survive varying them, and has not yet been run at
  full trial count. A reduced run suggested pile results are strongly
  dependent on pile count, so "pile converges quickly" should be read as a
  statement about 7 piles specifically.
- **The pile shuffle's deal is deterministic.** A variant with randomised
  dealing would have a much larger state space and is not implemented.
- **The state-space bound for the overhand is an upper bound on outcomes per
  pass** (2⁵¹ from the packet-boundary choices), so the TVD lower bound derived
  from it is conservative.
- **Results are single runs, not batched.** The noise floor is computed
  analytically rather than from repeated batches, so no empirical error bars
  are reported.
- **Monotone run count is not the Wald-Wolfowitz runs test**, which is defined
  on a dichotomised sequence. It is named accordingly in the code and output.

---

## References

- Bayer, D. & Diaconis, P. (1992). Trailing the dovetail shuffle to its lair.
  *Annals of Applied Probability*, 2(2), 294–313.
- Pemantle, R. (1989). Randomization time for the overhand shuffle.
  *Journal of Theoretical Probability*, 2, 37–49.
- Trefethen, L. N. & Trefethen, L. M. (2000). How many shuffles to randomize a
  deck of cards? *Proceedings of the Royal Society A*, 456, 2561–2568.
- Knuth, D. E. *The Art of Computer Programming*, Vol. 2, §3.4.2 — the
  Fisher-Yates/Durstenfeld shuffle.
- Diaconis, P., Fill, J. A. & Pitman, J. (1992). Analysis of top-to-random
  shuffles. *Combinatorics, Probability and Computing*, 1, 135–155.

---

## License

MIT — see [LICENSE](LICENSE).
