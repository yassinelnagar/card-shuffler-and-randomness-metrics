#ifndef VALIDATION_H
#define VALIDATION_H

#include <vector>
#include <cmath>
#include <deque>

// ============================================================
//  RISING SEQUENCES — CORRECT DEFINITION
//
//  A rising sequence is a maximal set of consecutively-VALUED
//  cards that appear in increasing POSITION order in the deck
//  (they need not be adjacent). Cards v and v+1 belong to the
//  same rising sequence iff v appears before v+1.
//
//      rising sequences = 1 + #{ v : position(v) > position(v+1) }
//
//  This is NOT the same as counting descents in the deck read
//  left-to-right. Descents count where deck[i] < deck[i-1];
//  rising sequences invert the permutation first. Both average
//  ~26.5 under a uniform deck, but they differ sharply for a
//  partially-shuffled one:
//
//      after k GSR riffle shuffles, rising sequences <= 2^k
//
//  (1 shuffle can produce at most 2 rising sequences, 2 shuffles
//  at most 4, and so on). Descents obey no such bound — they sit
//  near 14 after a single shuffle. Only the rising-sequence
//  version connects to Bayer-Diaconis theory.
// ============================================================
double compute_rising_sequences(const deck& d){
    int n = static_cast<int>(d.Deck.size());
    std::vector<int> pos(n, 0);
    for(int i = 0; i < n; i++){
        pos[d.Deck.at(i).get_overall_value()] = i;
    }
    int breaks = 0;
    for(int v = 0; v < n - 1; v++){
        if(pos[v] > pos[v+1]) breaks++;
    }
    return breaks + 1;
}

// ============================================================
//  DESCENT COUNT — the previous "rising sequences" computation,
//  kept under its accurate name. Still a valid permutation
//  statistic, just not the Bayer-Diaconis one.
// ============================================================
double compute_descents(const deck& d){
    int descents = 0;
    for(int j = 1; j < static_cast<int>(d.Deck.size()); j++){
        if(d.Deck.at(j).get_overall_value() < d.Deck.at(j-1).get_overall_value()){
            descents++;
        }
    }
    return descents + 1;
}

// ============================================================
//  EULERIAN DISTRIBUTION
//
//  A(n,k) = number of permutations of n items with k descents.
//  The number of permutations with r rising sequences is A(n,r-1).
//  Under a uniformly random deck, the rising-sequence count has
//  distribution nu(r) = A(n,r-1) / n!  -- this is the exact
//  stationary distribution Bayer-Diaconis converge to.
//
//  A(n,k) for n=52 overflows every fixed-width integer type, so
//  the recurrence is applied in ALREADY-NORMALISED form:
//      a(n,k) = [ (k+1)a(n-1,k) + (n-k)a(n-1,k-1) ] / n
//  every value stays in [0,1] and the row sums to 1.
//
//  Returns a vector indexed 1..n where [r] = P(r rising sequences).
//  Index 0 is unused (zero rising sequences is impossible).
// ============================================================
std::vector<double> eulerian_distribution(int n){
    std::vector<double> row(1, 1.0);          // n=1: a(1,0)=1
    for(int m = 2; m <= n; m++){
        std::vector<double> next(m, 0.0);
        for(int k = 0; k < m; k++){
            double a = (k + 1) * ((k < static_cast<int>(row.size())) ? row[k] : 0.0);
            double b = (m - k) * ((k >= 1) ? row[k-1] : 0.0);
            next[k] = (a + b) / m;
        }
        row = next;
    }
    // row[d] = P(d descents); rising sequences r = d + 1
    std::vector<double> nu(n + 1, 0.0);
    for(int r = 1; r <= n; r++) nu[r] = row[r-1];
    return nu;
}

// ============================================================
//  DISTRIBUTIONAL TVD  (the strict, Bayer-Diaconis-equivalent metric)
//
//  Bayer-Diaconis proved the rising-sequence count is itself a
//  Markov chain, and that the total variation distance between
//  the FULL permutation distribution and uniform is EQUAL to the
//  TVD between the rising-sequence-count distribution and its
//  Eulerian stationary distribution. So this single number is
//  the real "how random is the whole deck" quantity — not a
//  marginal approximation of it.
//
//  Takes an empirical histogram of rising-sequence counts
//  (hist[r] = how many trials gave r rising sequences) and the
//  theoretical Eulerian distribution.
// ============================================================
double compute_distributional_tvd(const std::vector<double>& hist,
                                    const std::vector<double>& eulerian,
                                    int trials){
    double tvd = 0.0;
    for(size_t r = 1; r < eulerian.size(); r++){
        double empirical = (r < hist.size()) ? hist[r] / trials : 0.0;
        tvd += std::abs(empirical - eulerian[r]);
    }
    return 0.5 * tvd;
}

// ============================================================
//  EXACT BAYER-DIACONIS TVD  (theoretical reference, no simulation)
//
//  After k GSR riffle shuffles of an ordered n-card deck, every
//  permutation with r rising sequences has probability
//      P_k = C(2^k + n - r, n) / 2^(kn)
//  so
//      TVD = 0.5 * sum_r A(n,r) * | P_k - 1/n! |
//          = 0.5 * sum_r a(n,r-1) * | n! C(2^k+n-r, n) / 2^(kn) - 1 |
//
//  The n! and the binomial's n! cancel, leaving
//      n! C(m,n) / 2^(kn) = m! / (m-n)! / 2^(kn)
//  which is computed via lgamma to avoid overflow.
//
//  For n=52 this reproduces the published Table 1 of Bayer &
//  Diaconis (1992): k=5..10 gives .924 .614 .334 .167 .085 .043
//  Use it to validate the riffle implementation — simulated
//  distributional TVD should track these values.
// ============================================================
double bayer_diaconis_exact_tvd(int k, int n = 52){
    std::vector<double> nu = eulerian_distribution(n);
    double two_k = std::pow(2.0, k);
    double log_denom = static_cast<double>(k) * n * std::log(2.0);
    double tvd = 0.0;
    for(int r = 1; r <= n; r++){
        double m = two_k + n - r;
        if(m < n){                 // C(m,n)=0: this r is unreachable after k
            tvd += nu[r] * 1.0;    // |0 - 1| = 1, contributes its full mass
            continue;
        }
        double log_term = std::lgamma(m + 1.0) - std::lgamma(m - n + 1.0) - log_denom;
        tvd += nu[r] * std::abs(std::exp(log_term) - 1.0);
    }
    return 0.5 * tvd;
}

// ============================================================
//  MONTE CARLO NOISE FLOOR
//
//  With a finite number of trials, an empirical distribution
//  never matches its target exactly, so TVD bottoms out above
//  zero even for a perfectly random shuffle. For a distribution
//  with probabilities p_i estimated from N trials,
//      E|p_hat - p| ~ sqrt( 2 p (1-p) / (pi N) )
//  Summing and halving gives the expected floor. Any measured
//  TVD at or below this is indistinguishable from perfect.
//  The floor shrinks as 1/sqrt(N): quadrupling trials halves it.
// ============================================================
double distributional_tvd_noise_floor(const std::vector<double>& target, int trials){
    const double PI = 3.14159265358979323846;   // M_PI is not standard C++
    double s = 0.0;
    for(size_t i = 0; i < target.size(); i++){
        double p = target[i];
        if(p > 0.0) s += std::sqrt(2.0 * p * (1.0 - p) / (PI * trials));
    }
    return 0.5 * s;
}

// ============================================================
//  REACHABLE STATE SPACE
//
//  A shuffle can only output as many distinct decks as it makes
//  distinct random choices. If after k passes an algorithm can
//  reach at most |S| of the n! orderings, then no matter how
//  those are weighted,
//
//      TVD  >=  1 - |S| / n!
//
//  because the (n! - |S|) unreachable orderings each carry
//  probability 0 against 1/n! under uniform. This is a HARD
//  lower bound from counting alone -- it needs no simulation and
//  no assumption about the shuffle's distribution.
//
//  Counts per pass (n = 52):
//    Fisher-Yates : n!  exactly, in one pass
//    Riffle (GSR) : a k-fold 2-shuffle equals one 2^k-shuffle
//                   (Bayer-Diaconis), which reaches exactly the
//                   permutations with at most 2^k rising
//                   sequences -- so the reachable FRACTION is the
//                   cumulative Eulerian distribution up to 2^k.
//                   Hits 1 at k=6, since 2^6 = 64 > 52.
//    Overhand     : each of the 51 gaps between cards is either a
//                   packet boundary or not  ->  at most 2^51
//    Pile(N)      : the deal is DETERMINISTIC; only the order the
//                   piles are collected in is random  ->  exactly
//                   N! per pass (5,040 for N=7)
//
//  Everything is carried as log10 because n! = 8.07e67 and the
//  per-pass counts are themselves astronomically large.
// ============================================================

struct StateSpace {
    double log10_states;      // log10 of reachable orderings after k passes
    double log10_total;       // log10(n!)
    double tvd_lower_bound;   // 1 - reachable/n!, clamped to [0,1]
};

inline double log10_factorial(int n){
    return std::lgamma(n + 1.0) / std::log(10.0);
}

// Fraction of all n! orderings reachable by k GSR riffle shuffles.
// Exact: the cumulative Eulerian mass up to 2^k rising sequences.
inline double riffle_reachable_fraction(int k, int n = 52){
    if(k >= 6) return 1.0;                    // 2^6 = 64 > 52
    int rmax = std::min(1 << k, n);
    std::vector<double> nu = eulerian_distribution(n);
    double s = 0.0;
    for(int r = 1; r <= rmax; r++) s += nu[r];
    return s;
}

// algo: "FisherYates" | "Riffle" | "Overhand" | "Pile"
StateSpace compute_state_space(const std::string& algo, int k,
                                 int n = 52, int num_piles = 7){
    StateSpace s;
    s.log10_total = log10_factorial(n);

    double log10_per_pass;
    if(algo == "FisherYates"){
        log10_per_pass = s.log10_total;               // uniform in one pass
    } else if(algo == "Riffle"){
        // exact route via the cumulative Eulerian distribution
        double frac = riffle_reachable_fraction(k, n);
        s.log10_states     = s.log10_total + std::log10(frac > 0.0 ? frac : 1e-300);
        s.tvd_lower_bound  = std::max(0.0, 1.0 - frac);
        return s;
    } else if(algo == "Overhand"){
        log10_per_pass = (n - 1) * std::log10(2.0);   // <= 2^51
    } else if(algo == "Pile"){
        log10_per_pass = log10_factorial(num_piles);  // N! exactly
    } else {
        log10_per_pass = s.log10_total;               // unknown: assume no bound
    }

    s.log10_states = std::min(k * log10_per_pass, s.log10_total);
    double log10_frac = s.log10_states - s.log10_total;
    double frac = (log10_frac < -300.0) ? 0.0 : std::pow(10.0, log10_frac);
    s.tvd_lower_bound = std::max(0.0, std::min(1.0, 1.0 - frac));
    return s;
}

#endif
