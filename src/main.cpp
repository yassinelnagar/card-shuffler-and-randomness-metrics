#include <iostream>
#include <string>
#include <deque>
#include <vector>
#include <random>
#include <algorithm>
#include <queue>
#include <chrono>
#include <fstream>
#include <cmath>
#include <functional>
#include <thread>
using namespace std::chrono;

enum class suits{Clubs = 0, Diamonds = 1, Hearts = 2, Spades = 3 };

class card{
private:
int value;
suits suit;
public:
card(){}
card(suits s, int v): suit(s), value(v){}
std::string get_suit_string() const {
    switch (suit)
    {
    case suits::Clubs:
       return "Clubs";
    case suits::Diamonds:
       return "Diamonds";
    case suits::Hearts:
       return "Hearts";
    case suits::Spades:
       return "Spades";
    default:
    return "error";
    }
}
int get_value() const {
    return value;
}
std::string get_value_string() const {
    switch (value)
    {
    case 1:
        return "Ace";
    case 11:
        return "Jack";
    case 12:
        return "Queen";
    case 13:
        return "King";
    default:
        return std::to_string(value);
    }
}
int get_overall_value() const {
    return (static_cast<int>(suit) * 13) + (value - 1);
}
void print() const {
    std::cout<<get_value_string()<<" of "<<get_suit_string()<<" "<<get_overall_value()<<std::endl;
}
};

class deck{
public:
std::deque<card> Deck;
public:
deck(){
    for(int i=1;i<=13;i++){ Deck.push_back(card(suits::Clubs, i)); }
    for(int i=1;i<=13;i++){ Deck.push_back(card(suits::Diamonds, i)); }
    for(int i=1;i<=13;i++){ Deck.push_back(card(suits::Hearts, i)); }
    for(int i=1;i<=13;i++){ Deck.push_back(card(suits::Spades, i)); }
}
void print(){
    for(int i=0;i<52;i++){
        Deck.at(i).print();
    }
}
};

#include "validation.h"

// ============================================================
//  SHARED RNG — one generator PER THREAD, each seeded once.
//  `thread_local` gives every worker thread its own independent
//  mt19937 instance automatically, so parallel trials never share
//  (and never contend for) a single generator.
// ============================================================
std::mt19937& get_rng(){
    static thread_local std::mt19937 gen(
        std::random_device{}() ^
        static_cast<unsigned>(std::hash<std::thread::id>{}(std::this_thread::get_id()))
    );
    return gen;
}

// ============================================================
//  SHUFFLE ALGORITHMS
//  All share the signature (deck&, int n) so the runner can
//  call any of them interchangeably.
// ============================================================

// --- 1. Riffle shuffle (Gilbert-Shannon-Reeds model) ---
//
//  CUT DISTRIBUTION: the GSR model specifies a BINOMIAL(52, 1/2) cut
//  (equivalently: flip a fair coin for each card). That has standard
//  deviation sqrt(52*0.25) = 3.61. Using Normal(26, 2) instead makes
//  the cut noticeably tighter than GSR and the deck mixes slightly
//  FASTER than theory predicts, so simulated TVD undershoots the
//  Bayer-Diaconis values. Set USE_BINOMIAL_CUT to true for the
//  textbook GSR model; false reproduces the earlier normal-cut variant.
static const bool USE_BINOMIAL_CUT = true;

void riffle_shuffle(deck& d, int n){
    std::mt19937& gen = get_rng();
    for(int k = 0; k < n; k++){
        std::queue<card> A, B;
        int cut_point;
        if(USE_BINOMIAL_CUT){
            std::binomial_distribution<int> cut_dist(52, 0.5);
            cut_point = cut_dist(gen);
        } else {
            std::normal_distribution<> cut_dist(26.0, 2.0);
            cut_point = static_cast<int>(std::round(cut_dist(gen)));
        }
        cut_point = std::max(1, std::min(51, cut_point));

        int i = 0;
        for(; i < cut_point && !d.Deck.empty(); i++){
            A.push(d.Deck.front()); d.Deck.pop_front();
        }
        while(!d.Deck.empty()){
            B.push(d.Deck.front()); d.Deck.pop_front();
        }

        std::uniform_real_distribution<> dist(0.0, 1.0);
        while(!A.empty()){
            double r = dist(gen);
            double probA = static_cast<double>(A.size()) / (A.size() + B.size());
            if (r < probA) { d.Deck.push_back(A.front()); A.pop(); }
            else            { d.Deck.push_back(B.front()); B.pop(); }
        }
        while(!B.empty()){
            d.Deck.push_back(B.front()); B.pop();
        }
    }
}

// --- 2. Fisher-Yates (Durstenfeld variant) — control / baseline ---
void fisher_yates(deck& d, int n){
    for(int k = 0; k < n; k++){
        std::mt19937& gen = get_rng();
        for(int i = 51; i > 0; i--){
            std::uniform_int_distribution<int> dist(0, i);
            int j = dist(gen);
            std::swap(d.Deck[i], d.Deck[j]);
        }
    }
}

// --- 3. Overhand shuffle (geometric packet model) ---
void overhand_shuffle(deck& d, int n, double packet_p = 0.25){
    for(int k = 0; k < n; k++){
        std::mt19937& gen = get_rng();
        // geometric(p) has mean (1-p)/p, so +1 gives mean packet size 1/p
        std::geometric_distribution<int> packet_dist(packet_p);

        std::deque<card> result;
        int pos = 0;
        int size = static_cast<int>(d.Deck.size());

        while(pos < size){
            int packet_size = std::min(packet_dist(gen) + 1, size - pos);
            for(int i = 0; i < packet_size; i++){
                result.push_front(d.Deck[pos + packet_size - 1 - i]);
            }
            pos += packet_size;
        }
        d.Deck = result;
    }
}

// --- 4. Pile shuffle (deal into N piles, collect in random order) ---
void pile_shuffle(deck& d, int n, int num_piles = 7){
    for(int k = 0; k < n; k++){
        std::mt19937& gen = get_rng();
        std::vector<std::deque<card>> piles(num_piles);

        for(int i = 0; i < static_cast<int>(d.Deck.size()); i++){
            piles[i % num_piles].push_back(d.Deck[i]);
        }

        std::vector<int> order(num_piles);
        for(int i = 0; i < num_piles; i++) order[i] = i;
        std::shuffle(order.begin(), order.end(), gen);

        d.Deck.clear();
        for(int p : order){
            for(auto& c : piles[p]){
                d.Deck.push_back(c);
            }
        }
    }
}

using ShuffleFn = std::function<void(deck&, int)>;

// ============================================================
//  RANDOMNESS METRICS
//  Each metric operates on ONE already-shuffled deck (or on the
//  accumulated position-frequency matrix for the two that need
//  a distribution rather than a single deck). No metric shuffles
//  its own deck internally anymore — the runner owns that loop.
// ============================================================

// --- Rising sequences / descents: see validation.h ---
// compute_rising_sequences()  -> true Bayer-Diaconis definition
// compute_descents()          -> the older left-to-right descent count

// --- Monotone run count ---
// Counts direction changes (ascending vs descending steps).
// NOTE: this is a monotone-run count, NOT the Wald-Wolfowitz runs
// test, which is defined on a binary/dichotomised sequence. Valid
// statistic, but must not be cited as Wald-Wolfowitz.
double compute_runs(const deck& d){
    int runs = 1;
    for(int j = 2; j < 52; j++){
        int prev_diff = d.Deck.at(j-1).get_overall_value() - d.Deck.at(j-2).get_overall_value();
        int curr_diff = d.Deck.at(j).get_overall_value()   - d.Deck.at(j-1).get_overall_value();
        if ((prev_diff > 0) != (curr_diff > 0)) runs++;
    }
    return static_cast<double>(runs);
}

// --- Total Variation Distance ---
// freq[card][pos] must already be normalised to probabilities
// (i.e. divided by trial count) before calling this.
double compute_tvd(const std::vector<std::vector<double>>& freq){
    double total_tvd = 0.0;
    const double uniform = 1.0 / 52.0;
    for(int c = 0; c < 52; c++){
        double sum = 0.0;
        for(int p = 0; p < 52; p++){
            sum += std::abs(freq[c][p] - uniform);
        }
        total_tvd += 0.5 * sum;
    }
    return total_tvd / 52.0;
}

// --- Shannon entropy ---
// Average entropy (bits) of each card's position distribution.
// Max possible = log2(52) ~= 5.70 bits (fully random).
double compute_entropy(const std::vector<std::vector<double>>& freq){
    double total_entropy = 0.0;
    for(int c = 0; c < 52; c++){
        double H = 0.0;
        for(int p = 0; p < 52; p++){
            double f = freq[c][p];
            if(f > 0.0) H -= f * std::log2(f);
        }
        total_entropy += H;
    }
    return total_entropy / 52.0;
}

// --- Chi-squared goodness-of-fit ---
// Tests each card's position distribution against uniform.
// Under H0, expected value = 51 (df = 51).
double compute_chi_squared(const std::vector<std::vector<double>>& freq, int trials){
    double total_chi2 = 0.0;
    const double expected = static_cast<double>(trials) / 52.0;
    for(int c = 0; c < 52; c++){
        double chi2 = 0.0;
        for(int p = 0; p < 52; p++){
            double observed = freq[c][p] * trials;
            double diff = observed - expected;
            chi2 += (diff * diff) / expected;
        }
        total_chi2 += chi2;
    }
    return total_chi2 / 52.0;
}

// ============================================================
//  RUNNER
//  For one (algorithm, shuffle_count) pair: run `trials` shuffles,
//  build the position-frequency matrix once, accumulate rising
//  sequences / runs per-deck, then compute all 5 metrics from
//  that single pass. This avoids re-shuffling the deck once per
//  metric like the original get_tvd/Rising_Sequences did.
// ============================================================

struct TrialStats {
    double tvd;                  // mean per-card marginal TVD
    double entropy;
    double chi_squared;
    double rising_sequences;     // true Bayer-Diaconis definition
    double descents;             // left-to-right descent count
    double runs;                 // monotone run count
    double dist_tvd;             // DISTRIBUTIONAL TVD (strict, BD-equivalent)
    double bd_exact;             // exact BD theory value (riffle only)
    double log10_states;         // log10 reachable orderings after k passes
    double tvd_lower_bound;      // hard counting bound: 1 - reachable/52!
    double rs_sd;                // SD across trials -- 0 means deterministic
    double desc_sd;
    double runs_sd;
};

// Runs `count` trials on ONE thread and accumulates into freq/rs/runs.
// Each thread gets its own freq matrix (via get_rng()'s thread_local
// generator, no locking needed) so there's no shared-state contention.
void run_trials_worker(ShuffleFn shuffle_fn, int shuffle_count, int count,
                        std::vector<std::vector<double>>& freq,
                        std::vector<double>& rs_hist,
                        double& rs_out, double& desc_out, double& runs_out,
                        double& rs_sq_out, double& desc_sq_out, double& runs_sq_out){
    double local_rs = 0.0, local_desc = 0.0, local_runs = 0.0;
    double local_rs_sq = 0.0, local_desc_sq = 0.0, local_runs_sq = 0.0;
    for(int t = 0; t < count; t++){
        deck d;
        shuffle_fn(d, shuffle_count);

        for(int pos = 0; pos < 52; pos++){
            int card_index = d.Deck.at(pos).get_overall_value();
            if(card_index >= 0 && card_index < 52){
                freq[card_index][pos] += 1.0;
            } else {
                std::cerr << "Invalid overall_value: " << card_index << std::endl;
            }
        }

        double rs   = compute_rising_sequences(d);
        double desc = compute_descents(d);
        double rn   = compute_runs(d);
        rs_hist[static_cast<size_t>(rs)] += 1.0;   // histogram for distributional TVD
        local_rs   += rs;    local_rs_sq   += rs * rs;
        local_desc += desc;  local_desc_sq += desc * desc;
        local_runs += rn;    local_runs_sq += rn * rn;
    }
    rs_out   = local_rs;    rs_sq_out   = local_rs_sq;
    desc_out = local_desc;  desc_sq_out = local_desc_sq;
    runs_out = local_runs;  runs_sq_out = local_runs_sq;
}

// Splits `trials` across all available hardware threads, runs them in
// parallel, then merges each thread's frequency matrix and sums.
// This is the main speedup: on an N-core machine, wall-clock time for
// the trial loop drops roughly N-fold (shuffling is CPU-bound, so this
// scales close to linearly with core count).
TrialStats run_trials(ShuffleFn shuffle_fn, int shuffle_count, int trials = 10000,
                       bool is_riffle = false,
                       const std::string& state_space_algo = "",
                       int num_piles = 7){
    unsigned int num_threads = std::max(1u, std::thread::hardware_concurrency());
    num_threads = std::min(num_threads, static_cast<unsigned int>(trials));

    std::vector<std::vector<std::vector<double>>> thread_freq(
        num_threads, std::vector<std::vector<double>>(52, std::vector<double>(52, 0.0)));
    std::vector<std::vector<double>> thread_hist(num_threads, std::vector<double>(54, 0.0));
    std::vector<double> thread_rs(num_threads, 0.0), thread_desc(num_threads, 0.0),
                         thread_runs(num_threads, 0.0);
    std::vector<double> thread_rs_sq(num_threads, 0.0), thread_desc_sq(num_threads, 0.0),
                         thread_runs_sq(num_threads, 0.0);
    std::vector<std::thread> threads;

    int base = trials / num_threads;
    int remainder = trials % num_threads;

    for(unsigned int t = 0; t < num_threads; t++){
        int count = base + (static_cast<int>(t) < remainder ? 1 : 0);
        threads.emplace_back(run_trials_worker, shuffle_fn, shuffle_count, count,
                              std::ref(thread_freq[t]), std::ref(thread_hist[t]),
                              std::ref(thread_rs[t]), std::ref(thread_desc[t]),
                              std::ref(thread_runs[t]),
                              std::ref(thread_rs_sq[t]), std::ref(thread_desc_sq[t]),
                              std::ref(thread_runs_sq[t]));
    }
    for(auto& th : threads) th.join();

    std::vector<std::vector<double>> freq(52, std::vector<double>(52, 0.0));
    std::vector<double> hist(54, 0.0);
    double total_rs = 0.0, total_desc = 0.0, total_runs = 0.0;
    double sq_rs = 0.0, sq_desc = 0.0, sq_runs = 0.0;
    for(unsigned int t = 0; t < num_threads; t++){
        for(int c = 0; c < 52; c++)
            for(int p = 0; p < 52; p++)
                freq[c][p] += thread_freq[t][c][p];
        for(size_t r = 0; r < hist.size(); r++) hist[r] += thread_hist[t][r];
        total_rs   += thread_rs[t];    sq_rs   += thread_rs_sq[t];
        total_desc += thread_desc[t];  sq_desc += thread_desc_sq[t];
        total_runs += thread_runs[t];  sq_runs += thread_runs_sq[t];
    }

    for(int c = 0; c < 52; c++)
        for(int p = 0; p < 52; p++)
            freq[c][p] /= trials;

    static const std::vector<double> eulerian = eulerian_distribution(52);

    TrialStats s;
    s.tvd              = compute_tvd(freq);
    s.entropy           = compute_entropy(freq);
    s.chi_squared        = compute_chi_squared(freq, trials);
    s.rising_sequences  = total_rs / trials;
    s.descents          = total_desc / trials;
    s.runs              = total_runs / trials;
    s.dist_tvd          = compute_distributional_tvd(hist, eulerian, trials);
    s.bd_exact          = is_riffle ? bayer_diaconis_exact_tvd(shuffle_count, 52) : -1.0;

    // SD across trials. A metric with SD = 0 took the same value on every
    // single trial, which is a direct demonstration that the shuffle is
    // deterministic in that statistic -- no randomness test required.
    auto sd = [trials](double sum, double sumsq){
        double mean = sum / trials;
        double var  = sumsq / trials - mean * mean;
        return var > 0.0 ? std::sqrt(var) : 0.0;
    };
    s.rs_sd    = sd(total_rs,   sq_rs);
    s.desc_sd  = sd(total_desc, sq_desc);
    s.runs_sd  = sd(total_runs, sq_runs);

    StateSpace ss = compute_state_space(state_space_algo, shuffle_count, 52, num_piles);
    s.log10_states      = ss.log10_states;
    s.tvd_lower_bound   = ss.tvd_lower_bound;
    return s;
}

// ============================================================
//  EXPERIMENT — sweeps shuffle counts 1..max_shuffles for one
//  algorithm, writes results to <algo_name>_results.csv
// ============================================================

void run_experiment(const std::string& algo_name, ShuffleFn shuffle_fn,
                     int max_shuffles = 15, int trials = 10000,
                     bool is_riffle = false,
                     const std::string& state_space_algo = "",
                     int num_piles = 7){
    std::string filename = algo_name + "_results.csv";
    std::ofstream f(filename);
    f << "algorithm,shuffle_count,tvd,entropy_bits,chi_squared,"
         "rising_sequences,descents,runs,dist_tvd,bd_exact,noise_floor,"
         "log10_states,log10_total_states,tvd_lower_bound,"
         "rs_sd,desc_sd,runs_sd\n";

    static const std::vector<double> eulerian = eulerian_distribution(52);
    double floor_val  = distributional_tvd_noise_floor(eulerian, trials);
    double log10_total = log10_factorial(52);

    std::cout << "\n[" << algo_name << "]   noise floor ~" << floor_val
               << "   |  log10(52!) = " << log10_total << "\n";
    std::cout << "n\tTVD\tEntropy\tChi2\tRS\tDesc\tRuns\tdistTVD\tlog10St\tTVDmin\tRSsd\tDescSd";
    if(is_riffle) std::cout << "\tBDexact";
    std::cout << "\n";

    for(int n = 1; n <= max_shuffles; n++){
        TrialStats s = run_trials(shuffle_fn, n, trials, is_riffle,
                                   state_space_algo, num_piles);
        f << algo_name << "," << n << ","
          << s.tvd << "," << s.entropy << "," << s.chi_squared << ","
          << s.rising_sequences << "," << s.descents << "," << s.runs << ","
          << s.dist_tvd << "," << s.bd_exact << "," << floor_val << ","
          << s.log10_states << "," << log10_total << "," << s.tvd_lower_bound << ","
          << s.rs_sd << "," << s.desc_sd << "," << s.runs_sd << "\n";

        std::cout << n << "\t"
                   << s.tvd << "\t" << s.entropy << "\t" << s.chi_squared << "\t"
                   << s.rising_sequences << "\t" << s.descents << "\t"
                   << s.runs << "\t" << s.dist_tvd << "\t"
                   << s.log10_states << "\t" << s.tvd_lower_bound << "\t"
                   << s.rs_sd << "\t" << s.desc_sd;
        if(is_riffle) std::cout << "\t" << s.bd_exact;
        std::cout << "\n";
    }
    f.close();
    std::cout << "  -> Written to " << filename << "\n";
}


// ============================================================
//  SENSITIVITY ANALYSIS
//
//  Two modelling choices in this study have no measured-human
//  data behind them: the overhand packet-size parameter (mean
//  packet = 1/p) and the pile count. Neither has a Bayer-Diaconis
//  style exact result to check against, so the honest test is
//  whether the CONCLUSIONS survive reasonable variation in them.
//
//  Sweeps each parameter at a fixed set of shuffle counts and
//  writes sensitivity_overhand.csv / sensitivity_pile.csv.
//  If the ranking of algorithms flips under a plausible change,
//  that is a limitation to report, not one to bury.
// ============================================================
void run_sensitivity(int trials = 10000){
    std::vector<int> shuffle_counts = {1, 3, 5, 7, 10, 15};

    // --- overhand: packet parameter p, mean packet size = 1/p ---
    std::ofstream fo("sensitivity_overhand.csv");
    fo << "packet_p,mean_packet_size,shuffle_count,tvd,entropy_bits,"
          "rising_sequences,dist_tvd\n";
    std::cout << "\n[sensitivity: overhand packet size]\n";
    std::cout << "p\tmeanPkt\tn\tTVD\tEntropy\tRS\tdistTVD\n";
    for(double p : {0.15, 0.20, 0.25, 0.33, 0.50}){
        for(int n : shuffle_counts){
            TrialStats s = run_trials(
                [p](deck& d, int k){ overhand_shuffle(d, k, p); },
                n, trials, false, "Overhand");
            fo << p << "," << (1.0/p) << "," << n << ","
               << s.tvd << "," << s.entropy << ","
               << s.rising_sequences << "," << s.dist_tvd << "\n";
            std::cout << p << "\t" << (1.0/p) << "\t" << n << "\t"
                       << s.tvd << "\t" << s.entropy << "\t"
                       << s.rising_sequences << "\t" << s.dist_tvd << "\n";
        }
    }
    fo.close();
    std::cout << "  -> sensitivity_overhand.csv\n";

    // --- pile: number of piles ---
    std::ofstream fp("sensitivity_pile.csv");
    fp << "num_piles,shuffle_count,tvd,entropy_bits,rising_sequences,"
          "dist_tvd,log10_states,tvd_lower_bound\n";
    std::cout << "\n[sensitivity: pile count]\n";
    std::cout << "piles\tn\tTVD\tEntropy\tRS\tdistTVD\tlog10St\tTVDmin\n";
    for(int piles : {3, 4, 5, 7, 8, 10, 13}){
        for(int n : shuffle_counts){
            TrialStats s = run_trials(
                [piles](deck& d, int k){ pile_shuffle(d, k, piles); },
                n, trials, false, "Pile", piles);
            fp << piles << "," << n << ","
               << s.tvd << "," << s.entropy << "," << s.rising_sequences << ","
               << s.dist_tvd << "," << s.log10_states << ","
               << s.tvd_lower_bound << "\n";
            std::cout << piles << "\t" << n << "\t"
                       << s.tvd << "\t" << s.entropy << "\t"
                       << s.rising_sequences << "\t" << s.dist_tvd << "\t"
                       << s.log10_states << "\t" << s.tvd_lower_bound << "\n";
        }
    }
    fp.close();
    std::cout << "  -> sensitivity_pile.csv\n";
}

// ============================================================
//  MAIN — runs the full sweep for all four algorithms.
//
//  IMPORTANT: compile with threading enabled and full optimisation:
//    g++ -O3 -std=c++17 -pthread -o shuffle main.cpp
//  Missing -pthread will fail to link on Linux. Missing -O3 (using
//  no optimisation flag, or -O0) will make this dramatically slower
//  regardless of threading.
//
//  This version parallelises the 10,000-trial inner loop across all
//  available CPU cores, so wall-clock time drops roughly in
//  proportion to core count vs. the original single-threaded version.
// ============================================================

int main(){
    const int MAX_SHUFFLES = 15;
    const int TRIALS       = 10000;

    auto start = high_resolution_clock::now();

    run_experiment("FisherYates",
                    [](deck& d, int n){ fisher_yates(d, n); },
                    MAX_SHUFFLES, TRIALS, false, "FisherYates");

    run_experiment("Riffle",
                    [](deck& d, int n){ riffle_shuffle(d, n); },
                    MAX_SHUFFLES, TRIALS, /*is_riffle=*/true, "Riffle");

    run_experiment("Overhand",
                    [](deck& d, int n){ overhand_shuffle(d, n); },
                    MAX_SHUFFLES, TRIALS, false, "Overhand");

    run_experiment("Pile7",
                    [](deck& d, int n){ pile_shuffle(d, n, 7); },
                    MAX_SHUFFLES, TRIALS, false, "Pile", 7);

    // Set to true to also sweep the two unvalidated modelling parameters.
    const bool RUN_SENSITIVITY = false;
    if(RUN_SENSITIVITY) run_sensitivity(TRIALS);

    auto end = high_resolution_clock::now();
    auto duration = duration_cast<seconds>(end - start);
    std::cout << "\nTotal time: " << duration.count() << " s\n";
}
