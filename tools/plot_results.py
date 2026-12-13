"""
plot_results.py
Reads FisherYates_results.csv, Riffle_results.csv, Overhand_results.csv,
and Pile7_results.csv (produced by main.cpp) and generates comparison
figures for the paper.

Expected CSV columns (must match main.cpp's run_experiment output exactly):
    algorithm,shuffle_count,tvd,entropy_bits,chi_squared,rising_sequences,runs
"""

import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.patches as mpatches
import numpy as np
import glob

# ── Style ──────────────────────────────────────────────────────────────────
plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "figure.dpi": 150,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

METRICS = {
    "dist_tvd":         ("Distributional TVD", "Distributional TVD  [STRICT]",   "Bayer-Diaconis equivalent; lower = more random"),
    "tvd":              ("Mean marginal TVD",  "Mean Marginal TVD",              "per-card marginal, NOT whole-permutation TVD"),
    "entropy_bits":     ("Entropy (bits)",     "Shannon Entropy",                "higher = more random; max ~5.70"),
    "chi_squared":      ("Chi-squared",        "Mean per-card Chi-Squared",      "lower = more uniform; expect ~51"),
    "rising_sequences": ("Rising Sequences",   "Mean Rising Sequences",          "higher = more random; expect ~26.5"),
    "descents":         ("Descents + 1",       "Mean Descent Count",             "left-to-right descents; expect ~26.5"),
    "runs":             ("Monotone runs",      "Mean Monotone Run Count",        "NOT the Wald-Wolfowitz test"),
}

# Metrics whose interesting behaviour lives in the bottom fraction of a
# linear axis. Chi-squared spans 51 to ~36,000, so convergence toward the
# expected value of 51 is invisible unless the axis is logarithmic.
LOG_METRICS = {"chi_squared", "dist_tvd", "tvd"}


# The value each metric takes on a uniformly random 52-card deck.
# Theoretical, not fitted:
#   TVD / distributional TVD -> 0 by definition
#   entropy                  -> log2(52) = 5.7004 bits
#   chi-squared              -> its degrees of freedom, 51
#   rising sequences         -> (n+1)/2 = 26.5
#   descents + 1             -> (n+1)/2 = 26.5
#   monotone runs            -> (2n-1)/3 = 34.333
RANDOM_TARGET = {
    "dist_tvd":         0.0,
    "tvd":              0.0,
    "entropy_bits":     5.700440,
    "chi_squared":      51.0,
    "rising_sequences": 26.5,
    "descents":         26.5,
    "runs":             103.0 / 3.0,
}

ALGO_COLORS = {
    "FisherYates": "#2196F3",
    "Riffle":      "#F44336",
    "Overhand":    "#4CAF50",
    "Pile7":       "#FF9800",
}

ALGO_LABELS = {
    "FisherYates": "Fisher-Yates (control)",
    "Riffle":      "Riffle (GSR model)",
    "Overhand":    "Overhand",
    "Pile7":       "Pile (7 piles)",
}

# ── Load data ──────────────────────────────────────────────────────────────

def load_all(pattern="*_results.csv"):
    frames = []
    for f in glob.glob(pattern):
        df = pd.read_csv(f)
        frames.append(df)
    if not frames:
        raise FileNotFoundError(
            f"No CSV files matched '{pattern}' in the current directory.\n"
            f"Run the compiled C++ program first — it writes "
            f"FisherYates_results.csv, Riffle_results.csv, Overhand_results.csv, "
            f"and Pile7_results.csv into whichever directory you run it from."
        )
    data = pd.concat(frames, ignore_index=True)
    present = [m for m in METRICS if m in data.columns]
    for m in list(METRICS):
        if m not in present:
            del METRICS[m]
    missing = {"algorithm", "shuffle_count"} - set(data.columns)
    if missing:
        raise ValueError(
            f"CSV is missing expected columns: {missing}\n"
            f"Make sure you're using the current main.cpp — its CSV header must be:\n"
            f"algorithm,shuffle_count,tvd,entropy_bits,chi_squared,rising_sequences,runs"
        )
    return data

# ── Figure 1: one panel per algorithm, all metrics normalised & overlaid ──

def plot_per_algorithm(data: pd.DataFrame):
    algos = data["algorithm"].unique()
    n_algos = len(algos)
    fig, axes = plt.subplots(1, n_algos, figsize=(4.5 * n_algos, 4.5), sharey=False)
    if n_algos == 1:
        axes = [axes]

    fig.suptitle("Distance from the random-deck target vs. number of shuffles\n"
                 "(per algorithm; 1.0 = metric has reached the value a uniform deck takes)",
                 fontsize=13, fontweight="bold", y=1.02)

    metric_keys = list(METRICS.keys())
    linestyles = ["-", "--", "-.", ":", (0, (3, 1, 1, 1)), (0, (5, 1)), (0, (1, 1))]
    markers = ["o", "s", "D", "^", "v", "P", "X"]

    for ax, algo in zip(axes, algos):
        sub = data[data["algorithm"] == algo].sort_values("shuffle_count")
        color = ALGO_COLORS.get(algo, "#555")

        # Normalise by DISTANCE FROM THE RANDOM TARGET, not by raw range.
        # Raw-range normalising gives every metric its own direction -- TVD
        # falls toward randomness while rising sequences climbs -- so 1.0
        # would mean "most random" on some lines and "least random" on others
        # in the same panel. Distance-from-target puts every metric on one
        # scale: 1.0 = at the value a uniformly random deck takes,
        # 0.0 = furthest from it within this panel.
        normed = {}
        for col in metric_keys:
            vals = sub[col].values.astype(float)
            tgt = RANDOM_TARGET.get(col, vals[-1])
            dist = np.abs(vals - tgt)
            dmax = dist.max()
            normed[col] = 1.0 - dist / (dmax + 1e-12)

        for i, col in enumerate(metric_keys):
            label, _, _ = METRICS[col]
            ax.plot(sub["shuffle_count"], normed[col],
                    color=color, linestyle=linestyles[i],
                    marker=markers[i], markersize=4, linewidth=1.5,
                    label=label)

        ax.set_title(ALGO_LABELS.get(algo, algo))
        ax.set_xlabel("Number of shuffles")
        ax.set_ylabel("Closeness to random target  (1 = at target)")
        ax.set_xticks(sub["shuffle_count"].values)
        ax.legend(loc="best", framealpha=0.7)
        ax.yaxis.set_major_formatter(ticker.FormatStrFormatter("%.2f"))

    plt.tight_layout()
    plt.savefig("fig1_per_algorithm.pdf", bbox_inches="tight")
    plt.savefig("fig1_per_algorithm.png", bbox_inches="tight")
    print("Saved fig1_per_algorithm.pdf / .png")

# ── Figure 2: one panel per metric, all algorithms overlaid ───────────────

def plot_per_metric(data: pd.DataFrame):
    n_metrics = len(METRICS)
    ncols = 3
    nrows = (n_metrics + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(5 * ncols, 4 * nrows))
    axes_flat = axes.flatten()

    fig.suptitle("Cross-Algorithm Comparison per Metric",
                 fontsize=13, fontweight="bold", y=1.01)

    for ax_idx, (col, (ylabel, title, note)) in enumerate(METRICS.items()):
        ax = axes_flat[ax_idx]
        for algo in data["algorithm"].unique():
            sub = data[data["algorithm"] == algo].sort_values("shuffle_count")
            ax.plot(sub["shuffle_count"], sub[col],
                    color=ALGO_COLORS.get(algo, "#555"),
                    label=ALGO_LABELS.get(algo, algo),
                    marker="o", markersize=3, linewidth=1.5)

        if col in LOG_METRICS:
            ax.set_yscale("log")
            note = note + "; log scale"
        ax.set_title(f"{title}\n({note})", fontsize=9)
        ax.set_xlabel("Number of shuffles")
        ax.set_ylabel(ylabel)
        ax.set_xticks(range(1, int(data["shuffle_count"].max()) + 1))

        # reference lines for the values a random deck should reach
        targets = {"chi_squared": 51.0, "rising_sequences": 26.5,
                   "entropy_bits": 5.7004, "descents": 26.5}
        if col in targets:
            ax.axhline(targets[col], color="black", linestyle=":",
                       linewidth=1.0, alpha=0.6, zorder=0)
        if col in ("dist_tvd", "tvd") and "noise_floor" in data.columns:
            nf = data["noise_floor"].iloc[0]
            if col == "dist_tvd":
                ax.axhline(nf, color="gray", linestyle=":", linewidth=1.0, alpha=0.8)

        ax.legend(fontsize=7, framealpha=0.7)

    for ax in axes_flat[n_metrics:]:
        ax.set_visible(False)

    plt.tight_layout()
    plt.savefig("fig2_per_metric.pdf", bbox_inches="tight")
    plt.savefig("fig2_per_metric.png", bbox_inches="tight")
    print("Saved fig2_per_metric.pdf / .png")

# ── Figure 3: shuffles-to-convergence bar chart ────────────────────────────

def control_band(data: pd.DataFrame, control="FisherYates", k=3.0):
    """The band within which a metric cannot distinguish a deck from random.

    Fisher-Yates is uniformly random by construction, so its spread across all
    tested shuffle counts -- same trial count, same code path, same RNG -- IS
    the resolution limit of each metric at this sample size. Anything inside
    mean +/- k*SD of the control is indistinguishable from a perfectly random
    deck by that metric. This replaces an arbitrary percentage-of-final-value
    rule with the control the experiment already contains."""
    ctrl = data[data["algorithm"] == control]
    band = {}
    for col in METRICS:
        if col not in ctrl.columns or ctrl.empty:
            continue
        v = ctrl[col].astype(float)
        band[col] = (v.mean() - k * v.std(), v.mean() + k * v.std())
    return band

def estimate_convergence(data: pd.DataFrame):
    """First shuffle count at which each metric enters the control band, and
    whether the state-space counting bound proves that verdict wrong there."""
    band = control_band(data)
    rows = []
    for algo in data["algorithm"].unique():
        sub = data[data["algorithm"] == algo].sort_values("shuffle_count")
        max_n = int(sub["shuffle_count"].max())
        for col in METRICS:
            if col not in band:
                continue
            lo, hi = band[col]
            converged_at = None
            for _, row in sub.iterrows():
                if lo <= row[col] <= hi:
                    converged_at = int(row["shuffle_count"])
                    break
            reached = converged_at is not None
            n_at = converged_at if reached else max_n

            contradicted = False
            if reached and "tvd_lower_bound" in sub.columns:
                lb = sub[sub["shuffle_count"] == n_at]["tvd_lower_bound"]
                if not lb.empty and float(lb.values[0]) > 0.5:
                    contradicted = True

            rows.append({"algorithm": algo, "metric": col,
                         "converged_at": n_at, "reached": reached,
                         "contradicted": contradicted})
    return pd.DataFrame(rows)

def plot_convergence(data: pd.DataFrame):
    conv = estimate_convergence(data)
    metrics = [m for m in METRICS if m in set(conv["metric"])]
    algos = list(data["algorithm"].unique())
    max_n = int(data["shuffle_count"].max())
    x = np.arange(len(metrics))
    width = 0.8 / max(len(algos), 1)

    fig, ax = plt.subplots(figsize=(13, 5.5))
    any_contra = False
    for i, algo in enumerate(algos):
        sub = conv[conv["algorithm"] == algo]
        vals, hatches, edges = [], [], []
        for m in metrics:
            r = sub[sub["metric"] == m]
            if r.empty:
                vals.append(0); hatches.append(""); edges.append("white"); continue
            r = r.iloc[0]
            vals.append(r["converged_at"])
            if r["contradicted"]:
                hatches.append("///"); edges.append("black"); any_contra = True
            elif not r["reached"]:
                hatches.append(".."); edges.append("gray")
            else:
                hatches.append(""); edges.append("white")
        bars = ax.bar(x + i * width, vals, width,
                      label=ALGO_LABELS.get(algo, algo),
                      color=ALGO_COLORS.get(algo, "#999"),
                      alpha=0.85, edgecolor=edges, linewidth=1.0)
        for b, h in zip(bars, hatches):
            if h:
                b.set_hatch(h)

    ax.set_xticks(x + width * (len(algos) - 1) / 2)
    ax.set_xticklabels([METRICS[m][1] for m in metrics], rotation=15, ha="right")
    ax.set_ylabel("Shuffles until indistinguishable from control")
    ax.set_title("Shuffles required to become indistinguishable from the "
                 "Fisher-Yates control\n"
                 "Hatched (///) = state-space counting proves the deck is still "
                 "non-random at that point",
                 fontweight="bold", fontsize=11)
    ax.axhline(7, color="gray", linestyle="--", linewidth=0.9, alpha=0.6)
    ax.text(-0.62, 7, "B-D (7) ", fontsize=8, color="gray",
            ha="right", va="center")
    ax.set_ylim(0, max_n + 0.6)
    ax.set_xlim(-0.6, len(metrics) - 0.15)

    h, l = ax.get_legend_handles_labels()
    if any_contra:
        h.append(mpatches.Patch(facecolor="white", edgecolor="black", hatch="///"))
        l.append("metric verdict provably wrong")
    h.append(mpatches.Patch(facecolor="#DDD", edgecolor="gray", hatch=".."))
    l.append(f"never converged by n={max_n}")
    ax.legend(h, l, fontsize=8, loc="center left",
              bbox_to_anchor=(1.005, 0.5), framealpha=0.95)

    plt.tight_layout()
    plt.savefig("fig3_convergence.pdf", bbox_inches="tight")
    plt.savefig("fig3_convergence.png", bbox_inches="tight")
    print("Saved fig3_convergence.pdf / .png")

# ── Figure 4: VALIDATION — simulated riffle vs exact Bayer-Diaconis ───────

def plot_validation(data: pd.DataFrame):
    """Overlays the simulated distributional TVD for riffle against the exact
    Bayer-Diaconis theoretical values and the Monte Carlo noise floor.
    If the two curves track each other above the floor, the riffle
    implementation is validated against a published exact result."""
    riffle = data[data["algorithm"] == "Riffle"].sort_values("shuffle_count")
    if riffle.empty or "bd_exact" not in riffle.columns:
        print("Skipping fig4: no Riffle rows with a bd_exact column.")
        return
    if (riffle["bd_exact"] < 0).all():
        print("Skipping fig4: bd_exact not populated (run with is_riffle=true).")
        return

    fig, ax = plt.subplots(figsize=(7.5, 5))
    ax.plot(riffle["shuffle_count"], riffle["dist_tvd"],
            "o-", color="#F44336", linewidth=1.8, markersize=5,
            label="Simulated (this work)")
    ax.plot(riffle["shuffle_count"], riffle["bd_exact"],
            "s--", color="#212121", linewidth=1.4, markersize=4,
            label="Bayer-Diaconis (1992), exact")

    if "noise_floor" in riffle.columns:
        nf = riffle["noise_floor"].iloc[0]
        ax.axhline(nf, color="gray", linestyle=":", linewidth=1.2,
                   label=f"Monte Carlo noise floor ({nf:.4f})")
        ax.fill_between(riffle["shuffle_count"], 0, nf, color="gray", alpha=0.12)

    ax.axvline(7, color="#1976D2", linestyle="-.", linewidth=1.0, alpha=0.7,
               label="7 shuffles")
    ax.set_yscale("log")
    ax.set_xlabel("Number of riffle shuffles")
    ax.set_ylabel("Total variation distance (log scale)")
    ax.set_title("Validation: simulated riffle vs. exact Bayer-Diaconis theory\n"
                 "(shaded band = below Monte Carlo resolution)", fontweight="bold")
    ax.set_xticks(riffle["shuffle_count"].values)
    ax.legend()
    plt.tight_layout()
    plt.savefig("fig4_validation.pdf", bbox_inches="tight")
    plt.savefig("fig4_validation.png", bbox_inches="tight")
    print("Saved fig4_validation.pdf / .png")

# ── Figure 5: STATE SPACE — counting bound vs measured ────────────────────

def plot_state_space(data: pd.DataFrame):
    """Two panels. Left: log10 reachable orderings vs log10(52!).
    Right: the hard counting lower bound on TVD overlaid on the measured
    distributional TVD. Where the bound sits at 1 while the measurement
    sits near 0, the measurement is detecting marginal randomness on a
    deck that provably cannot be jointly random."""
    if "log10_states" not in data.columns:
        print("Skipping fig5: no log10_states column (regenerate the CSVs).")
        return

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    total = data["log10_total_states"].iloc[0]

    for algo in data["algorithm"].unique():
        sub = data[data["algorithm"] == algo].sort_values("shuffle_count")
        c = ALGO_COLORS.get(algo, "#555")
        lbl = ALGO_LABELS.get(algo, algo)
        ax1.plot(sub["shuffle_count"], sub["log10_states"], "o-",
                 color=c, label=lbl, markersize=4, linewidth=1.6)
        ax2.plot(sub["shuffle_count"], sub["tvd_lower_bound"], "s--",
                 color=c, markersize=4, linewidth=1.4, alpha=0.9,
                 label=f"{lbl} — counting bound")
        if "dist_tvd" in sub.columns:
            ax2.plot(sub["shuffle_count"], sub["dist_tvd"], "o-",
                     color=c, markersize=3, linewidth=1.0, alpha=0.45,
                     label=f"{lbl} — measured")

    ax1.axhline(total, color="black", linestyle=":", linewidth=1.3)
    ax1.text(0.98, total, f" log$_{{10}}$(52!) = {total:.1f}", va="bottom", ha="right",
             transform=ax1.get_yaxis_transform(), fontsize=8)
    ax1.set_xlabel("Number of shuffles")
    ax1.set_ylabel("log$_{10}$(reachable orderings)")
    ax1.set_title("Reachable state space", fontweight="bold")
    ax1.set_xticks(range(1, int(data["shuffle_count"].max()) + 1))
    ax1.legend(fontsize=7)

    ax2.set_xlabel("Number of shuffles")
    ax2.set_ylabel("Total variation distance")
    ax2.set_title("Counting lower bound vs. measured TVD", fontweight="bold")
    ax2.set_xticks(range(1, int(data["shuffle_count"].max()) + 1))
    ax2.set_ylim(-0.05, 1.05)
    ax2.legend(fontsize=6, ncol=2, loc="center left",
               bbox_to_anchor=(1.01, 0.5), framealpha=0.9)

    plt.tight_layout()
    plt.savefig("fig5_state_space.pdf", bbox_inches="tight")
    plt.savefig("fig5_state_space.png", bbox_inches="tight")
    print("Saved fig5_state_space.pdf / .png")

# ── Figure 6: SENSITIVITY — do the conclusions survive parameter changes? ──

def plot_sensitivity():
    """Reads sensitivity_overhand.csv / sensitivity_pile.csv if present."""
    import os
    panels = []
    if os.path.exists("sensitivity_overhand.csv"):
        panels.append(("sensitivity_overhand.csv", "packet_p",
                       "Overhand: packet-size parameter", "mean packet = 1/p"))
    if os.path.exists("sensitivity_pile.csv"):
        panels.append(("sensitivity_pile.csv", "num_piles",
                       "Pile: number of piles", "piles"))
    if not panels:
        print("Skipping fig6: no sensitivity CSVs (set RUN_SENSITIVITY = true).")
        return

    fig, axes = plt.subplots(1, len(panels), figsize=(6.5 * len(panels), 5))
    if len(panels) == 1:
        axes = [axes]

    for ax, (fname, param, title, legend_title) in zip(axes, panels):
        df = pd.read_csv(fname)
        vals = sorted(df[param].unique())
        cmap = plt.get_cmap("viridis")
        for i, v in enumerate(vals):
            sub = df[df[param] == v].sort_values("shuffle_count")
            ax.plot(sub["shuffle_count"], sub["dist_tvd"], "o-",
                    color=cmap(i / max(len(vals) - 1, 1)),
                    label=f"{v}", markersize=4, linewidth=1.5)
        ax.set_yscale("log")
        ax.set_xlabel("Number of shuffles")
        ax.set_ylabel("Distributional TVD (log scale)")
        ax.set_title(title, fontweight="bold")
        ax.legend(title=legend_title, fontsize=8, title_fontsize=8)

    plt.suptitle("Sensitivity to unvalidated modelling parameters",
                 fontsize=13, fontweight="bold", y=1.02)
    plt.tight_layout()
    plt.savefig("fig6_sensitivity.pdf", bbox_inches="tight")
    plt.savefig("fig6_sensitivity.png", bbox_inches="tight")
    print("Saved fig6_sensitivity.pdf / .png")

# ── Main ────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    try:
        data = load_all()
        print(f"Loaded {len(data)} rows. Algorithms found: {data['algorithm'].unique().tolist()}")
        plot_per_algorithm(data)
        plot_per_metric(data)
        plot_convergence(data)
        plot_validation(data)
        plot_state_space(data)
        plot_sensitivity()
        print("\nAll figures saved to the current directory. Import the .pdf files into your paper.")
    except (FileNotFoundError, ValueError) as e:
        print(f"Error: {e}")
