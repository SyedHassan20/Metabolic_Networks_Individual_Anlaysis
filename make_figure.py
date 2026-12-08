"""Recreate Figure 1 from the saved hub-overlap and permutation results."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent


def load_results(data_dir):
    """Load and align the saved analysis tables by metabolic model.

    Args:
        data_dir: Folder containing the three CSV files.

    Returns:
        Observed overlaps, test summaries, and shuffled overlaps in model order.

    Raises:
        ValueError: If model IDs or permutation counts do not match.
    """
    observed = pd.read_csv(data_dir / "observed_hub_overlap.csv", index_col="Model")
    tests = pd.read_csv(data_dir / "permutation_test_summary.csv", index_col="Model")
    shuffled = pd.read_csv(data_dir / "permuted_overlaps.csv")
    # Match by model ID so a different CSV row order can't swap panel results.
    if set(observed.index) != set(tests.index) or set(observed.index) != set(shuffled.columns):
        raise ValueError("Model IDs must match in all three input files.")
    tests = tests.loc[observed.index]
    shuffled = shuffled.loc[:, observed.index]
    if not shuffled.count().eq(tests["Permutations"]).all():
        raise ValueError("The saved shuffle count differs from the test summary.")
    return observed, tests, shuffled


def make_figure(observed, tests, shuffled):
    """Build the observed-overlap panel and five permutation histograms.

    Args:
        observed: Observed hub overlap and organism names by model.
        tests: Permutation summary with Bonferroni-adjusted p-values.
        shuffled: One column of shuffled overlaps per model.

    Returns:
        Matplotlib figure containing panels A through F.
    """
    plt.rcParams.update({"font.size": 12, "axes.titlesize": 15, "axes.labelsize": 13})
    fig, axes = plt.subplots(2, 3, figsize=(16, 9), layout="constrained")
    # Convert fractions to percentages so both parts use the same overlap units.
    names = observed["Organism"]
    ax = axes.flat[0]
    bars = ax.bar(names, observed["Overlap"] * 100, color="#00665F")
    ax.bar_label(bars, fmt="%.1f%%", padding=3)
    ax.set(title="Observed hub overlap", ylabel="Total-degree hubs retained (%)",
           ylim=(0, 112))
    ax.tick_params(axis="x", labelrotation=28)

    # Common bins and limits make the five shuffled distributions comparable.
    lowest_overlap = min(observed["Overlap"].min(), shuffled.min().min())
    lower = min(75, 5 * np.floor(100 * lowest_overlap / 5))
    bins = np.arange(lower, 101, 1)
    for ax, model in zip(list(axes.flat)[1:], observed.index):
        ax.hist(shuffled[model] * 100, bins=bins, color="#00665F", alpha=0.75,
                label="Random reciprocal assignments")
        ax.axvline(observed.loc[model, "Overlap"] * 100, color="#A13638",
                   linewidth=2, label="Observed overlap")
        ax.set(title=observed.loc[model, "Organism"], xlabel="Hub overlap (%)",
               ylabel="Number of permutations", xlim=(lower, 100.5), xticks=np.arange(lower, 101, 5))
        null_mean = shuffled[model].mean() * 100
        ax.axvline(null_mean, color="#222222", linestyle="--", linewidth=1.7,
                   label=f"Null mean: {null_mean:.1f}%")
        ax.legend(handles=ax.lines, loc="upper left", bbox_to_anchor=(0, 0.90),
                  fontsize=10, frameon=True, framealpha=1, edgecolor="none")
        adjusted_p = tests.loc[model, "Bonferroni p (five tests)"]
        ax.text(0.03, 0.96, f"Bonferroni-adjusted p = {adjusted_p:.4f}",
                transform=ax.transAxes, va="top",
                bbox={"facecolor": "white", "edgecolor": "none", "pad": 2})


    # Put panel letters outside the axes so they don't compete with titles.
    for ax, letter in zip(axes.flat, "ABCDEF"):
        ax.text(-0.16, 1.04, letter, transform=ax.transAxes, fontsize=22,
                fontweight="bold", ha="left", va="bottom", clip_on=False)
    return fig


def main():
    """Load the saved results and export PNG and PDF copies of Figure 1."""
    observed, tests, shuffled = load_results(ROOT / "data")
    fig = make_figure(observed, tests, shuffled)
    # Save next to the script so the output is easy to find from any directory.
    fig.savefig(ROOT / "individual_analysis_figure.png", dpi=300, bbox_inches="tight")
    fig.savefig(ROOT / "individual_analysis_figure.pdf", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
