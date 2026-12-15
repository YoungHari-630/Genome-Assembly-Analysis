"""Render figures from the versioned presentation-derived and measured CSVs."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean, stdev

import matplotlib
matplotlib.use("Agg")

from matplotlib import pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MODES = ("reported", "reproduced")
COLORS = ("#215f9a", "#007a70", "#ad5514", "#7855a2", "#5d6d29")
MARKERS = ("o", "s", "^", "D", "P")
REPEATS = (0, 20, 40, 60, 80, 120, 150)
KS = (31, 51, 71, 91)
COMPARE = ("Team fixed k=21", "Team fixed k=33", "Team fixed k=55",
           "SPAdes fixed k=55", "SPAdes multi-k")
SPADES = COMPARE[-2:]

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "text.color": "#183044", "axes.labelcolor": "#183044",
    "xtick.color": "#38546a", "ytick.color": "#38546a",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#9aabb7", "axes.axisbelow": True,
    "grid.color": "#d8e3eb", "grid.linewidth": 0.75,
    "legend.frameon": False, "figure.facecolor": "#f7fafc",
    "axes.facecolor": "#ffffff", "savefig.facecolor": "#f7fafc",
})


def read(mode, file):
    with (ROOT / "results" / mode / f"{file}.csv").open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def grouped(rows, *keys):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[k] for k in keys)].append(row)
    return groups


def values(rows, key):
    return [float(row[key]) for row in rows if row.get(key)]


def average(rows, key):
    series = values(rows, key)
    return mean(series) if series else np.nan


def figure(title, panels=1, height=4.05):
    fig, axes = plt.subplots(1, panels, figsize=(8.25, height), squeeze=False)
    fig.subplots_adjust(left=.105, right=.97, top=.76, bottom=.23, wspace=.48)
    fig.text(.105, .90, title, size=17, weight="bold")
    return fig, axes[0]


def save(fig, mode, stem, source):
    tag = "PRESENTATION-DERIVED" if mode == "reported" else "INDEPENDENT REPRODUCTION"
    fig.text(.105, .064, f"{tag}  ·  {source}", fontsize=8, color="#38546a")
    out = ROOT / "figures" / mode / f"{stem}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150)
    plt.close(fig)


def line(ax, x, y, i, label, **kwargs):
    ax.plot(x, y, marker=MARKERS[i], color=COLORS[i], ms=5, lw=1.8,
            label=label, **kwargs)


def legend(ax, **kwargs):
    ax.legend(fontsize=8, **kwargs)


def cutoff(mode):
    historical = mode == "reported"
    if historical:
        rows = [r for r in read(mode, "exhaustive") if r["series"] == "cutoff"]
    else:
        rows = read(mode, "cutoff")
    fig, (ax,) = figure("Exhaustive search runtime")
    for i, method in enumerate(("Exhaustive", "Greedy", "DBG")):
        cases = [r for r in rows if r["method"] == method and r["status"] == "ok"]
        line(ax, [int(r["read_count"]) for r in cases], values(cases, "ms"), i, method)
    ax.axhline(5000, ls=":", color="#708393", label="5 s process budget")
    for r in rows:
        if r["status"] == "timeout":
            ax.scatter(int(r["read_count"]), 5000, marker="x", color=COLORS[0], zorder=5)
            ax.annotate("Timed out", (int(r["read_count"]), 5000),
                        xytext=(-11, 6), textcoords="offset points", ha="right", fontsize=8)
    ax.set(yscale="log", ylabel="Elapsed assembly time (ms)", xlabel="Reads",
           xticks=(9, 10, 11), ylim=(.03, 20000))
    ax.grid(axis="y")
    legend(ax, loc="upper center", bbox_to_anchor=(.5, 1.16), ncols=4)
    save(fig, mode, "exhaustive_runtime",
         "Presentation p. 34" if historical else "cutoff.csv · one trial per method and size")


def scaling(mode):
    historical = mode == "reported"
    rows = read(mode, "scaling")
    lengths = [500, 1000, 2000, 5000, 10000]
    groups = grouped(rows, "dna_bp", "method")
    source = "Presentation pp. 11, 28" if historical else "scaling.csv"
    for memory in (False, True):
        title = "Peak traced Python memory" if memory else "Greedy vs. DBG runtime scaling"
        fig, (ax,) = figure(title)
        for i, method in enumerate(("Greedy", "DBG")):
            series = [groups[(str(n), method)] for n in lengths]
            time_key = "mean_ms" if historical else "ms"
            if memory:
                key = "first_seed_kib" if historical else "kib"
                line(ax, lengths, [average(g, key) for g in series], i, method)
            else:
                error = [float(g[0]["sample_sd_ms"]) if historical
                         else stdev(values(g, "ms")) for g in series]
                ax.errorbar(lengths, [average(g, time_key) for g in series], yerr=error,
                            marker=MARKERS[i], color=COLORS[i], capsize=3, lw=1.8,
                            label=method)
        ax.set(xscale="log", xticks=lengths, xticklabels=[f"{n:,}" for n in lengths],
               xlabel="DNA length (bp)", ylabel="Peak allocation (KiB)" if memory
               else "Mean elapsed time (ms)")
        if memory:
            ax.set_ylim(bottom=0)
        else:
            ax.set_yscale("log")
        ax.grid(axis="y")
        legend(ax)
        detail = "first seed only" if memory else "3 seeds, error bars show sample SD"
        save(fig, mode, "memory_scaling" if memory else "runtime_scaling", f"{source} · {detail}")


def exact_count(rows, historical):
    return int(sum(values(rows, "exact_count" if historical else "exact")))


def repeats(mode):
    historical = mode == "reported"
    groups = grouped(read(mode, "repeats"), "repeat_bp", "method")
    methods = ("Greedy",) + tuple(f"DBG k={k}" for k in KS)
    matrix = np.array([[exact_count(groups[(str(r), m)], historical) for r in REPEATS]
                       for m in methods])
    fig, (ax,) = figure("Exact recovery by repeat length", height=4.25)
    for i, (method, counts) in enumerate(zip(methods, matrix)):
        line(ax, REPEATS, counts, i, method, alpha=.84,
             linestyle=("-", "--", "-.", ":", (0, (5, 2, 1, 2)))[i])
    ax.set(xlabel="Repeat length (bp)", ylabel="Exact recoveries (of 5)",
           xticks=REPEATS, yticks=range(6), ylim=(-.3, 5.5))
    ax.grid(axis="y")
    legend(ax, loc="upper center", bbox_to_anchor=(.5, 1.16), ncols=5)
    source = "Presentation p. 12" if historical else "repeats.csv · 5 seeds per condition"
    save(fig, mode, "repeat_recovery", source)

    fig, (ax,) = figure("Exact recovery by k-mer size", height=4.35)
    fig.subplots_adjust(right=.88)
    raster = ax.imshow(matrix[1:], vmin=0, vmax=5, cmap="Blues", aspect="auto")
    for i, row in enumerate(matrix[1:]):
        for j, value in enumerate(row):
            ax.text(j, i, f"{value}/5", color="white" if value >= 3 else "#183044",
                    ha="center", va="center", weight="medium")
    ax.set(xticks=range(len(REPEATS)), xticklabels=REPEATS, xlabel="Repeat length (bp)",
           yticks=range(len(KS)), yticklabels=KS, ylabel="k (bp)")
    fig.colorbar(raster, ax=ax, label="Exact recoveries (of 5)", ticks=range(6))
    save(fig, mode, "kmer_recovery", source)

    fig, axes = figure("Missing k-mers and graph fragmentation", panels=3, height=4.45)
    fig.subplots_adjust(bottom=.26, wspace=.32)
    settings = [(0, 31), (0, 51), (0, 71), (0, 91), (40, 31), (40, 51)]
    for yaxis, field, color, ax in zip(
        ("Missing k-mers", "Weak components", "Branch nodes"),
        ("missing_reference_kmers", "weak_components", "branch_nodes"), COLORS, axes,
    ):
        heights = [average(groups[(str(rep), f"DBG k={k}")],
                           ("mean_" if historical else "") + field) for rep, k in settings]
        ax.bar(range(len(settings)), heights, color=color, width=.72)
        for j, value in enumerate(heights):
            ax.text(j, 0 if np.isnan(value) else value,
                    "n/a" if np.isnan(value) else f"{value:g}",
                    ha="center", va="bottom", fontsize=7, color="#183044")
        ax.set(xticks=range(len(settings)), xticklabels=[f"{r}/{k}" for r, k in settings],
               xlabel="Repeat / k (bp)", ylim=(0, max(1, np.nanmax(heights) * 1.21)))
        ax.set_title(f"Mean {yaxis.lower()}", fontsize=10, pad=8)
        ax.tick_params(axis="x", labelrotation=45, labelsize=8)
        ax.grid(axis="y")
    save(fig, mode, "graph_diagnostics",
         "Presentation pp. 13, 29 · n/a means unpublished" if historical else "repeats.csv · means across 5 seeds")


def spades(mode):
    historical = mode == "reported"
    rows = read(mode, "spades_comparison")
    groups = grouped(rows, "repeat_bp", "method")
    fig, (ax,) = figure("SPAdes single-k vs. multi-k at 20×", height=4.25)
    offsets = np.arange(len(REPEATS))
    for i, (method, shift) in enumerate(zip(SPADES, (-.19, .19))):
        exact = [exact_count(groups[(str(r), method)], historical) for r in REPEATS]
        bars = ax.bar(offsets + shift, exact, width=.35, color=COLORS[i], label=method)
        ax.bar_label(bars, fontsize=8, padding=2)
    ax.set(xticks=offsets, xticklabels=REPEATS, xlabel="Repeat length (bp)",
           ylabel="Exact recoveries (of 5 planned)", ylim=(0, 6))
    legend(ax, loc="upper right")
    ax.grid(axis="y")
    save(fig, mode, "spades_recovery",
         "Presentation pp. 16–17" if historical else "spades_comparison.csv")

    coverage = read(mode, "coverage" if historical else "spades_coverage")
    groups_cov = grouped(coverage, "coverage_x", "method")
    depths = (5, 10, 15, 20, 40)
    fig, axes = figure("Coverage, recovery and execution failures", panels=2, height=4.4)
    for i, (method, shift) in enumerate(zip(SPADES, (-.19, .19))):
        by_depth = [groups_cov[(str(depth), method)] for depth in depths]
        exact = [exact_count(cases, historical) for cases in by_depth]
        errors = [int(sum(values(cases, "execution_errors"))) if historical
                  else sum(r["status"] not in ("ok", "no_contigs") for r in cases)
                  for cases in by_depth]
        for ax, counts in zip(axes, (exact, errors)):
            bars = ax.bar(np.arange(len(depths)) + shift, counts, width=.36,
                          color=COLORS[i], label=method.removeprefix("SPAdes "))
            ax.bar_label(bars, fontsize=7, padding=2)
    for ax, label in zip(axes, ("Exact recoveries", "Execution errors")):
        ax.set(xticks=range(len(depths)), xticklabels=depths, ylabel=f"{label} (of 15)",
               xlabel="Nominal coverage (×)", ylim=(0, 17))
        ax.grid(axis="y")
    legend(axes[0], loc="upper left")
    save(fig, mode, "coverage_recovery",
         "Presentation pp. 19, 27, 32" if historical else "spades_coverage.csv · planned denominators")

    if historical:
        comp = [average(groups[("all", method)], "mean_ms") for method in SPADES]
        overall = read(mode, "coverage_runtime")
        cov_times = [average([r for r in overall if r["method"] == m], "mean_ms") for m in SPADES]
        paired_counts = [35, 59]
    else:
        def paired_means(cases, keys):
            matched = [g for g in grouped(cases, *keys).values()
                       if len(g) == 2 and all(r["status"] == "ok" for r in g)]
            combined = [r for g in matched for r in g]
            return [average([r for r in combined if r["method"] == m], "ms")
                    for m in SPADES], len(matched)

        comp, n_comp = paired_means([r for r in rows if r["method"] in SPADES],
                                    ("repeat_bp", "seed"))
        cov_times, n_cov = paired_means(coverage, ("coverage_x", "repeat_bp", "seed"))
        paired_counts = [n_comp, n_cov]
    fig, (ax,) = figure("SPAdes runtime trade-off", height=4.3)
    peak = max(comp + cov_times)
    for i, method in enumerate(SPADES):
        bars = ax.bar(np.arange(2) + (-.18 if i == 0 else .18),
                      [comp[i], cov_times[i]], width=.34, color=COLORS[i], label=method)
        ax.bar_label(bars, fmt="%.0f", padding=3, fontsize=8)
    ax.set(xticks=(0, 1), xticklabels=[f"20× repeat comparison\n{paired_counts[0]} paired inputs",
                                      f"Coverage sweep\n{paired_counts[1]} paired inputs"],
           ylabel="Mean process elapsed time (ms)", ylim=(0, peak * 1.32))
    legend(ax, loc="upper left")
    ax.grid(axis="y")
    save(fig, mode, "spades_runtime",
         "Presentation pp. 21, 24–25" if historical else "Comparison and coverage CSVs · both schedules returned OK")


def main():
    for mode in MODES:
        cutoff(mode)
        scaling(mode)
        repeats(mode)
        if (ROOT / "results" / mode / "spades_comparison.csv").exists() and (
            ROOT / "results" / mode / ("coverage.csv" if mode == "reported" else "spades_coverage.csv")
        ).exists():
            spades(mode)


if __name__ == "__main__":
    main()
