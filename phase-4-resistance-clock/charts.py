"""
Generate two charts in data/:
  index_over_time.png  – index by year for 8 selected countries
  clock_status.png     – bar chart of status counts per threshold
"""

import collections
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(__file__)
INDEX_CSV = os.path.join(BASE, "data", "resistance_index.csv")
CLOCK_CSV = os.path.join(BASE, "data", "clock.csv")
OUT_INDEX = os.path.join(BASE, "data", "index_over_time.png")
OUT_CLOCK = os.path.join(BASE, "data", "clock_status.png")

# 8 countries chosen to span the full resistance range present in the data:
# Greece and Italy (high), Poland and Spain (medium-high),
# France and United Kingdom (medium), Germany and Sweden (low).
COUNTRIES = [
    "Greece", "Italy", "Poland", "Spain",
    "France", "United Kingdom", "Germany", "Sweden",
]


def load_index():
    with open(INDEX_CSV, newline="") as f:
        return list(csv.DictReader(f))


def load_clock():
    with open(CLOCK_CSV, newline="") as f:
        return list(csv.DictReader(f))


def chart_index(rows):
    # country -> sorted list of (year, index)
    data = collections.defaultdict(list)
    for r in rows:
        data[r["country"]].append((int(r["year"]), float(r["index"])))
    for v in data.values():
        v.sort()

    fig, ax = plt.subplots(figsize=(10, 6))
    for country in COUNTRIES:
        pts = data.get(country, [])
        if not pts:
            print(f"  WARNING: no index rows for {country}", file=sys.stderr)
            continue
        yrs = [p[0] for p in pts]
        idx = [p[1] for p in pts]
        ax.plot(yrs, idx, marker="o", markersize=4, linewidth=1.5, label=country)

    ax.set_xlabel("Year")
    ax.set_ylabel("mean % non-susceptible (intermediate + resistant)")
    ax.set_title("Resistance Index by Country, 1999–2019\n"
                 "(EARS-Net, inpatient invasive isolates, I+R, Zenodo 14224680)")
    ax.legend(loc="upper left", fontsize=9)
    ax.set_ylim(bottom=0)
    ax.grid(True, linestyle="--", alpha=0.4)
    fig.tight_layout()
    fig.savefig(OUT_INDEX, dpi=150)
    plt.close(fig)
    print(f"Saved {OUT_INDEX}")


def chart_clock(rows):
    statuses   = ["already_crossed", "no_upward_trend", "projected", "beyond_horizon"]
    thresholds = [0.25, 0.50]
    labels_th  = ["25%", "50%"]
    colors     = ["#d62728", "#1f77b4", "#2ca02c", "#ff7f0e"]

    counts = {}
    for th in thresholds:
        th_rows  = [r for r in rows if float(r["threshold"]) == th]
        counts[th] = {s: sum(1 for r in th_rows if r["status"] == s) for s in statuses}

    n_groups = len(statuses)
    bar_w    = 0.35
    import numpy as np
    x = np.arange(n_groups)

    fig, ax = plt.subplots(figsize=(10, 6))
    for i, (th, label) in enumerate(zip(thresholds, labels_th)):
        vals = [counts[th][s] for s in statuses]
        bars = ax.bar(x + i * bar_w - bar_w / 2, vals, bar_w,
                      label=f"Threshold {label}", color=colors, alpha=0.85)
        ax.bar_label(bars, padding=2, fontsize=9)

    ax.set_xticks(x)
    ax.set_xticklabels([s.replace("_", "\n") for s in statuses], fontsize=10)
    ax.set_ylabel("Number of series")
    ax.set_title("Clock Status Counts by Threshold\n"
                 "(non-susceptible I+R, Zenodo 14224680, inpatient invasive)")
    ax.legend()
    ax.grid(True, axis="y", linestyle="--", alpha=0.4)
    fig.tight_layout()
    fig.savefig(OUT_CLOCK, dpi=150)
    plt.close(fig)
    print(f"Saved {OUT_CLOCK}")


def main():
    index_rows = load_index()
    clock_rows = load_clock()
    chart_index(index_rows)
    chart_clock(clock_rows)


if __name__ == "__main__":
    main()
