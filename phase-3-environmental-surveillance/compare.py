"""
Human vs animal AMR comparison for Salmonella, EFSA/ECDC 2024.
Reads data/salmonella_harmonized.csv; writes data/human_vs_animal.csv and
data/human_vs_animal.png.
"""

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

DATA_IN = "data/salmonella_harmonized.csv"
CSV_OUT = "data/human_vs_animal.csv"
PNG_OUT = "data/human_vs_animal.png"

DRUGS = ["ampicillin", "ciprofloxacin", "tetracycline", "cefotaxime"]
ANIMAL_HOSTS = {"pigs", "broilers", "laying hens", "turkeys", "cattle"}
MIN_N = 30


def load_filtered(df: pd.DataFrame) -> pd.DataFrame:
    return df[
        (df["level"] == "country")
        & (df["is_overall"] == True)
        & (df["year"] == 2024)
        & (df["low_n"] == False)
        & (df["antibiotic_std"].isin(DRUGS))
    ]


def pool_animal(df: pd.DataFrame) -> pd.DataFrame:
    animal = df[
        (df["source_type"] == "animal")
        & (df["host_or_matrix"].isin(ANIMAL_HOSTS))
    ]
    agg = (
        animal.groupby(["country", "antibiotic_std"], as_index=False)
        .agg(animal_n=("n_tested", "sum"), animal_res=("n_resistant", "sum"))
    )
    agg["animal_pct"] = (agg["animal_res"] / agg["animal_n"] * 100).round(2)
    return agg


def get_human(df: pd.DataFrame) -> pd.DataFrame:
    human = df[df["source_type"] == "human"].copy()
    human = human.rename(
        columns={
            "n_tested": "human_n",
            "n_resistant": "human_res",
            "percent_resistant": "human_pct",
        }
    )
    return human[["country", "antibiotic_std", "human_n", "human_res", "human_pct"]]


def merge_and_filter(human: pd.DataFrame, animal: pd.DataFrame) -> pd.DataFrame:
    merged = human.merge(animal, on=["country", "antibiotic_std"])
    keep = (merged["human_n"] >= MIN_N) & (merged["animal_n"] >= MIN_N)
    return merged[keep].copy()


def make_csv(df: pd.DataFrame) -> None:
    out = df[
        ["country", "antibiotic_std", "human_n", "human_pct", "animal_n", "animal_pct"]
    ].rename(columns={"antibiotic_std": "drug"})
    out.to_csv(CSV_OUT, index=False)
    print(out.to_string(index=False))


def make_plot(df: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, len(DRUGS), figsize=(5 * len(DRUGS), 5), sharey=False)
    for ax, drug in zip(axes, DRUGS):
        sub = df[df["antibiotic_std"] == drug]
        if sub.empty:
            ax.set_title(drug)
            continue
        ax.scatter(sub["animal_pct"], sub["human_pct"], zorder=3)
        for _, row in sub.iterrows():
            ax.annotate(
                row["country"],
                (row["animal_pct"], row["human_pct"]),
                fontsize=6,
                textcoords="offset points",
                xytext=(3, 3),
            )
        lim = max(sub["animal_pct"].max(), sub["human_pct"].max()) * 1.1
        lim = max(lim, 5)
        ax.plot([0, lim], [0, lim], "k--", linewidth=0.8, label="y = x")
        ax.set_xlim(0, lim)
        ax.set_ylim(0, lim)
        ax.set_xlabel("Animal %R")
        ax.set_ylabel("Human %R")
        ax.set_title(drug)
        ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(PNG_OUT, dpi=150)
    plt.close(fig)


def print_stats(df: pd.DataFrame) -> None:
    print("\nCountries and Spearman correlations per drug:")
    print(f"{'Drug':<20} {'n_countries':>11} {'rho':>8} {'p':>10}")
    print("-" * 52)
    for drug in DRUGS:
        sub = df[df["antibiotic_std"] == drug]
        n = len(sub)
        if n >= 3:
            rho, p = stats.spearmanr(sub["animal_pct"], sub["human_pct"])
            print(f"{drug:<20} {n:>11} {rho:>8.3f} {p:>10.4f}")
        else:
            print(f"{drug:<20} {n:>11} {'NA':>8} {'NA':>10}")


def main() -> None:
    df = pd.read_csv(DATA_IN)
    filtered = load_filtered(df)
    human = get_human(filtered)
    animal = pool_animal(filtered)
    merged = merge_and_filter(human, animal)
    make_csv(merged)
    make_plot(merged)
    print_stats(merged)
    print(f"\nWrote {CSV_OUT} and {PNG_OUT}")


if __name__ == "__main__":
    main()
