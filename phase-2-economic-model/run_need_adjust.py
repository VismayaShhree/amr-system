import sys
import os

sys.path.insert(0, os.path.dirname(__file__))

from gdp import load_gdp, G7_EU27
from fair_share import TARGETS
from need_adjust import load_resistance_index, adjusted_split

ALPHAS = [0.0, 0.25, 0.5]


def main():
    target = TARGETS["mid"]
    codes = G7_EU27

    gdp_data = load_gdp(codes)
    pairs, index_by_country = load_resistance_index()

    gdp_values = {c: gdp_data[c]["gdp"] for c in codes if c in gdp_data}
    missing_gdp = [c for c in codes if c not in gdp_data]
    if missing_gdp:
        print(f"WARNING: missing GDP: {', '.join(missing_gdp)}")

    payments = {a: adjusted_split(target, gdp_values, index_by_country, a) for a in ALPHAS}

    # Imputation stats
    imputed = [c for c in codes if c not in index_by_country]
    total_gdp = sum(gdp_values.values())
    imputed_gdp = sum(gdp_values.get(c, 0) for c in imputed)
    imputed_gdp_pct = 100.0 * imputed_gdp / total_gdp if total_gdp else 0

    print(f"\nFair-share with resistance adjustment — mid target (${target}M/yr)")
    print(f"Pairs used: {len(pairs)}  |  Countries with index: {len(index_by_country)}/19")
    print(f"Imputed (no GLASS data): {len(imputed)} of {len(codes)} countries "
          f"({imputed_gdp_pct:.1f}% of group GDP)")
    print()

    hdr = f"{'Code':<6}  {'Index':>8}  {'α=0 ($M)':>10}  {'α=0.25 ($M)':>12}  {'α=0.5 ($M)':>11}  {'Δ(0→0.5)':>10}"
    print(hdr)
    print("-" * len(hdr))

    totals = {a: 0.0 for a in ALPHAS}
    rows = []
    for c in sorted(codes):
        if c not in gdp_values:
            continue
        idx_str = f"{index_by_country[c]:.4f}" if c in index_by_country else "imputed"
        p0 = payments[0.0][c]
        p25 = payments[0.25][c]
        p5 = payments[0.5][c]
        delta = p5 - p0
        rows.append((c, idx_str, p0, p25, p5, delta))
        for a, p in zip(ALPHAS, [p0, p25, p5]):
            totals[a] += p

    # Sort by alpha=0.5 payment descending
    rows.sort(key=lambda r: -r[4])
    for c, idx_str, p0, p25, p5, delta in rows:
        sign = "+" if delta >= 0 else ""
        print(f"{c:<6}  {idx_str:>8}  {p0:>10.2f}  {p25:>12.2f}  {p5:>11.2f}  {sign}{delta:>9.2f}")

    print("-" * len(hdr))
    t0, t25, t5 = totals[0.0], totals[0.25], totals[0.5]
    print(f"{'TOTAL':<6}  {'':>8}  {t0:>10.2f}  {t25:>12.2f}  {t5:>11.2f}  {'':>10}")
    print()
    print(f"Imputed countries ({len(imputed)}): {', '.join(sorted(imputed))}")


if __name__ == "__main__":
    main()
