import argparse
import sys
import os

sys.path.insert(0, os.path.dirname(__file__))
from gdp import load_gdp, G7_EU27
from fair_share import TARGETS, split_target


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--target", choices=["low", "mid", "high"], default="mid")
    parser.add_argument("--group", default="g7_eu27")
    args = parser.parse_args()

    if args.group.lower() != "g7_eu27":
        sys.exit(f"Unknown group: {args.group}")

    codes = G7_EU27
    gdp_data = load_gdp(codes)

    missing = [c for c in codes if c not in gdp_data]
    if missing:
        print(f"WARNING: missing GDP data for: {', '.join(missing)}")

    gdp_values = {c: gdp_data[c]["gdp"] for c in codes if c in gdp_data}
    target_usd = TARGETS[args.target]
    payments = split_target(target_usd, gdp_values)

    rows = []
    for code in codes:
        if code not in gdp_data:
            rows.append((code, "N/A", None, None, None))
        else:
            g = gdp_data[code]["gdp"]
            yr = gdp_data[code]["year"]
            total_gdp = sum(gdp_values.values())
            share_pct = 100.0 * g / total_gdp
            payment = payments[code]
            rows.append((code, str(yr), g / 1e9, share_pct, payment))

    # Sort by payment descending; missing go last
    rows.sort(key=lambda r: (r[4] is None, -(r[4] or 0)))

    print(f"\nFair-share payments — target: {args.target.upper()} (${target_usd}M/yr)")
    print(f"Group: G7+EU27 ({len(codes)} countries)")
    print()
    print(f"{'Code':<6}  {'Year':<6}  {'GDP (US$B)':>12}  {'Share %':>8}  {'Payment ($M)':>13}")
    print("-" * 54)

    total_payment = 0.0
    for code, yr, gdp_b, share, payment in rows:
        if gdp_b is None:
            print(f"{code:<6}  {'N/A':<6}  {'MISSING':>12}  {'':>8}  {'':>13}")
        else:
            print(f"{code:<6}  {yr:<6}  {gdp_b:>12.1f}  {share:>7.3f}%  {payment:>12.2f}")
            total_payment += payment

    print("-" * 54)
    print(f"{'TOTAL':<6}  {'':6}  {'':>12}  {'':>8}  {total_payment:>12.2f}")


if __name__ == "__main__":
    main()
