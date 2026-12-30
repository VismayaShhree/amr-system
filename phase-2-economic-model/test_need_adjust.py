import pytest
from fair_share import split_target
from need_adjust import adjusted_split

GDP = {"USA": 25e12, "DEU": 4e12, "FRA": 3e12, "CYP": 0.03e12}
INDEX = {"USA": 0.20, "DEU": 0.15, "FRA": 0.25}  # CYP has no index
TARGET = 363.0


def test_alpha_zero_equals_plain_split():
    plain = split_target(TARGET, GDP)
    adjusted = adjusted_split(TARGET, GDP, INDEX, alpha=0)
    for c in GDP:
        assert abs(plain[c] - adjusted[c]) < 1e-9, f"mismatch for {c}"


def test_payments_sum_to_target():
    for alpha in [0.0, 0.25, 0.5, 1.0]:
        result = adjusted_split(TARGET, GDP, INDEX, alpha=alpha)
        total = sum(result.values())
        assert abs(total - TARGET) < 1e-9, f"sum={total} != {TARGET} at alpha={alpha}"


def test_no_index_country_gets_reference_factor():
    # CYP has no index; at any alpha, its weight = gdp * 1.
    # A country at exactly the reference index also gets weight = gdp * 1.
    # Build a scenario where one country is exactly at the GDP-weighted mean.
    gdp = {"A": 1.0, "B": 1.0, "C": 1.0}
    # GDP-weighted mean of A and B = (1*0.2 + 1*0.2)/2 = 0.2
    idx = {"A": 0.2, "B": 0.2}  # C imputed
    for alpha in [0.25, 0.5, 1.0]:
        result = adjusted_split(1000.0, gdp, idx, alpha=alpha)
        # A and C should get identical payments (A is at reference, C is imputed)
        assert abs(result["A"] - result["C"]) < 1e-9, (
            f"alpha={alpha}: A={result['A']:.6f} C={result['C']:.6f}"
        )


def test_negative_alpha_raises():
    with pytest.raises(ValueError, match="alpha"):
        adjusted_split(TARGET, GDP, INDEX, alpha=-0.1)


def test_index_zero_raises():
    bad_index = {"USA": 0.0, "DEU": 0.15}
    with pytest.raises(ValueError, match="index"):
        adjusted_split(TARGET, GDP, bad_index, alpha=0.5)


def test_imputed_payment_unchanged_at_all_alphas():
    # CYP is imputed; it must pay exactly its alpha=0 amount at every alpha.
    alpha0 = adjusted_split(TARGET, GDP, INDEX, alpha=0)
    for alpha in [0.25, 0.5, 1.0]:
        result = adjusted_split(TARGET, GDP, INDEX, alpha=alpha)
        assert abs(result["CYP"] - alpha0["CYP"]) < 1e-9, (
            f"alpha={alpha}: CYP={result['CYP']:.9f} != alpha0={alpha0['CYP']:.9f}"
        )


def test_indexed_combined_payment_unchanged():
    # Combined payment of indexed countries (USA, DEU, FRA) must equal their
    # combined alpha=0 payment at every alpha.
    alpha0 = adjusted_split(TARGET, GDP, INDEX, alpha=0)
    indexed_alpha0 = sum(alpha0[c] for c in INDEX if c in GDP)
    for alpha in [0.25, 0.5, 1.0]:
        result = adjusted_split(TARGET, GDP, INDEX, alpha=alpha)
        indexed_total = sum(result[c] for c in INDEX if c in GDP)
        assert abs(indexed_total - indexed_alpha0) < 1e-9, (
            f"alpha={alpha}: indexed total={indexed_total:.9f} != alpha0={indexed_alpha0:.9f}"
        )
