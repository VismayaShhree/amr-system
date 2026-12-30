import pytest
from fair_share import split_target

GDP = {"A": 25, "B": 5, "C": 2}
TARGET = 363


def test_payments_sum_to_target():
    payments = split_target(TARGET, GDP)
    assert abs(sum(payments.values()) - TARGET) < 1e-9


def test_proportions():
    payments = split_target(TARGET, GDP)
    total_gdp = sum(GDP.values())
    for country, gdp in GDP.items():
        expected = TARGET * gdp / total_gdp
        assert abs(payments[country] - expected) < 1e-9


def test_empty_dict_raises():
    with pytest.raises(ValueError, match="empty"):
        split_target(TARGET, {})


def test_negative_gdp_raises():
    with pytest.raises(ValueError, match="Negative GDP"):
        split_target(TARGET, {"A": 25, "B": -1})


def test_zero_total_raises():
    with pytest.raises(ValueError, match="zero"):
        split_target(TARGET, {"A": 0, "B": 0})
