# TARGETS from Outterson "fair share" G7+EU27 update — see SOURCES.md
TARGETS = {"low": 258, "mid": 363, "high": 562}  # US$ millions per year


def split_target(target_usd_millions, gdp_by_country):
    """Return each country's payment (US$ millions) proportional to its GDP share."""
    if not gdp_by_country:
        raise ValueError("gdp_by_country must not be empty")
    for country, gdp in gdp_by_country.items():
        if gdp < 0:
            raise ValueError(f"Negative GDP for {country}: {gdp}")
    total = sum(gdp_by_country.values())
    if total == 0:
        raise ValueError("Total GDP is zero")
    return {c: target_usd_millions * (g / total) for c, g in gdp_by_country.items()}
