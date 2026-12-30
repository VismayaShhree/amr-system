import json
import os
import urllib.request

# World Bank indicator for nominal GDP, current US dollars
_INDICATOR = "NY.GDP.MKTP.CD"
_CACHE = os.path.join(os.path.dirname(__file__), "data", "gdp.json")

G7 = ["USA", "JPN", "DEU", "GBR", "FRA", "ITA", "CAN"]

EU27 = [
    "AUT", "BEL", "BGR", "HRV", "CYP", "CZE", "DNK", "EST", "FIN", "FRA",
    "DEU", "GRC", "HUN", "IRL", "ITA", "LVA", "LTU", "LUX", "MLT", "NLD",
    "POL", "PRT", "ROU", "SVK", "SVN", "ESP", "SWE",
]

G7_EU27 = sorted(set(G7 + EU27))

print(f"G7_EU27 unique countries: {len(G7_EU27)}")


def _fetch_raw(country_codes):
    codes = ";".join(country_codes)
    base = (
        f"https://api.worldbank.org/v2/country/{codes}/indicator/{_INDICATOR}"
        f"?format=json&per_page=500"
    )
    all_records = []
    page = 1
    while True:
        url = f"{base}&page={page}"
        with urllib.request.urlopen(url) as resp:
            data = json.loads(resp.read().decode())
        meta = data[0]
        records = data[1] or []
        all_records.extend(records)
        if page >= meta.get("pages", 1):
            break
        page += 1
    return [{"pages": 1, "total": len(all_records)}, all_records]


def _load_raw(country_codes, refresh):
    if not refresh and os.path.exists(_CACHE):
        with open(_CACHE) as f:
            return json.load(f)
    data = _fetch_raw(country_codes)
    os.makedirs(os.path.dirname(_CACHE), exist_ok=True)
    with open(_CACHE, "w") as f:
        json.dump(data, f)
    return data


def load_gdp(country_codes, refresh=False):
    """Return {code: {"gdp": value, "year": year}} using most recent non-null value."""
    raw = _load_raw(country_codes, refresh)
    # World Bank JSON: [metadata, [records]]
    records = raw[1] if isinstance(raw, list) and len(raw) > 1 else []
    best = {}
    for rec in records:
        code = rec.get("countryiso3code") or (rec.get("country") or {}).get("id", "")
        value = rec.get("value")
        year = rec.get("date")
        if not code or value is None:
            continue
        year = int(year)
        if code not in best or year > best[code]["year"]:
            best[code] = {"gdp": value, "year": year}
    return best
