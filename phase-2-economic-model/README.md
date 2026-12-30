# Phase 2: Economic Model

## Purpose

Build a subscription-payment model for antibiotic access where payment does not depend on volume sold. Use real country data to estimate what each G7+EU27 country would owe per year for a new priority antibiotic, and compare that figure against the cost of development and existing pull-incentive proposals (PASTEUR Act, UK NICE subscription). The current prototype allocates a published yearly target across countries in proportion to nominal GDP, as a first-order scenario for fair-share burden sharing.

## Status

Prototype: GDP-proportional fair share only; no resistance adjustment yet.

## How to run

```
python run_fair_share.py --target low|mid|high --group g7_eu27
python -m pytest -q
```

## Inputs

- **GDP**: World Bank indicator `NY.GDP.MKTP.CD` — nominal GDP in current US dollars, retrieved 2026-12-30. Most recent non-null year per country (2025 for all 31 countries in this run).
- **Yearly targets**: US$258M (low), US$363M (mid), US$562M (high) from the G7+EU27 fair-share update listed in SOURCES.md.

## Results

Mid target (US$363M/yr), top 8 countries by payment, 2025 GDP data:

```
Code    Year      GDP (US$B)   Share %   Payment ($M)
------------------------------------------------------
USA     2025         30769.7   48.949%        177.69
DEU     2025          5118.5    8.143%         29.56
JPN     2025          4435.2    7.056%         25.61
GBR     2025          4008.8    6.377%         23.15
FRA     2025          3379.8    5.377%         19.52
ITA     2025          2559.4    4.072%         14.78
CAN     2025          2321.2    3.693%         13.40
ESP     2025          1909.7    3.038%         11.03
------------------------------------------------------
TOTAL                                         363.00
```

Full 31-country table: run `python run_fair_share.py --target mid`.

## Limitations

- The yearly targets come from published estimates that disagree widely; this tool shows scenarios, not a policy recommendation.
- Under a pure GDP rule the US pays about half of the total; this follows from the formula.
- Ireland's nominal GDP is inflated by multinational accounting, so its share is probably overstated; gross national income would avoid this and is not used yet.
- GDP is nominal and uses the most recent year with data (2025 here); purchasing-power GDP would shift shares toward poorer countries.
- The EU27 members are treated as separate countries; the source's treatment of the EU as a bloc has not been checked.
- The sources in SOURCES.md are marked "not yet read in full".
- Resistance data from Phase 1 is not used yet.
