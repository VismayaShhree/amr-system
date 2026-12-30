# Phase 2: Economic Model

## Purpose

Build a subscription-payment model for antibiotic access where payment does not depend on volume sold. Use real country data to estimate what each G7+EU27 country would owe per year for a new priority antibiotic, and compare that figure against the cost of development and existing pull-incentive proposals (PASTEUR Act, UK NICE subscription). The current prototype allocates a published yearly target across countries in proportion to nominal GDP, as a first-order scenario for fair-share burden sharing.

## Status

Prototype: GDP-proportional fair share only; no resistance adjustment yet.

## How to run

```
python run_fair_share.py --target low|mid|high --group g7_eu27
python run_need_adjust.py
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

## Resistance adjustment (demonstration)

`run_need_adjust.py` weights each country's GDP by `(index / reference)^alpha`, where `index` is the fraction of resistant isolates over 13 pathogen+antibiotic pairs with ≥15-country GLASS coverage (2017-2020, isolates ≥100). `alpha=0` is identical to the plain GDP split above.

Mid target ($363M/yr), all 31 countries, sorted by α=0.5 payment:

```
Code       Index    α=0 ($M)   α=0.25 ($M)   α=0.5 ($M)    Δ(0→0.5)
-------------------------------------------------------------------
USA      imputed      177.69        178.50       178.77  +     1.09
GBR       0.2056       23.15         24.45        25.74  +     2.59
JPN       0.1644       25.61         25.58        25.47      -0.14
DEU       0.1233       29.56         27.47        25.45      -4.10
ITA       0.3110       14.78         17.31        20.21  +     5.43
FRA       0.1286       19.52         18.33        17.17      -2.35
CAN      imputed       13.40         13.47        13.49  +     0.08
ESP      imputed       11.03         11.08        11.10  +     0.07
POL       0.1998        6.01          6.30         6.59  +     0.58
NLD       0.0818        7.64          6.41         5.36      -2.28
BEL      imputed        4.19          4.21         4.22  +     0.03
IRL       0.1734        3.93          3.98         4.01  +     0.08
SWE       0.1087        3.91          3.52         3.16      -0.75
AUT       0.1134        3.38          3.08         2.79      -0.59
DNK      imputed        2.72          2.73         2.74  +     0.02
CZE       0.2067        2.26          2.39         2.52  +     0.26
ROU      imputed        2.49          2.50         2.51  +     0.02
PRT      imputed        2.01          2.02         2.03  +     0.01
GRC       0.2179        1.62          1.74         1.86  +     0.23
HUN      imputed        1.42          1.43         1.43  +     0.01
FIN       0.0805        1.84          1.54         1.28      -0.56
SVK      imputed        0.89          0.90         0.90  +     0.01
BGR      imputed        0.76          0.76         0.76  +     0.00
HRV       0.2044        0.61          0.65         0.68  +     0.07
LTU       0.2109        0.56          0.59         0.63  +     0.07
LUX       0.1538        0.58          0.57         0.56      -0.02
SVN      imputed        0.46          0.47         0.47  +     0.00
CYP       0.3874        0.25          0.31         0.38  +     0.13
LVA       0.1944        0.28          0.30         0.31  +     0.02
EST      imputed        0.27          0.27         0.27  +     0.00
MLT       0.1451        0.16          0.16         0.15      -0.01
-------------------------------------------------------------------
TOTAL                 363.00        363.00       363.00
```

Limitations of this adjustment:

- 12 of 31 countries (about 60% of group GDP) have no GLASS data and are imputed at the reference index.
- GLASS data is 2017-2020 and a third-party copy stored in `phase-1-intelligence-layer/data/amr.db`; it has not been validated against the primary WHO source.
- The index depends on the pair set chosen (here: pathogen+antibiotic pairs with ≥15-country coverage); a different threshold shifts every country's index.
- The choice of alpha is a policy decision, not a result; this tool shows scenarios only.
