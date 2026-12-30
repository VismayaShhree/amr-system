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

`run_need_adjust.py` weights each country's GDP by `(index / reference)^alpha`. The index is the simple average of per-pathogen resistance rates (each pathogen's pooled resistant/total over 12 qualifying pathogen+antibiotic pairs with ≥15-country GLASS coverage, 2017-2020, isolates ≥100). Using a per-pathogen average rather than a single global ratio prevents E. coli (many isolates, many antibiotics) from dominating the index. `alpha=0` is identical to the plain GDP split above.

Three changes from the previous prototype:

1. **(Escherichia coli, Tinidazole) removed** from qualifying pairs (12 pairs remain, down from 13).
2. **Index computed as simple average of per-pathogen rates** rather than one pooled ratio; E. coli counts as one pathogen alongside Klebsiella pneumoniae and Staphylococcus aureus.
3. **Minimum-sample rule**: countries with fewer than 5,000 total isolates over the qualifying pairs are treated as imputed. CYP, LUX, and LVA dropped out under this rule.
4. **Imputed-country invariant**: imputed countries pay exactly their alpha=0 amount at every alpha; only indexed countries shift relative to each other, while their combined payment stays fixed at their combined alpha=0 total.

Mid target ($363M/yr), all 31 countries, sorted by α=0.5 payment:

```
Code       Index    α=0 ($M)   α=0.25 ($M)   α=0.5 ($M)    Δ(0→0.5)
-------------------------------------------------------------------
USA      imputed      177.69        177.69       177.69  +     0.00
JPN       0.1978       25.61         27.27        28.60  +     2.99
DEU       0.0938       29.56         26.12        22.73      -6.83
ITA       0.3667       14.78         18.37        22.47  +     7.69
GBR       0.1313       23.15         22.25        21.06      -2.09
FRA       0.1684       19.52         19.96        20.11  +     0.59
CAN      imputed       13.40         13.40        13.40  +     0.00
ESP      imputed       11.03         11.03        11.03  +     0.00
POL       0.2547        6.01          6.82         7.62  +     1.61
NLD       0.0644        7.64          6.14         4.87      -2.77
BEL      imputed        4.19          4.19         4.19  +     0.00
IRL       0.1591        3.93          3.96         3.94  +     0.01
CZE       0.2480        2.26          2.54         2.82  +     0.57
DNK      imputed        2.72          2.72         2.72      -0.00
AUT       0.0978        3.38          3.02         2.66      -0.73
SWE       0.0665        3.91          3.17         2.53      -1.38
ROU      imputed        2.49          2.49         2.49  +     0.00
GRC       0.3446        1.62          1.98         2.39  +     0.77
PRT      imputed        2.01          2.01         2.01  +     0.00
HUN      imputed        1.42          1.42         1.42  +     0.00
FIN       0.0532        1.84          1.41         1.06      -0.77
SVK      imputed        0.89          0.89         0.89  +     0.00
HRV       0.2849        0.61          0.72         0.82  +     0.21
BGR      imputed        0.76          0.76         0.76  +     0.00
LTU       0.2401        0.56          0.62         0.68  +     0.13
LUX      imputed        0.58          0.58         0.58      -0.00
SVN      imputed        0.46          0.46         0.46  +     0.00
LVA      imputed        0.28          0.28         0.28  +     0.00
EST      imputed        0.27          0.27         0.27  +     0.00
CYP      imputed        0.25          0.25         0.25  +     0.00
MLT       0.1935        0.16          0.17         0.18  +     0.02
-------------------------------------------------------------------
TOTAL                 363.00        363.00       363.00
```

Limitations of this adjustment:

- 15 of 31 countries (about 60% of group GDP) have no index and are imputed at their plain GDP share.
- CYP, LUX, and LVA are imputed because they have fewer than 5,000 isolates over the qualifying pairs, not because they lack GLASS data entirely.
- GLASS data is 2017-2020 and a third-party copy stored in `phase-1-intelligence-layer/data/amr.db`; it has not been validated against the primary WHO source.
- The index depends on the pair set chosen (here: pathogen+antibiotic pairs with ≥15-country coverage, excluding E. coli/Tinidazole); a different threshold or exclusion list shifts every country's index.
- The choice of alpha is a policy decision, not a result; this tool shows scenarios only.
