# Methodology

Independent research by Craig Thompson Omondi Otieno.

## Data and preparation
The surveillance file contains 6,110 county-month records across 47 counties, March 2015–December 2025. The repository describes 6,204 records starting January 2015; the discrepancy remains documented. No case counts or population denominators were available. Annual summaries are equal-weight means of monthly county rates. 2015 is incomplete. Elevation was excluded from the primary predictive models because of provenance concerns.

## Survey analysis
KMIS 2020 and KDHS 2022 were obtained directly from The DHS Program, with their geographic and geospatial covariate files. Complex survey weights, strata and clusters were used for eligible aggregate indicators. Estimates remain provisional pending reconciliation with published benchmarks. Maternal IPTp indicators were excluded from the public dashboard pending recode verification. GPS displacement limits spatial precision. No individual records or cluster coordinates are included in the application.

## Statistical and spatial modelling
Spatial autocorrelation and local spatial analyses are exploratory. Statistical and spatiotemporal models were compared on the 2024–2025 holdout; ST_MRF was selected using rolling-origin validation. Predictions use observed covariates, not forecast covariates. The geographical spatial-surface extrapolation was unstable and is not used for prediction. Aggregated county prediction bounds are not national prediction intervals.

## Transmission and intervention simulation
The Ross–Macdonald SIS–SEI system and extended intervention model are exploratory, uncalibrated mechanistic simulations. ITNs affect biting and mosquito mortality; IRS affects mosquito mortality; improved treatment increases recovery; larval source management reduces mosquito recruitment. The reference scenario means no additional modelled intervention, not actual absence of control. Hypothetical effectiveness is not empirical effectiveness. Parameter-sample fractions below R0 = 1 are not probabilities of elimination.

## Environmental incidence gaps and ITN scenarios
Environmental benchmark predictions exclude ITN coverage and elevation. Rolling-origin calibration uses 2021–2023; the fixed holdout is 2024–2025. The primary benchmark has weak holdout performance and positive bias; alternative models with temporal and county terms perform better. No county met all strict screening criteria. Gap classifications are exploratory rather than evidence of successful prevention.
The retrospective coverage scenarios use a climate-adjusted county and month-year fixed-effects model with log(incidence + 1), county-clustered uncertainty and supported county historical coverage ranges. The same coverage shift is applied to each month. The contemporaneous association is negative; lagged associations are inconclusive. The contrasts are fitted comparisons, not causal effects, infections averted or forecasts. County-level observed coverage is supplied surveillance information, not a direct measure of all intervention exposure.

## Validation
Scripts 06–10: 119 numerical and structural checks; Script 11: 21 checks; Script 13 v1.3: 30 checks. Passing these checks is not empirical model calibration, causal validation, ethical approval or proof of browser functionality.

## Methodological references
Ross, R. (1911). The Prevention of Malaria (2nd ed.). John Murray.
Macdonald, G. (1957). The Epidemiology and Control of Malaria. Oxford University Press.
For survey and data-specific methods, consult the official survey reports and source register. Biological values and intervention effectiveness assumptions are documented in Scripts 09–10; they are illustrative.
