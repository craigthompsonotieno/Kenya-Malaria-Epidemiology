<p align="center">
  <img src="assets/project-banner.svg" alt="Kenya Malaria Intelligence and Transmission Modelling Platform" width="100%">
</p>

<p align="center">
  <a href="https://craigthompsonotieno.shinyapps.io/kenya-malaria-intelligence/"><img alt="Open live dashboard" src="https://img.shields.io/badge/Live_Dashboard-Open_Shiny_App-087F8C?style=for-the-badge&logo=r&logoColor=white"></a>
  <a href="https://craig-data-portfolio.vercel.app/"><img alt="Professional portfolio" src="https://img.shields.io/badge/Portfolio-View_Projects-263D57?style=for-the-badge"></a>
</p>

<p align="center">
  <img alt="R" src="https://img.shields.io/badge/R-Statistical_Computing-276DC3?logo=r&logoColor=white">
  <img alt="Shiny" src="https://img.shields.io/badge/Shiny-v3.4-008E89">
  <img alt="Source-only" src="https://img.shields.io/badge/Repository-Source_Only-64748B">
  <img alt="Independent research" src="https://img.shields.io/badge/Independent_Research-2026-B7791F">
</p>

# Kenya Malaria Intelligence and Transmission Modelling Platform

**Craig Thompson Omondi Otieno | Independent research | December 2026**

An R Shiny research platform for investigating malaria surveillance patterns, environmental risk factors, survey-weighted indicators, spatial and spatiotemporal models, and hypothetical transmission and intervention scenarios in Kenya.

[**Launch the interactive research application**](https://craigthompsonotieno.shinyapps.io/kenya-malaria-intelligence/) · [Methodology](docs/methodology.md) · [Data sources](docs/data_sources.md) · [Limitations](docs/limitations.md)

## Project at a glance

| Geographic scope | Surveillance coverage | Analytical workflow | Application |
|:---:|:---:|:---:|:---:|
| **47 counties** | **6,110 county-month records** | **14 R scripts** | **9 modules** |
| Kenya | Mar 2015–Dec 2025 | Acquisition to deployment | Shiny v3.4 |

## Research questions

- How do reported malaria incidence patterns vary across counties, seasons and years?
- What associations can be observed between malaria outcomes, environmental conditions and survey-derived risk factors?
- How well do statistical and spatiotemporal models perform on temporally held-out observations?
- How might hypothetical changes to transmission parameters or intervention coverage affect modelled disease dynamics?

## Research workflow

![Workflow from data acquisition and validation through exploratory analysis, prediction, simulation and Shiny integration](assets/research-workflow.svg)

## Application modules

| Module | Analytical focus |
|---|---|
| **Overview** | County-level surveillance patterns, interactive maps, trends and filters |
| **Spatial** | Spatial autocorrelation, neighbourhood structure and exploratory clustering |
| **Risk factors** | Complex survey estimates and adjusted associations |
| **Statistical** | Regression models, diagnostics and comparative evaluation |
| **Spatiotemporal** | Rolling-origin validation, retrospective predictions and uncertainty |
| **Transmission** | Ross–Macdonald human SIS and mosquito SEI simulation |
| **Interventions** | Hypothetical ITN, IRS, treatment and larval source management scenarios |
| **Risk gaps** | Environmental incidence benchmarks and retrospective ITN coverage contrasts |
| **Methodology** | Data sources, model assumptions, validation and limitations |

## Visual research gallery

The following figures come from the project's mechanistic simulation scripts. They are **illustrative, uncalibrated model outputs**, not estimates of clinical cases, empirical intervention effectiveness or forecasts for Kenya.

<table>
<tr>
<td width="50%" valign="top"><img src="assets/human-transmission.png" alt="Simulated human susceptible and infectious population proportions"><br><strong>Transmission dynamics</strong><br>Human SIS model under constant illustrative parameters.</td>
<td width="50%" valign="top"><img src="assets/parameter-sensitivity.png" alt="Local sensitivity of the basic reproduction number to model parameters"><br><strong>Parameter sensitivity</strong><br>Local elasticities of the basic reproduction number.</td>
</tr>
<tr>
<td width="50%" valign="top"><img src="assets/combined-interventions.png" alt="Hypothetical combined intervention prevalence trajectories"><br><strong>Intervention scenarios</strong><br>Comparison of simulated prevalence under alternative model assumptions.</td>
<td width="50%" valign="top"><img src="assets/coverage-response.png" alt="Modelled control reproduction number by hypothetical intervention coverage"><br><strong>Coverage and thresholds</strong><br>Modelled response to changes in intervention coverage.</td>
</tr>
</table>

## Data and methodology

The research combines the Kenya monthly malaria surveillance dataset (Zenodo), the Kenya Malaria Indicator Survey 2020, the Kenya Demographic and Health Survey 2022, geographic and geospatial covariate data from The DHS Program, and administrative boundaries from HDX. Details of provenance and access conditions are provided in the [data source register](docs/data_sources.md).

Analytical methods include complex survey estimation, spatial autocorrelation, regression, spatiotemporal modelling, rolling-origin and holdout validation, mechanistic disease transmission, intervention simulation and sensitivity analysis.

The surveillance file differs from the record count described by its depositor. Annual summaries are equal-weight county-rate means, not population-weighted national estimates. Survey estimates remain provisional; observed-covariate predictions are retrospective; ITN contrasts are conditional associations rather than causal effects. Mechanistic simulations are not empirically calibrated. See the [methodology](docs/methodology.md) and [limitations](docs/limitations.md) for details.

## Repository structure

```text
Kenya-Malaria-Epidemiology/
├── app/                   # Shiny source and model functions
├── assets/                # Project graphics and illustrative simulation figures
├── docs/                  # Methodology, data sources and limitations
├── scripts/               # 14 numbered R analysis and deployment scripts
├── CITATION.cff            # Citation metadata
├── Kenya_Malaria_Epidemiology.Rproj
└── README.md
```

## Reproducing the research

This is a **source-only repository**. Raw data, restricted survey and GPS files, processed datasets, fitted model objects and analytical RDS assets are deliberately excluded. The complete dashboard cannot be launched from this repository alone.

1. Open the RStudio project in the repository root.
2. Obtain the input datasets directly from their documented providers under the applicable access conditions; place them in the directories expected by the scripts.
3. Install the required R packages. The [package inventory](docs/package_versions.csv) records part of the preparation environment; it is not a dependency lockfile.
4. Run Scripts 01–11 in sequence, followed by Script 12 (base Shiny application), Script 13 (integrated risk-gap analysis) and Script 14 (consolidation and release preparation). Read each script and its prerequisites before running it.
5. With the complete authorised analytical assets in place, run the application locally:

```r
shiny::runApp("app", host = "127.0.0.1", launch.browser = TRUE)
```

Do not redistribute restricted data or bypass the release checks in Script 14. The public deployment is linked above for interactive exploration.

## Research safeguards and attribution

This is an independent research prototype, not an official product of the Ministry of Health, CEMA, DHS or WHO. It is not intended for clinical decisions, operational forecasts or intervention policy recommendations.

Original research code and documentation are attributed to the researcher. Third-party data and software retain their respective rights and terms. No blanket data or code licence is asserted. Consult the relevant providers' conditions before reuse.

## Author

**Craig Thompson Omondi Otieno**

Data Scientist | Statistician | Independent Researcher

- [GitHub](https://github.com/craigthompsonotieno)
- [Professional Portfolio](https://craig-data-portfolio.vercel.app/)
- [Live Research Application](https://craigthompsonotieno.shinyapps.io/kenya-malaria-intelligence/)

## Citation

Craig Thompson Omondi Otieno (2026). *Kenya Malaria Intelligence and Transmission Modelling Platform*. Independent Research Project.

https://github.com/craigthompsonotieno/Kenya-Malaria-Epidemiology

## Licence

The original source code in this repository is licensed under the [MIT Licence](LICENSE).

Third-party datasets, survey microdata, geographical boundary files and other externally sourced materials are subject to their respective licences and data-use agreements. They are not licensed under the MIT Licence by this repository.
