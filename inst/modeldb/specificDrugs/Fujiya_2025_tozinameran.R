Fujiya_2025_tozinameran <- function() {
  description <- paste(
    "Log-linear (mono-exponential) decay model of anti-SARS-CoV-2 spike",
    "receptor-binding-domain IgG (S-IgG, Abbott SARS-CoV-2 IgG II Quant, AU/mL)",
    "after BNT162b2 (tozinameran) vaccination in Japanese healthcare workers",
    "(Fujiya 2025). log10(S-IgG) falls linearly with time; separate intercepts",
    "and slopes were fitted after the two-dose primary series (time counted",
    "from the first dose, fitted to days 28-270) and after the third (booster)",
    "dose (time counted from the third dose, fitted to days 14-180), each for",
    "SARS-CoV-2-naive subjects and for subjects infected within 6 months before",
    "the first dose. Each vaccine dose is a unit bolus into the event counter",
    "stim, whose value selects the primary-series or the booster regression.",
    "The model describes only the decay phase: it does not describe the",
    "pre-vaccination level or the rise after a dose. The paper's random",
    "subject intercept variance and residual variance are not reported, so",
    "the model simulates the typical (population-mean) decay curve only.",
    sep = " "
  )
  reference <- paste(
    "Fujiya Y, Kobayashi R, Tanaka M, Suzuki E, Hinotsu S, Nakae M, Sato Y,",
    "Katayama Y, Saeki M, Yakuwa Y, Nirasawa S, Endoh A, Kuronuma K,",
    "Takahashi S. Estimating the Optimal",
    "COVID-19 Booster Timing Using Surrogate Correlates of Protection: A",
    "Longitudinal Antibody Study in Naive and Previously Infected Individuals.",
    "Pathogens. 2025;14(11):1138. doi:10.3390/pathogens14111138.",
    sep = " "
  )
  vignette <- "Fujiya_2025_tozinameran"
  units <- list(
    time = "day",
    dosing = "event (unit marker bolus per vaccine dose into stim)",
    concentration = "AU/mL"
  )
  dosing <- "stim"

  # `stim` counts BNT162b2 doses. A value of 1 or 2 selects the primary-series
  # regression, evaluated at the time since the first dose (tafd); 3 or more
  # selects the booster regression, evaluated at the time since the most
  # recent dose (tad).
  paper_specific_compartments <- "stim"

  paper_specific_parameters <- c(
    "lgsigg0_prim",
    "lgsigg0_prim_seropos",
    "slope_prim",
    "slope_prim_seropos",
    "lgsigg0_boost",
    "lgsigg0_boost_seropos",
    "slope_boost",
    "slope_boost_seropos"
  )

  compartmentData <- list(
    stim = list(
      analyte = "BNT162b2 vaccine-dose counter",
      units = "doses",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    SARS_SEROPOS = list(
      description = "Prior SARS-CoV-2 infection: 1 = infected within 6 months before the first vaccine dose (prior-infected group 1), 0 = SARS-CoV-2-naive",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Fujiya 2025 Methods 2.1: previously infected means a PCR-confirmed",
        "SARS-CoV-2 infection or anti-nucleocapsid IgG seropositivity",
        "(Abbott ARCHITECT SARS-CoV-2 IgG, S/C >= 1.40) before enrolment.",
        "The paper fitted separate regressions to the naive group (n = 169)",
        "and to prior-infected group 1 (infected <= 6 months before the first",
        "dose, n = 6); the indicator selects the group's intercept and slope.",
        "Prior-infected group 2 (infected > 6 months before, n = 2) was not",
        "modelled, and its antibody course followed the naive group's (Table",
        "2), so the model does not cover infection more than 6 months before",
        "vaccination."
      ),
      source_name = "prior-infected group 1 vs naive group"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Naive-group GMTs did not differ by sex at any time point (Mann-Whitney U, Figure S1, Table S1); sex is not in the regressions."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Naive-group GMTs did not differ across age bands (Kruskal-Wallis, Figure S2, Table S1); age is not in the regressions."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 177L,
    n_studies = 1L,
    age_range = "23-64 years (median 41)",
    sex_female_pct = 44.6,
    race_ethnicity = "Japanese",
    disease_state = "Healthy healthcare workers (doctors, nurses, laboratory and radiology technicians, clinical engineers, pharmacists, clerks); 169 SARS-CoV-2-naive, 6 infected within 6 months before the first dose, 2 infected more than 6 months before",
    dose_range = "BNT162b2 (monovalent, ancestral strain) x 2 doses 21 days apart (March-April 2021) and a third dose about 8 months later (December 2021-January 2022)",
    regions = "Japan (Sapporo Medical University Hospital)",
    notes = paste(
      "Prospective observational cohort, March 2021 to June 2022; 179",
      "enrolled, 2 non-responders excluded. S-IgG sampled at days 0, 14, 28,",
      "60, 90, 180 and 270 after the first dose and 14, 28, 90 and 180 days",
      "after the third dose (study days 284, 298, 360, 450); observations",
      "after an on-study infection were excluded. The regressions use the",
      "naive group (n = 169) and prior-infected group 1 (n = 6) only.",
      "Fujiya 2025 Methods 2.1-2.2, Table 1 and Figure 2."
    )
  )

  ini({
    # Fujiya 2025 Results 3.3 equations, also printed in the panels of
    # Figures 4 and 5: log10(S-IgG, AU/mL) = intercept - slope * X, X in days.
    # JMP mixed-effects regressions with day as fixed effect and subject as
    # random effect. Standard errors, the random-effect variance and the
    # residual variance are not reported.
    lgsigg0_prim <- 4.266; label("Primary series, naive: log10 S-IgG intercept at the first dose, S-IgG in AU/mL (unitless)") # Results 3.3 and Figure 4a: 4.266
    slope_prim <- 0.005969; label("Primary series, naive: decline of log10 S-IgG per day after the first dose (1/day)") # Results 3.3 and Figure 4a: 0.005969
    lgsigg0_prim_seropos <- 4.644; label("Primary series, prior-infected group 1: log10 S-IgG intercept at the first dose, S-IgG in AU/mL (unitless)") # Results 3.3 and Figure 4b: 4.644
    slope_prim_seropos <- 0.003475; label("Primary series, prior-infected group 1: decline of log10 S-IgG per day after the first dose (1/day)") # Results 3.3 and Figure 4b: 0.003475
    lgsigg0_boost <- 4.466; label("Booster, naive: log10 S-IgG intercept at the third dose, S-IgG in AU/mL (unitless)") # Results 3.3 and Figure 5a: 4.466
    slope_boost <- 0.003982; label("Booster, naive: decline of log10 S-IgG per day after the third dose (1/day)") # Results 3.3 and Figure 5a: 0.003982
    lgsigg0_boost_seropos <- 4.619; label("Booster, prior-infected group 1: log10 S-IgG intercept at the third dose, S-IgG in AU/mL (unitless)") # Results 3.3 and Figure 5b: 4.619
    slope_boost_seropos <- 0.002241; label("Booster, prior-infected group 1: decline of log10 S-IgG per day after the third dose (1/day)") # Results 3.3 and Figure 5b: 0.002241 (slope not significant, p = 0.17)

    expSd <- fixed(0.001); label("Placeholder log-scale residual SD; NOT a published value (unitless)") # not from source -- the residual variance is unreported; see vignette Assumptions and deviations
  })
  model({
    # Dose counter: each BNT162b2 dose adds 1.
    d/dt(stim) <- 0

    # Group-specific coefficients (SARS_SEROPOS selects the prior-infected
    # group 1 regression).
    lgsigg0_p <- (1 - SARS_SEROPOS) * lgsigg0_prim + SARS_SEROPOS * lgsigg0_prim_seropos
    slope_p <- (1 - SARS_SEROPOS) * slope_prim + SARS_SEROPOS * slope_prim_seropos
    lgsigg0_b <- (1 - SARS_SEROPOS) * lgsigg0_boost + SARS_SEROPOS * lgsigg0_boost_seropos
    slope_b <- (1 - SARS_SEROPOS) * slope_boost + SARS_SEROPOS * slope_boost_seropos

    # Primary series (1-2 doses): X = days since the first dose (Figure 4
    # x-axis 'Day after initial vaccination'). Booster (3 or more doses):
    # X = days since the most recent dose (Figure 5 x-axis 'Day after 3rd
    # vaccination').
    tdecay <- 0
    lgsigg0 <- lgsigg0_p
    slope <- slope_p
    if (stim > 0.5) {
      tdecay <- tafd(stim)
    }
    if (stim > 2.5) {
      tdecay <- tad(stim)
      lgsigg0 <- lgsigg0_b
      slope <- slope_b
    }

    # Fujiya 2025 Results 3.3: log10(S-IgG) = intercept - slope * X.
    ab_binding <- 10^(lgsigg0 - slope * tdecay)
    ab_binding ~ lnorm(expSd)
  })
}
