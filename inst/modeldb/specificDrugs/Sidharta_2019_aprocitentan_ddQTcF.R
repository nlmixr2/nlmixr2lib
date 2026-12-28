Sidharta_2019_aprocitentan_ddQTcF <- function() {
  description <- paste(
    "Concentration-DeltaDeltaQTcF linear mixed-effects PD model for the",
    "dual endothelin receptor antagonist aprocitentan in healthy adults",
    "(multiple-ascending-dose part of the first-in-human study AC-080-101:",
    "5, 25 and 100 mg once daily or placebo for 10 days; 22 subjects",
    "evaluable for PD). The endpoint is the placebo-adjusted, time-matched",
    "change from the day -1 Holter baseline in the Fridericia-corrected QT",
    "interval (DeltaDeltaQTcF, ms) on day 10. Typical-value structure:",
    "DeltaDeltaQTcF = e0 + slope * CP_APROCITENTAN_NGML, with the printed",
    "slope 4.17e-4 ms per ng/mL (not significantly different from zero)",
    "and the printed treatment effect (active minus placebo) e0 = -0.0040",
    "ms; the time-point effects and the random intercept per subject cancel",
    "in the placebo-adjusted contrast or are not reported. PD-only model:",
    "aprocitentan plasma concentration is supplied as a time-varying",
    "covariate; the paper characterises the PK by non-compartmental",
    "analysis only.",
    sep = " "
  )

  reference <- paste(
    "Sidharta PN, Melchior M, Kankam MK, Dingemanse J. Single- and",
    "multiple-dose tolerability, safety, pharmacokinetics, and",
    "pharmacodynamics of the dual endothelin receptor antagonist",
    "aprocitentan in healthy adult and elderly subjects. Drug Des Devel",
    "Ther. 2019;13:949-964. doi:10.2147/DDDT.S199051.",
    sep = " "
  )

  vignette <- "Sidharta_2019_aprocitentan"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external aprocitentan plasma-concentration covariate)",
    concentration = "(observation QTcF is DeltaDeltaQTcF, the placebo-adjusted time-matched change from baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_APROCITENTAN_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_APROCITENTAN_NGML = list(
      description = "Instantaneous total aprocitentan plasma concentration at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an external PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaDeltaQTcF = e0 + slope * CP_APROCITENTAN_NGML.",
        "Sidharta 2019 regressed on the observed LC-MS/MS plasma",
        "concentration drawn at each PK time point on day 10, with ten ECG",
        "replicates extracted from the Holter recording in a 5-minute window",
        "around each sample (Methods 'Tolerability assessments' and",
        "'Statistical analysis'). The paper reports concentrations in",
        "ug/mL (Table 3, Figure 1); multiply by 1000 to obtain ng/mL, the",
        "unit of the printed slope. Day-10 geometric-mean Cmax 0.83, 3.57",
        "and 13.41 ug/mL after 5, 25 and 100 mg once daily (Table 3). Set",
        "to 0 for placebo."
      ),
      source_name = "aprocitentan plasma concentration"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 22L,
    n_studies = 1L,
    age_range = "18-45 years (inclusion); group mean ages 25.1-29.3 years in the healthy adult groups of Part C",
    weight_range = "not reported",
    sex_female_pct = 50,
    disease_state = "Healthy adult volunteers (elderly subjects of Part C were not included in the PD analysis).",
    dose_range = paste(
      "Aprocitentan 5, 25 or 100 mg orally once daily for 10 days, or",
      "matching placebo (Part C, double-blind, randomised, parallel",
      "groups of six active and two placebo subjects per dose level, with",
      "replacements for early discontinuations)."
    ),
    regions = "United States (Vince & Associates Clinical Research, Overland Park, KS)",
    notes = paste(
      "Study AC-080-101, Part C (multiple ascending dose). 24 healthy",
      "adults (1:1 male:female) plus 8 elderly were enrolled in Part C; 22",
      "healthy adults were evaluable for PD. 24-hour Holter recordings on",
      "day -1 (baseline) and day 10. The model was a linear mixed-effects",
      "model with DeltaQTcF as dependent variable, concentration as",
      "covariate, treatment (active or placebo) and time point as",
      "categorical factors and a random intercept per subject. Parts A and",
      "B (single doses of 5-600 mg) contributed PK and safety data only."
    )
  )

  ini({
    # Sidharta 2019 Results 'Tolerability of aprocitentan', exposure-response
    # paragraph: 'a statistically not significant slope of the relationship
    # of 4.17x10-4 ms/ng/mL (90% CI: -1.03, 9.36)'; the CI bounds are on the
    # same 1e-4 scale. Figure 1A/B regression line (about 6.4 ms at
    # 15.4 ug/mL) agrees.
    slope <- 4.17e-4
    label("Linear concentration-DeltaDeltaQTcF slope (ms/(ng/mL))")

    # Same paragraph: 'an intercept (ie, treatment effect: active - placebo)
    # of -0.0040 ms'.
    e0 <- -0.0040
    label("Treatment-specific intercept on DeltaDeltaQTcF (ms)")

    # The random intercept per subject is not reported numerically, so no eta
    # is declared. Residual error is not reported either.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaDeltaQTcF; not reported in source (ms)")
  })

  model({
    # Sidharta 2019 Methods 'Statistical analysis': DeltaQTcF modelled with
    # drug plasma concentration as covariate, treatment and time point as
    # categorical factors and a random intercept per subject. Placebo-
    # adjusted, the time effects cancel and the typical contrast is the
    # treatment effect plus slope * C. No ODE states: purely algebraic in
    # the concentration column.
    QTcF <- e0 + slope * CP_APROCITENTAN_NGML
    QTcF ~ add(addSd)
  })
}
