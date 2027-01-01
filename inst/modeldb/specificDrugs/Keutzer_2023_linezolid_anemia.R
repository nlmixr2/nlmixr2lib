Keutzer_2023_linezolid_anemia <- function() {
  description <- paste(
    "Gompertz time-to-first-event exposure-safety model for linezolid-induced",
    "anemia (hemoglobin < 8.5 g/dL) in adults with multidrug- or extensively",
    "drug-resistant tuberculosis treated with linezolid-containing regimens",
    "(Keutzer 2023). The hazard is h(t) = lambda * exp(gamma * t) *",
    "(exp(CTROUGH^beta) - 1): a Gompertz baseline hazard scaled by a power",
    "function of the time-varying model-predicted linezolid trough",
    "concentration, written so that the hazard is zero without linezolid",
    "exposure. CTROUGH is supplied as a data column (the daily trough",
    "predicted from the Mockeliunas 2022 population PK model,",
    "modellib('Mockeliunas_2022_linezolid')). No covariates and no",
    "inter-individual variability. Forward simulation exposes `hazard` (per",
    "day) and `sur` (probability of remaining free of anemia)."
  )
  reference <- paste(
    "Keutzer L, Mockeliunas L, Sturkenboom MGG, Bolhuis MS, Akkerman OW,",
    "Simonsson USH (2023). Derivation and Clinical Utility of Safety Targets",
    "for Linezolid-Related Adverse Events in Drug-Resistant Tuberculosis",
    "Treatment. Pharmaceuticals (Basel) 16(11):1575.",
    "doi:10.3390/ph16111575.",
    "Exposure driver CTROUGH from the upstream popPK model",
    "modellib('Mockeliunas_2022_linezolid') (doi:10.3390/pharmaceutics14040753).",
    sep = " "
  )
  vignette <- "Keutzer_2023_linezolid"
  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; the exposure driver is the CTROUGH data column, in mg/L)",
    concentration = "probability (the output `sur` is the anemia-free probability)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of first linezolid-related anemia",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Model-predicted total linezolid plasma trough concentration (Cmin) on the current treatment day.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Required, time-varying input. Keutzer 2023 Section 4.2 predicted it",
        "for every treatment day from the empirical Bayes estimates of the",
        "Mockeliunas 2022 linezolid population PK model",
        "(modellib('Mockeliunas_2022_linezolid')), so it follows dose changes",
        "and the time-dependent auto-inhibition of clearance. TOTAL (bound +",
        "unbound) plasma concentration, the minimum over a dosing interval",
        "(the end-of-interval value after oral dosing). Set to 0 once",
        "linezolid is stopped. The hazard uses CTROUGH^beta with CTROUGH in",
        "mg/L, so the concentration must be in mg/L. Observed individual",
        "troughs reached about 7 mg/L (Keutzer 2023 Figure S6b)."
      ),
      source_name = "Cmin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 38L,
    n_studies = 1L,
    age_range = "15-70 years (mean 32) in the full 75-patient data set (Table 1)",
    weight_range = "35.3-88.9 kg (mean 60.7) in the full 75-patient data set (Table 1)",
    sex_female_pct = 44,
    race_ethnicity = "WHO region of birth (75 patients): European 37%, Eastern Mediterranean 23%, African 15%, Western Pacific 15%, South-East Asia 8%, Americas 3% (Table 1)",
    disease_state = "Multidrug- or extensively drug-resistant tuberculosis treated with linezolid in combination with other antituberculosis drugs",
    dose_range = "Linezolid 150-1200 mg daily (starting doses 600 or 1200 mg daily; 63% of patients had a dose reduction), median treatment 182 days (16-611)",
    regions = "Netherlands (TB Center Beatrixoord, University Medical Center Groningen), 2007-2021",
    notes = paste(
      "Retrospective therapeutic-drug-monitoring cohort of 75 patients. 37",
      "patients already had anemia at the start of linezolid and were",
      "excluded, leaving 38 at risk, of whom 22 (58%) developed anemia",
      "(Table 2). Anemia: hemoglobin < 8.5 g/dL (CTCAE); only one patient",
      "reached severe anemia (< 5.0 g/dL), so the grades were collapsed to",
      "time-to-first anemia. Patients were censored one day after stopping",
      "linezolid or at the last assessment. Fitted with the Laplacian",
      "likelihood in NONMEM 7.4.3."
    )
  )

  ini({
    lhaz_rate <- log(0.004)
    label("Scale factor lambda of the Gompertz anemia hazard (1/day)")
    # Table 3 row 'lambda (day-1) Scale factor of the Gompertz distribution' Anemia = 0.004 (90% CI 0.002-0.009)

    haz_gompertz <- -0.0056
    label("Shape factor gamma of the Gompertz anemia hazard (1/day)")
    # Table 3 row 'gamma Shape factor of the Gompertz distribution' Anemia = -0.0056 (-0.015 to -0.001)

    cov_ctrough_haz <- 0.417
    label("Power exponent of the linezolid trough concentration (CTROUGH in mg/L) in the anemia hazard (unitless)")
    # Table 3 row 'betaER (Cmin)' Anemia = 0.417 (0.258-0.631); printed unit '(mg/L)-1', but Results 2.2.1 states a power function and the exponent form reproduces the published targets (vignette)
  })

  model({
    # Gompertz baseline hazard, Equation (3): h0(t) = lambda * exp(gamma * t),
    # t in days since the start of linezolid.
    haz_rate <- exp(lhaz_rate)

    # Equation (5) with the power exposure-response function of Results 2.2.1:
    # h(t) = h0(t) * exp(f(C)) with f(C) = CTROUGH^beta, minus the baseline
    # hazard so that the hazard is 0 at zero exposure (Methods 4.3.1, 'when
    # drug exposure is 0 mg/L, the hazard is 0'). This form reproduces the
    # Table 6 targets and the Results 2.2.4 dose-group probabilities.
    hazard <- haz_rate * exp(haz_gompertz * t) * (exp(CTROUGH^cov_ctrough_haz) - 1)

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)
  })
}
