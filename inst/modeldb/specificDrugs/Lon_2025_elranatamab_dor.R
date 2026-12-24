Lon_2025_elranatamab_dor <- function() {
  description <- paste0(
    "Relative-hazard layer of the Cox proportional-hazards model for ",
    "duration of response (DOR, investigator per IMWG) in objective ",
    "responders to the BCMA x CD3 bispecific antibody elranatamab with ",
    "relapsed or refractory multiple myeloma, pooled from MagnetisMM-1, ",
    "-2, -3 and -9 (Lon 2025, Table 4, N = 153 responders, 57 events). The ",
    "hazard is h0(t) * exp(1.080 * log10(SBCMA) + 1.046 * ",
    "REVISED_ISS_III), where SBCMA is the baseline free soluble BCMA in ",
    "ng/mL and REVISED_ISS_III flags Revised International Staging System ",
    "stage III (versus I-II). Elranatamab exposure (time-varying Cave,t) ",
    "was tested and was NOT significant (univariate p = 0.543), so the ",
    "final model has no exposure term: this is a covariate-only model ",
    "with no drug effect. The Cox baseline hazard is nonparametric and not ",
    "published, so the model returns the relative hazard only; only ratios ",
    "of hr between covariate settings are meaningful. No PK layer and no ",
    "ODE."
  )
  reference <- paste(
    "Lon H-K, Hibma J, Jiang S, Sullivan S, Vandendries E, Skoura A,",
    "Wang D, Elmeliegy M. Population Exposure-Response Efficacy Analysis",
    "of Elranatamab (PF-06863135) in Patients with Multiple Myeloma.",
    "Target Oncol. 2025;20(5):803-819. doi:10.1007/s11523-025-01168-y.",
    sep = " "
  )
  vignette <- "Lon_2025_elranatamab"
  units <- list(
    time = "n/a (relative hazard only; the Cox baseline hazard is nonparametric and unpublished)",
    dosing = "n/a (no dose events and no exposure term)",
    concentration = "hr (relative hazard of progression or death after response, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    SBCMA = list(
      description = "Baseline free soluble B-cell maturation antigen (sBCMA) concentration.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 44.4 ng/mL (range 0.08-606) in the full 312-patient population (Supplementary Table 2); not reported separately for the 153 responders. Enters as log10(SBCMA), the base established for the PFS model.",
      source_name = "Baseline sBCMA ('Log baseline sBCMA', Table 4)"
    ),
    REVISED_ISS_III = list(
      description = "Revised International Staging System (R-ISS) stage III multiple myeloma at baseline: 1 = R-ISS III, 0 = R-ISS I or II.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "R-ISS combines ISS stage with high-risk cytogenetics and elevated LDH, so it is not the ISS_III column. Supplementary Table 2 prints only the derived ISS distribution (stage III 20 percent); the R-ISS III prevalence is not reported.",
      source_name = "DISSFF ('Disease stage R-ISS of 3 (versus 1-2)', Table 4; Supplementary Figure 3B)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 153L,
    n_studies = 4L,
    n_observations = "One duration-of-response time per responder: 57 events (37.3 percent), 96 censored",
    age_range = "36-89 years in the full 312-patient population (median 66); not reported for responders",
    weight_range = "36.5-159.6 kg in the full population (median 71.4)",
    sex_female_pct = 48.7,
    race_ethnicity = c(White = 60, Black = 9, Asian = 15, `Missing or unknown` = 16),
    disease_state = "Objective responders with relapsed or refractory multiple myeloma; demographics are for the full 312-patient population.",
    dose_range = "IV 0.1-50 ug/kg QW and SC 80-1000 ug/kg QW (MagnetisMM-1 escalation); SC fixed 76 mg QW after 44 mg or 12/32 mg or 4/20 mg priming (MagnetisMM-1, -3, -9), with Q2W and Q4W switches in MagnetisMM-3 responders.",
    regions = "Multinational (MagnetisMM-1, -3, -9); Japan (MagnetisMM-2).",
    notes = "Responders only (153 of 312)."
  )

  ini({
    # Lon 2025 Table 4 ('Model for DOR versus elranatamab exposure metric
    # Cave,t'), N = 153, final Cox model. exp(1.080) = 2.945 and
    # exp(1.046) = 2.846 (printed 2.847). No baseline hazard, no IIV and
    # no residual error.
    e_sbcma_haz <- 1.080; label("Log hazard ratio for progression or death after response per unit of log10(baseline sBCMA) (unitless)") # Table 4 'Log baseline sBCMA' coefficient 1.080, HR 2.945 (1.771-4.898), p < 0.001
    e_revised_iss_iii_haz <- 1.046; label("Log hazard ratio for progression or death after response for R-ISS stage III versus I-II (unitless)") # Table 4 'Disease stage R-ISS of 3 (versus 1-2)' coefficient 1.046, HR 2.847 (1.482-5.471), p = 0.0017
  })

  model({
    lhr <- e_sbcma_haz * log10(SBCMA) +
      e_revised_iss_iii_haz * REVISED_ISS_III

    hr <- exp(lhr)
  })
}
