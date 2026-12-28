Li_2021_nemonoxacin_mouse_tmic <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female ICR; Streptococcus pneumoniae",
    "lung infection). Sigmoid Emax PK/PD-index model of Li 2021 relating the",
    "24 h change in lung S. pneumoniae ATCC 49619 burden to %fT>MIC, the",
    "percentage of the 24 h treatment period during which the free plasma",
    "concentration exceeds the MIC, in the dose-fractionation study",
    "(1.25-80 mg/kg/day subcutaneously, given every 6, 8, 12 or 24 h;",
    "Figure 2B, R^2 = 0.9651, the highest of the three indices). E = E0 +",
    "(Emax - E0) * X^gamma / (X^gamma + EC50^gamma) (Methods equation 2) with",
    "E0 = 1.17, Emax = -4.36 log10 CFU, EC50 = 22.91% and gamma = 2.87;",
    "dlog10cfu is the signed change from the start of therapy (positive = net",
    "growth) and log_cfu adds it to the ATCC 49619 burden at the start of",
    "therapy. There is no PK component: %fT>MIC is supplied directly as the",
    "covariate FTMIC_NEMONOXACIN. The paper preferred fAUC0-24/MIC",
    "(Li_2021_nemonoxacin_mouse_aucmic) and attributes the higher %fT>MIC",
    "correlation to the short murine half-life. Companion fits:",
    "Li_2021_nemonoxacin_mouse_cmaxmic and",
    "Li_2021_nemonoxacin_mouse_aucmic_pooled. No between-animal variability or",
    "residual error was reported."
  )
  reference <- paste(
    "Li X, Chen Y, Xu X, Li Y, Fan Y, Liu X, Bian X, Wu H, Zhao X, Feng M,",
    "Guo B, Zhang J. (2021). Pharmacokinetics and pharmacodynamics of",
    "nemonoxacin in a neutropenic murine lung infection model against",
    "Streptococcus pneumoniae. Front Pharmacol 12:658558.",
    "doi:10.3389/fphar.2021.658558. PMID: 34017256. PMCID: PMC8129567.",
    sep = " "
  )
  vignette <- "Li_2021_nemonoxacin_mouse"
  units <- list(
    time = "h",
    dosing = "none (nemonoxacin exposure is supplied as a covariate)",
    concentration = "log10 CFU per lung (log_cfu, dlog10cfu)"
  )

  covariateData <- list(
    FTMIC_NEMONOXACIN = list(
      description = "Percentage of the 24 h treatment period during which the FREE nemonoxacin plasma concentration in the mouse exceeds the MIC of the challenge isolate (%fT>MIC)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = "Li 2021 computed it from the plasma PK of each regimen (Figure 1 single-dose profiles, extended to untested doses with an unprinted two-compartment model) with the unbound fraction 0.61 and the ATCC 49619 MIC of 0.125 mg/L. Supplied on the percent scale, as plotted on the Figure 2B x-axis (1-100). Set to 0 for untreated controls. Units: 0-100.",
      source_name = "%fT > MIC (Li 2021 Methods, PK/PD index determination; Figure 2B)"
    )
  )

  population <- list(
    species = "mouse (ICR, female, neutropenic)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "6-7 weeks",
    weight_range = "24-26 g",
    sex_female_pct = 100,
    organism = "Streptococcus pneumoniae ATCC 49619 (penicillin-susceptible reference strain); nemonoxacin MIC 0.125 mg/L by CLSI broth microdilution (Table 1)",
    disease_state = paste(
      "Neutropenic (cyclophosphamide 150 mg/kg IP 4 days and 100 mg/kg 1 day",
      "before infection) mice with S. pneumoniae lung infection by intranasal",
      "instillation of 50 uL of 0.5-1 x 10^8 CFU/mL; treatment started 2 h",
      "after inoculation and lungs were harvested 24 h after the first dose"
    ),
    dose_range = paste(
      "Dose fractionation: total daily doses of 1.25, 5, 20, 40 and 80 mg/kg",
      "subcutaneously, divided evenly every 6, 8, 12 or 24 h (three mice per",
      "regimen)"
    ),
    regions = "China (Huashan Hospital, Fudan University, Shanghai)",
    notes = paste(
      "Plasma protein binding by equilibrium dialysis 34-41% over",
      "0.08-0.68 mg/L, mean 39%. The sigmoid Emax fits were done by nonlinear",
      "regression in WinNonlin 6.3 on individual mice (Figure 2: each circle",
      "is one mouse); R^2 was 0.9268 for fAUC0-24/MIC, 0.9651 for %fT>MIC and",
      "0.8360 for fCmax/MIC. Refitting without the q24h regimens gave R^2 of",
      "0.9655 (fAUC0-24/MIC) and 0.9603 (%fT>MIC); those refits' parameters",
      "were not printed."
    )
  )

  ini({
    # Methods equation 2: E = E0 + (Emax - E0) * C^gamma / (EC50^gamma + C^gamma).
    e0 <- 1.17
    label("Change in lung bacterial burden over 24 h at zero exposure, E0 (log10 CFU)") # Figure 2B inset: E0 = 1.17
    emax <- -4.36
    label("Change in lung bacterial burden over 24 h at saturating exposure, Emax (log10 CFU)") # Figure 2B inset: Emax = -4.36
    lec50 <- log(22.91)
    label("%fT>MIC giving half the maximal effect, EC50 (%)") # Figure 2B inset: EC50 = 22.91
    lhill <- log(2.87)
    label("Hill coefficient gamma of the %fT>MIC effect curve (unitless)") # Figure 2B inset: gamma = 2.87

    log10_cfu0 <- fixed(6.85)
    label("Lung burden of ATCC 49619 at the start of therapy; per lung (log10 CFU)") # Table 2, ATCC49619, 'Bacterial burden at start of therapy' = 6.85

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; per lung (log10 CFU)") # not reported (Figure 2 gives R^2 only)
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # %fT>MIC, supplied directly in percent.
    pkpd_index <- FTMIC_NEMONOXACIN

    dlog10cfu <- e0 + (emax - e0) * pkpd_index^hill / (pkpd_index^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
