Li_2021_nemonoxacin_mouse_aucmic <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female ICR; Streptococcus pneumoniae",
    "lung infection). Sigmoid Emax PK/PD-index model of Li 2021 relating the",
    "24 h change in lung S. pneumoniae ATCC 49619 burden to the free-drug",
    "plasma fAUC0-24/MIC in the dose-fractionation study (1.25-80 mg/kg/day",
    "subcutaneously, given every 6, 8, 12 or 24 h; Figure 2A, R^2 = 0.9268).",
    "E = E0 + (Emax - E0) * X^gamma / (X^gamma + EC50^gamma) (Methods",
    "equation 2) with E0 = 1.37, Emax = -4.51 log10 CFU, EC50 = 19.40 and",
    "gamma = 1.27; dlog10cfu is the signed change from the start of therapy",
    "(positive = net growth) and log_cfu adds it to the ATCC 49619 burden at",
    "the start of therapy. There is no PK component: Li 2021 analysed plasma",
    "non-compartmentally and printed no compartmental estimates, so exposure",
    "enters as the covariates AUC_NEMONOXACIN (TOTAL plasma AUC0-24 of the",
    "daily regimen) and MIC, and the model forms the free index with the",
    "measured murine unbound fraction fu = 0.61 (mean plasma protein binding",
    "39%). fAUC0-24/MIC was the index the paper selected. The parallel",
    "fractionation fits are Li_2021_nemonoxacin_mouse_tmic and",
    "Li_2021_nemonoxacin_mouse_cmaxmic, and the six-strain dose-escalation fit",
    "is Li_2021_nemonoxacin_mouse_aucmic_pooled. No between-animal",
    "variability or residual error was reported."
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
    dosing = "none (nemonoxacin exposure is supplied as covariates)",
    concentration = "log10 CFU per lung (log_cfu, dlog10cfu)"
  )

  covariateData <- list(
    AUC_NEMONOXACIN = list(
      description = "TOTAL nemonoxacin plasma AUC over 0-24 h of the daily regimen in the mouse, the numerator of the PK/PD index before the unbound-fraction correction",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Li 2021 Figure 1 prints the single-dose plasma AUC0-24 as 0.67, 2.79, 11.20 and 26.10 mg*h/L after 2.5, 10, 40 and 80 mg/kg subcutaneously (linear over the range, R^2 > 0.99), and the authors derived the exposure of the untested regimens from a two-compartment model whose estimates are not printed. The model multiplies by fu = 0.61 to form the free AUC of the paper's fAUC0-24/MIC. Set to 0 for untreated controls so the sigmoid term vanishes and the prediction reduces to E0.",
      source_name = "AUC0-24 (Li 2021 Methods, Pharmacokinetics; Figure 1 legend)"
    ),
    MIC = list(
      description = "Nemonoxacin MIC against the challenge Streptococcus pneumoniae isolate by CLSI broth microdilution",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Li 2021 Table 1: 0.125 mg/L for ATCC 49619, the dose-fractionation strain this fit was built on. Must be positive.",
      source_name = "MIC (Li 2021 Table 1)"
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
      "0.08-0.68 mg/L, mean 39%. ELF penetration of total drug 1.40 (Cmax",
      "ratio) and 1.45 (AUC ratio). The sigmoid Emax fits were done by",
      "nonlinear regression in WinNonlin 6.3 on individual mice (Figure 2:",
      "each circle is one mouse); R^2 was 0.9268 for fAUC0-24/MIC, 0.9651 for",
      "%fT>MIC and 0.8360 for fCmax/MIC. The paper chose fAUC0-24/MIC because",
      "the short murine half-life inflates the %fT>MIC correlation."
    )
  )

  ini({
    # Methods equation 2: E = E0 + (Emax - E0) * C^gamma / (EC50^gamma + C^gamma),
    # with Emax the effect at saturating exposure (signed) and E0 the effect
    # at zero exposure. Both are signed log10 changes and stay on the natural
    # scale; EC50 and gamma are positive and carried on the log scale.
    e0 <- 1.37
    label("Change in lung bacterial burden over 24 h at zero exposure, E0 (log10 CFU)") # Figure 2A inset: E0 = 1.37
    emax <- -4.51
    label("Change in lung bacterial burden over 24 h at saturating exposure, Emax (log10 CFU)") # Figure 2A inset: Emax = -4.51
    lec50 <- log(19.40)
    label("fAUC0-24/MIC giving half the maximal effect, EC50 (h)") # Figure 2A inset: EC50 = 19.40
    lhill <- log(1.27)
    label("Hill coefficient gamma of the fAUC0-24/MIC effect curve (unitless)") # Figure 2A inset: gamma = 1.27

    fu <- fixed(0.61)
    label("Unbound fraction of nemonoxacin in mouse plasma (unitless)") # Results, Pharmacokinetics: 'mean binding rate of 39%', so fu = 1 - 0.39

    # Burden at the start of therapy, a design input (the dose-fractionation
    # baseline is not printed; Table 2 gives the same strain in the same model).
    log10_cfu0 <- fixed(6.85)
    label("Lung burden of ATCC 49619 at the start of therapy; per lung (log10 CFU)") # Table 2, ATCC49619, 'Bacterial burden at start of therapy' = 6.85

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; per lung (log10 CFU)") # not reported (Figure 2 gives R^2 only)
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Free-drug plasma AUC0-24 divided by the MIC.
    pkpd_index <- fu * AUC_NEMONOXACIN / MIC

    # Signed change in lung burden over the 24 h of treatment: e0 at zero
    # exposure, approaching emax at saturating exposure.
    dlog10cfu <- e0 + (emax - e0) * pkpd_index^hill / (pkpd_index^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
