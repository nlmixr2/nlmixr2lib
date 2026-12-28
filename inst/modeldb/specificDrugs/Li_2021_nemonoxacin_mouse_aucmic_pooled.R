Li_2021_nemonoxacin_mouse_aucmic_pooled <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female ICR; Streptococcus pneumoniae",
    "lung infection). Sigmoid Emax PK/PD-index model of Li 2021 relating the",
    "24 h change in lung S. pneumoniae burden to the free-drug plasma",
    "fAUC0-24/MIC, fitted to the pooled single-dose escalation data of six",
    "strains (ATCC 49619 and five clinical isolates, MIC 0.125-0.25 mg/L;",
    "1.25-160 mg/kg subcutaneously once; Figure 4, R^2 = 0.8311). Li 2021",
    "drew the fitted curve but did not print its parameters: E0 = 1.50,",
    "Emax = -4.13 log10 CFU, EC50 = 15.5 and gamma = 0.818 were obtained by",
    "the maintainers by digitising the Figure 4 curve and refitting Methods",
    "equation 2, E = E0 + (Emax - E0) * X^gamma / (X^gamma + EC50^gamma), to",
    "it (the same procedure recovers the printed Figure 2A parameters to",
    "within 1%). dlog10cfu is the signed change from the start of therapy",
    "(positive = net growth) and log_cfu adds it to the mean six-strain burden",
    "at the start of therapy. There is no PK component: exposure enters as",
    "the covariates AUC_NEMONOXACIN (TOTAL plasma AUC0-24) and MIC, and the",
    "model forms the free index with the measured murine unbound fraction",
    "fu = 0.61. The paper's static, 1-log10 and 2-log10 kill targets (Table 2;",
    "medians 8.6, 23.2 and 44.4) come from per-strain dose-response fits whose",
    "parameters are not printed, not from this pooled curve. Companion",
    "dose-fractionation fits: Li_2021_nemonoxacin_mouse_aucmic, _tmic and",
    "_cmaxmic. No between-strain variability or residual error was reported."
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
      description = "TOTAL nemonoxacin plasma AUC over 0-24 h after the single dose in the mouse, the numerator of the PK/PD index before the unbound-fraction correction",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Li 2021 Figure 1 prints the single-dose plasma AUC0-24 as 0.67, 2.79, 11.20 and 26.10 mg*h/L after 2.5, 10, 40 and 80 mg/kg subcutaneously (linear over the range, R^2 > 0.99); the exposure of the untested doses (1.25, 5, 20 and 160 mg/kg) came from an unprinted two-compartment model. The model multiplies by fu = 0.61 to form the free AUC. Set to 0 for untreated controls.",
      source_name = "AUC0-24 (Li 2021 Methods, Pharmacokinetics; Figure 1 legend)"
    ),
    MIC = list(
      description = "Nemonoxacin MIC against the challenge Streptococcus pneumoniae isolate by CLSI broth microdilution",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Li 2021 Table 1: 0.125 mg/L for ATCC 49619, T10222, SP597 and SP647; 0.25 mg/L for SPV19031 and SPV19032. Must be positive.",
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
    organism = paste(
      "Streptococcus pneumoniae: ATCC 49619 and T10222, SPV19031, SPV19032",
      "(penicillin-susceptible) and SP597, SP647 (penicillin-intermediate);",
      "nemonoxacin MIC 0.125-0.25 mg/L by CLSI broth microdilution (Table 1)"
    ),
    disease_state = paste(
      "Neutropenic (cyclophosphamide 150 mg/kg IP 4 days and 100 mg/kg 1 day",
      "before infection) mice with S. pneumoniae lung infection by intranasal",
      "instillation of 50 uL of 0.5-1 x 10^8 CFU/mL; treatment started 2 h",
      "after inoculation and lungs were harvested 24 h after the dose. Burden",
      "at the start of therapy 6.76-7.51 log10 CFU per lung and growth in",
      "untreated controls over 24 h 0.23-1.87 log10 (Table 2)"
    ),
    dose_range = "Dose escalation: single subcutaneous doses of 1.25-160 mg/kg in 2- or 4-fold steps (three mice per dose)",
    regions = "China (Huashan Hospital, Fudan University, Shanghai)",
    notes = paste(
      "Plasma protein binding by equilibrium dialysis 34-41% over",
      "0.08-0.68 mg/L, mean 39%. Maximal kill 3.0-3.6 log10 CFU below the",
      "initial burden. Per-strain R^2 of the fAUC0-24/MIC fits 0.9375-0.9931",
      "(Figure 4 legend). ELF targets in Table 2 are the plasma fAUC/MIC",
      "targets multiplied by the free-plasma-to-ELF AUC penetration ratio",
      "(about 2.38); there is no separate ELF fit."
    )
  )

  ini({
    # Methods equation 2: E = E0 + (Emax - E0) * C^gamma / (EC50^gamma + C^gamma).
    # Figure 4 shows the pooled fitted curve without printing its
    # parameters. The maintainers digitised the curve (300 pixel-column
    # points over fAUC0-24/MIC 0.24-255) and least-squares fitted equation 2
    # to it: residual RMS 0.007 log10 CFU. Applied to the Figure 2A curve,
    # the same procedure returned 1.358, -4.528, 19.46 and 1.270 against the
    # printed 1.37, -4.51, 19.40 and 1.27.
    e0 <- 1.50
    label("Change in lung bacterial burden over 24 h at zero exposure, E0 (log10 CFU)") # digitised from Figure 4 (pooled fitted curve; parameters not printed)
    emax <- -4.13
    label("Change in lung bacterial burden over 24 h at saturating exposure, Emax (log10 CFU)") # digitised from Figure 4 (pooled fitted curve; parameters not printed)
    lec50 <- log(15.5)
    label("fAUC0-24/MIC giving half the maximal effect, EC50 (h)") # digitised from Figure 4 (pooled fitted curve; parameters not printed)
    lhill <- log(0.818)
    label("Hill coefficient gamma of the fAUC0-24/MIC effect curve (unitless)") # digitised from Figure 4 (pooled fitted curve; parameters not printed)

    fu <- fixed(0.61)
    label("Unbound fraction of nemonoxacin in mouse plasma (unitless)") # Results, Pharmacokinetics: 'mean binding rate of 39%', so fu = 1 - 0.39

    log10_cfu0 <- fixed(7.095)
    label("Mean lung burden of the six strains at the start of therapy; per lung (log10 CFU)") # Table 2, 'Bacterial burden at start of therapy': mean of 6.85, 7.01, 7.11, 6.76, 7.51, 7.33

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; per lung (log10 CFU)") # not reported (Figure 4 gives R^2 only)
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Free-drug plasma AUC0-24 divided by the MIC.
    pkpd_index <- fu * AUC_NEMONOXACIN / MIC

    dlog10cfu <- e0 + (emax - e0) * pkpd_index^hill / (pkpd_index^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
