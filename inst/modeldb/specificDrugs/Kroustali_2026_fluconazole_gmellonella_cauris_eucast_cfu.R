Kroustali_2026_fluconazole_gmellonella_cauris_eucast_cfu <- function() {
  description <- paste(
    "Preclinical (Galleria mellonella larva; Candida auris infection).",
    "Sigmoid Emax PK/PD-index model of Kroustali 2026 relating the 24-hour",
    "change in hemolymph C. auris burden (log10 CFU/mL from baseline at 2 h",
    "post-infection) to free-drug hemolymph fAUC0-24/MIC using EUCAST broth",
    "microdilution MICs across nine C. auris isolates (EUCAST MIC 2-128 mg/L;",
    "Figure 3 right panel, R^2 = 0.886). dlog10cfu = e0 + (emax - e0) *",
    "X^hill / (X^hill + ec50^hill), and log_cfu = log10_cfu0 + dlog10cfu.",
    "Figure 3 right panel prints EI50 (50% Emax) = 12.1 (95% CI 8.1-18.2),",
    "stasis = 18.1 (12.2-28.0), and 1-log kill = 87.3 (49.7-165.2) without",
    "tabulating the asymptotes or Hill slope; e0 = 2.60 log10 CFU/mL,",
    "emax = -2.00 log10 CFU/mL, and hill = 0.650 were recovered by digitising",
    "the Figure 3 right curve (254 pixel columns, RMSE 0.005 log10 CFU/mL)",
    "and cross-verified against the printed stasis and 1-log kill targets",
    "(18.12 and 86.8, within 0.6%). There is no PK ODE: exposure enters via",
    "AUC_FLUCONAZOLE (total 0-24 h AUC) and MIC, scaled by the measured",
    "hemolymph unbound fraction fu = 0.88. One of eight sibling models from",
    "Kroustali 2026 sharing the vignette Kroustali_2026_fluconazole_gmellonella."
  )
  reference <- paste(
    "Kroustali V, Pournaras S, Meletiadis J. (2026).",
    "Can Fluconazole Be Used to Treat Non-Resistant Candida (Candidozyma)",
    "auris Infections? Preclinical Pharmacokinetic/Pharmacodynamic Data From",
    "a Galleria mellonella Infection Model.",
    "J Infect Dis 234(1):143-153.",
    "doi:10.1093/infdis/jiag182. PMID: 41856171. PMCID: PMC13431670.",
    "Structural model: Methods (PK/PD Analysis). Baseline burden: Results",
    "(C. auris Pharmacodynamics). Targets and curve: Figure 3 (right panel;",
    "printed inside plot panel, not repeated in Results prose). Unbound",
    "fraction: Results (Multidose Experiments).",
    sep = " "
  )
  vignette <- "Kroustali_2026_fluconazole_gmellonella"
  units <- list(
    time = "h",
    dosing = "none (fluconazole exposure is supplied as covariates)",
    concentration = "log10 CFU/mL (log_cfu, dlog10cfu)"
  )

  covariateData <- list(
    AUC_FLUCONAZOLE = list(
      description = "Total fluconazole 0-24 h AUC in Galleria mellonella hemolymph, before unbound-fraction scaling",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Kroustali 2026 measured total hemolymph AUC0-24 by microbiological agar",
        "diffusion assay and linear trapezoidal integration: 410 mg*h/L on day 1",
        "for 25 mg/kg and 756 mg*h/L on day 1 for 48 mg/kg. The model multiplies",
        "by fu = 0.88 to obtain fAUC0-24. Set to 0 for drug-free growth controls,",
        "where dlog10cfu reduces to e0."
      ),
      source_name = "AUC0-24 (Kroustali 2026 Methods, Pharmacokinetics; Results, Single-Dose and Multidose Experiments; Figure 1B-C)"
    ),
    MIC = list(
      description = "Fluconazole MIC against the challenge Candida auris isolate by EUCAST reference broth microdilution (median of triplicate)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Kroustali 2026 Table 1, column EUCAST: 2, 4, 8, 16, 32, and 128 mg/L across the nine C. auris isolates. Must be positive.",
      source_name = "EUCAST MIC (Kroustali 2026 Table 1)"
    )
  )

  population <- list(
    species = "Galleria mellonella (greater wax moth larva, last instar)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "400-500 mg",
    weight_median = "450 mg (assumed mean larval weight for mg/kg dosing)",
    organism = paste(
      "Nine Candida auris isolates spanning clades I, II, IV, and V (Table 1):",
      "EUCAST MIC 2-128 mg/L (CBS10913, 68, 72, 2588, 74, 65, 28, 35, 33)"
    ),
    disease_state = paste(
      "Lethal disseminated candidiasis (LD90 inoculum: 2 x 10^6 CFU/larva for",
      "CBS10913 and 2 x 10^5 CFU/larva for all other isolates); baseline",
      "hemolymph burden at start of therapy (2 h post-infection) 5.32 +/- 0.31",
      "log10 CFU/mL; untreated controls grew by 2.08 +/- 0.37 log10 CFU/mL",
      "over 24 h (Results, C. auris Pharmacodynamics)"
    ),
    dose_range = "Humanized fluconazole doses of 25 and 48 mg/kg q24h (hemolymph pooled from 2-3 larvae per timepoint at 2 h and 24 h post-infection)",
    regions = "Greece (Attikon University General Hospital, Athens)",
    notes = paste(
      "Companion EUCAST fit to Kroustali_2026_fluconazole_gmellonella_cauris_clsi_cfu.",
      "The EUCAST 24-h CFU targets (50% Emax = 12.1, stasis = 18.1, 1-log",
      "kill = 87.3, R^2 = 0.886) appear only as panel annotations inside Figure",
      "3 (right panel) and are not repeated in the Results prose."
    )
  )

  ini({
    # Kroustali 2026 Methods (PK/PD Analysis) and Figure 3 (right panel):
    # E = E0 + (Emax - E0) * EI^n / (EI50^n + EI^n).
    # Figure 3 right panel prints 50% Emax = 12.1, stasis = 18.1, and 1-log
    # kill = 87.3; asymptotes e0 = 2.60, emax = -2.00 and Hill slope
    # hill = 0.650 were digitised from the Figure 3 right curve (254 pixel
    # columns; free-fit Etop = 2.590, Ebot = -1.992, EI50 = 12.11, n = 0.652,
    # RMSE = 0.0050) and verified against printed stasis (18.12 vs 18.1) and
    # 1-log kill (86.8 vs 87.3).
    e0 <- 2.60
    label("Change in hemolymph C. auris burden over 24 h at zero exposure, E0 (log10 CFU/mL)") # digitised from Figure 3 right (asymptote not printed; verified against printed targets)

    emax <- -2.00
    label("Change in hemolymph C. auris burden over 24 h at saturating exposure, Emax (log10 CFU/mL)") # digitised from Figure 3 right (asymptote not printed; matches 'maximum 24-hour effect (2-log kill)' in Results)

    lec50 <- log(12.1)
    label("fAUC0-24/EUCAST MIC giving 50% of maximal 24-h CFU effect, EI50 (h)") # Figure 3 right panel annotation: 50% Emax = 12.1 (95% CI 8.1-18.2)

    lhill <- log(0.650)
    label("Hill coefficient of the 24-h CFU fAUC0-24/EUCAST MIC curve (unitless)") # digitised from Figure 3 right and algebraically verified against printed stasis = 18.1 and 1-log kill = 87.3

    fu <- fixed(0.88)
    label("Unbound fraction of fluconazole in Galleria mellonella hemolymph (fraction)") # Results (Multidose Experiments): 'An unbound fraction of 88% was consistently applied throughout the PK/PD analysis'

    log10_cfu0 <- fixed(5.32)
    label("Baseline hemolymph C. auris burden at start of therapy, 2 h post-infection (log10 CFU/mL)") # Results (C. auris Pharmacodynamics): 'from 5.32 +/- 0.31 log10CFU/mL before therapy'

    addSd <- fixed(0)
    label("Additive residual SD on 24-h hemolymph log_cfu (log10 CFU/mL)") # not reported (Figure 3 right gives R^2 = 0.886 only)
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    pkpd_index <- fu * AUC_FLUCONAZOLE / MIC

    dlog10cfu <- e0 + (emax - e0) * pkpd_index^hill / (pkpd_index^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
