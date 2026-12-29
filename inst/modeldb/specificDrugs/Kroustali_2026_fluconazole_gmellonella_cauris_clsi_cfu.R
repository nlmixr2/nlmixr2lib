Kroustali_2026_fluconazole_gmellonella_cauris_clsi_cfu <- function() {
  description <- paste(
    "Preclinical (Galleria mellonella larva; Candida auris infection).",
    "Sigmoid Emax PK/PD-index model of Kroustali 2026 relating the 24-hour",
    "change in hemolymph C. auris burden (log10 CFU/mL from baseline at 2 h",
    "post-infection) to free-drug hemolymph fAUC0-24/MIC using CLSI broth",
    "microdilution MICs across nine C. auris isolates (CLSI MIC 1-64 mg/L;",
    "Figure 3 left panel, R^2 = 0.918). dlog10cfu = e0 + (emax - e0) *",
    "X^hill / (X^hill + ec50^hill), and log_cfu = log10_cfu0 + dlog10cfu.",
    "Kroustali 2026 printed EI50 (50% Emax) = 17.6 (95% CI 12.3-25.3),",
    "stasis = 27.1 (18.8-39.6), and 1-log kill = 143.6 (86.2-254) without",
    "tabulating the asymptotes or Hill slope; e0 = 2.60 log10 CFU/mL,",
    "emax = -2.00 log10 CFU/mL, and hill = 0.609 were recovered by digitising",
    "the Figure 3 left curve (287 pixel columns, RMSE 0.005 log10 CFU/mL)",
    "and cross-verified against the printed stasis and 1-log kill targets",
    "(27.08 and 144.2, within 0.5%). There is no PK ODE: exposure enters via",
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
    "(C. auris Pharmacodynamics). Targets and curve: Results (PK/PD Analysis)",
    "and Figure 3 (left panel). Unbound fraction: Results (Multidose",
    "Experiments).",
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
      description = "Fluconazole MIC against the challenge Candida auris isolate by CLSI reference broth microdilution (median of triplicate)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Kroustali 2026 Table 1, column CLSI: 1, 2, 4, 16, and 64 mg/L across the nine C. auris isolates. Must be positive.",
      source_name = "CLSI MIC (Kroustali 2026 Table 1)"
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
      "CLSI MIC 1-64 mg/L (CBS10913, 68, 72, 2588, 74, 65, 28, 35, 33)"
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
      "Number of individual larvae per pooled CFU sample: 2-3 larvae per",
      "timepoint allocated from groups of 25 per isolate (Methods, G. mellonella",
      "Infection Model and Pharmacodynamics). Hemolymph unbound fraction 88%",
      "applied consistently throughout PK/PD analysis."
    )
  )

  ini({
    # Kroustali 2026 Methods (PK/PD Analysis) and Figure 3 (left panel):
    # E = E0 + (Emax - E0) * EI^n / (EI50^n + EI^n).
    # Only EI50 = 17.6, stasis = 27.1, and 1-log kill = 143.6 are printed;
    # asymptotes e0 = 2.60, emax = -2.00 and Hill slope hill = 0.609 were
    # digitised from the Figure 3 left curve (287 pixel columns; free-fit
    # Etop = 2.599, Ebot = -1.997, EI50 = 17.48, n = 0.610, RMSE = 0.0049)
    # and verified against printed stasis (27.08 vs 27.1) and 1-log kill
    # (144.2 vs 143.6).
    e0 <- 2.60
    label("Change in hemolymph C. auris burden over 24 h at zero exposure, E0 (log10 CFU/mL)") # digitised from Figure 3 left (asymptote not printed; verified against printed targets)

    emax <- -2.00
    label("Change in hemolymph C. auris burden over 24 h at saturating exposure, Emax (log10 CFU/mL)") # digitised from Figure 3 left (asymptote not printed; matches 'maximum 24-hour effect (2-log kill)' in Results)

    lec50 <- log(17.6)
    label("fAUC0-24/CLSI MIC giving 50% of maximal 24-h CFU effect, EI50 (h)") # Results (PK/PD Analysis) and Figure 3 left: 50% Emax = 17.6 (95% CI 12.3-25.3)

    lhill <- log(0.609)
    label("Hill coefficient of the 24-h CFU fAUC0-24/CLSI MIC curve (unitless)") # digitised from Figure 3 left and algebraically verified against printed stasis = 27.1 and 1-log kill = 143.6

    fu <- fixed(0.88)
    label("Unbound fraction of fluconazole in Galleria mellonella hemolymph (fraction)") # Results (Multidose Experiments): 'An unbound fraction of 88% was consistently applied throughout the PK/PD analysis'

    log10_cfu0 <- fixed(5.32)
    label("Baseline hemolymph C. auris burden at start of therapy, 2 h post-infection (log10 CFU/mL)") # Results (C. auris Pharmacodynamics): 'from 5.32 +/- 0.31 log10CFU/mL before therapy'

    addSd <- fixed(0)
    label("Additive residual SD on 24-h hemolymph log_cfu (log10 CFU/mL)") # not reported (Figure 3 left gives R^2 = 0.918 only)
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
