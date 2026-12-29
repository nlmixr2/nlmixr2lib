Kroustali_2026_fluconazole_gmellonella_calbicans_clsi_surv <- function() {
  description <- paste(
    "Preclinical (Galleria mellonella larva; Candida albicans infection).",
    "Sigmoid Emax PK/PD-index model of Kroustali 2026 relating 7-day larval",
    "survival probability to the free-drug hemolymph fAUC0-24/MIC using",
    "CLSI broth microdilution MICs across four C. albicans validation",
    "isolates (CLSI MIC 0.5-16 mg/L; Figure 2F, R^2 = 0.996).",
    "prob_survival_7d = emax * X^hill / (ec50^hill + X^hill) with emax = 1",
    "(100% survival ceiling; Emin = 0), ec50 = 28.0 h (printed EI50; 95% CI",
    "24.9-31.8), and hill = 2.184 (algebraically overdetermined to 3-4",
    "significant figures from the printed EI50 = 28.0, EI80 = 52.8, and",
    "EI90 = 76.6 targets and verified against the Figure 2F black curve to",
    "0.15% RMSE). There is no PK ODE: exposure enters via AUC_FLUCONAZOLE",
    "(total 0-24 h AUC) and MIC, scaled by the measured hemolymph unbound",
    "fraction fu = 0.88. One of eight sibling models from Kroustali 2026",
    "sharing the vignette Kroustali_2026_fluconazole_gmellonella."
  )
  reference <- paste(
    "Kroustali V, Pournaras S, Meletiadis J. (2026).",
    "Can Fluconazole Be Used to Treat Non-Resistant Candida (Candidozyma)",
    "auris Infections? Preclinical Pharmacokinetic/Pharmacodynamic Data From",
    "a Galleria mellonella Infection Model.",
    "J Infect Dis 234(1):143-153.",
    "doi:10.1093/infdis/jiag182. PMID: 41856171. PMCID: PMC13431670.",
    "Structural model: Methods (PK/PD Analysis). Targets and curve: Results",
    "(Validation of the G. mellonella Infection Model) and Figure 2F.",
    "Unbound fraction: Results (Multidose Experiments).",
    sep = " "
  )
  vignette <- "Kroustali_2026_fluconazole_gmellonella"
  units <- list(
    time = "h",
    dosing = "none (fluconazole exposure is supplied as covariates)",
    concentration = "probability (0-1) of 7-day larval survival"
  )

  covariateData <- list(
    AUC_FLUCONAZOLE = list(
      description = "Total fluconazole 0-24 h AUC in Galleria mellonella hemolymph (or human serum when projecting PTA), before unbound-fraction scaling",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Kroustali 2026 measured total hemolymph AUC0-24 by microbiological agar",
        "diffusion assay and linear trapezoidal integration: 410 mg*h/L on day 1",
        "(4-day mean 410.73 mg*h/L) after the humanized 25 mg/kg q24h dose used",
        "in the C. albicans validation experiments (Figure 2A-D). The model",
        "multiplies by fu = 0.88 to obtain fAUC0-24. Set to 0 for drug-free",
        "controls, where prob_survival_7d = 0."
      ),
      source_name = "AUC0-24 (Kroustali 2026 Methods, Pharmacokinetics; Results, Multidose Experiments; Figure 1B-C)"
    ),
    MIC = list(
      description = "Fluconazole MIC against the challenge Candida albicans isolate by CLSI reference broth microdilution (median of triplicate)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Kroustali 2026 Table 1, column CLSI: K-1 (0.5 mg/L), 1713 (1 mg/L), 3008 (4 mg/L), and 98-210 (16 mg/L). Must be positive.",
      source_name = "CLSI MIC (Kroustali 2026 Table 1)"
    )
  )

  population <- list(
    species = "Galleria mellonella (greater wax moth larva, last instar)",
    n_subjects = 56L,
    n_studies = 1L,
    weight_range = "400-500 mg",
    weight_median = "450 mg (assumed mean larval weight for mg/kg dosing)",
    organism = paste(
      "Four Candida albicans isolates used for model validation (Table 1):",
      "K-1 (WT, CLSI MIC 0.5 mg/L), 1713 (CLSI MIC 1 mg/L), 3008 (CLSI MIC",
      "4 mg/L), and 98-210 (CLSI MIC 16 mg/L)"
    ),
    disease_state = paste(
      "Lethal disseminated candidiasis (LD90 inoculum: 5 x 10^5 CFU/larva for",
      "K-1 and 98-210; 4 x 10^5 CFU/larva for 1713 and 3008; 20 uL into",
      "hemocoel via last left proleg); incubated at 37 C; 100% 7-day mortality",
      "in drug-free controls"
    ),
    dose_range = paste(
      "Humanized fluconazole dose of 25 mg/kg every 24 h for 4 days (matching",
      "human 400 mg/day AUC0-24; n = 7 treated + 7 drug-free control larvae",
      "per isolate for survival, Figure 2A-D)"
    ),
    regions = "Greece (Attikon University General Hospital, Athens)",
    notes = paste(
      "n_subjects = 56 reflects 4 C. albicans isolates x (7 treated + 7",
      "control) survival larvae; extra larvae from groups of 25 were used for",
      "fungal burden and PK sampling. Abstract prints EI90 = 76.5 whereas",
      "Results and Figure 2F print 76.6; this model yields EI90 = 76.57."
    )
  )

  ini({
    # Kroustali 2026 Methods (PK/PD Analysis), Results (Validation of the
    # G. mellonella Infection Model), and Figure 2F (black curve).
    emax <- fixed(1)
    label("Maximum 7-day larval survival probability ceiling (fraction)") # Methods and Figure 2F: normalized 0-100% survival sigmoid, Emin = 0, Emax = 100% = 1

    lec50 <- log(28.0)
    label("fAUC0-24/CLSI MIC giving 50% 7-day survival, EI50 (h)") # Results and Figure 2F: EI50 = 28.0 (95% CI 24.9-31.8)

    # Hill slope back-solved from the printed quantile triple (EI50 = 28.0,
    # EI80 = 52.8, EI90 = 76.6): ln(4)/ln(52.8/28.0) = 2.1855,
    # ln(9)/ln(76.6/28.0) = 2.1833, ln(9/4)/ln(76.6/52.8) = 2.1794.
    # Verified against the Figure 2F black curve (124 pixel columns, RMSE 0.15%).
    lhill <- log(2.184)
    label("Hill coefficient of the 7-day survival fAUC0-24/CLSI MIC curve (unitless)") # back-solved from printed EI50 = 28.0, EI80 = 52.8, EI90 = 76.6 (Results and Figure 2F); verified against Figure 2F

    fu <- fixed(0.88)
    label("Unbound fraction of fluconazole in Galleria mellonella hemolymph (fraction)") # Results (Multidose Experiments): 'An unbound fraction of 88% was consistently applied throughout the PK/PD analysis'

    addSd <- fixed(0)
    label("Additive residual SD on 7-day survival probability (fraction)") # not reported (Figure 2F gives R^2 = 0.996 only)
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    pkpd_index <- fu * AUC_FLUCONAZOLE / MIC

    prob_survival_7d <- emax * pkpd_index^hill / (pkpd_index^hill + ec50^hill)
    prob_survival_7d ~ add(addSd)
  })
}
