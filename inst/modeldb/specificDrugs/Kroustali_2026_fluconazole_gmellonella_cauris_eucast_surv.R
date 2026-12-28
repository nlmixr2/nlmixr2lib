Kroustali_2026_fluconazole_gmellonella_cauris_eucast_surv <- function() {
  description <- paste(
    "Preclinical (Galleria mellonella larva; Candida auris infection).",
    "Sigmoid Emax PK/PD-index model of Kroustali 2026 relating 7-day larval",
    "survival probability to the free-drug hemolymph fAUC0-24/MIC using",
    "EUCAST broth microdilution MICs across nine C. auris isolates",
    "representing five clades (EUCAST MIC 2-128 mg/L; Figure 5 right panel,",
    "R^2 = 0.974). prob_survival_7d = emax * X^hill / (ec50^hill + X^hill)",
    "with emax = 1 (100% survival ceiling; Emin = 0), ec50 = 16.3 h (printed",
    "EI50; 95% CI 13.2-19.5), and hill = 1.622 (algebraically overdetermined",
    "to 4 significant figures from the printed EI50 = 16.3, EI80 = 38.3, and",
    "EI90 = 63.2 targets and verified against the Figure 5 right curve to",
    "0.53% RMSE). There is no PK ODE: exposure enters via AUC_FLUCONAZOLE",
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
    "(PK/PD Analysis) and Figure 5 (right panel). Unbound fraction: Results",
    "(Multidose Experiments).",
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
        "diffusion assay and linear trapezoidal integration: 158.05, 306.22, and",
        "625.80 mg*h/L after single 10, 20, and 40 mg/kg injections, and 410 and",
        "756 mg*h/L on day 1 of 25 and 48 mg/kg q24h dosing (4-day means 410.73",
        "and 654.61 mg*h/L). The model multiplies by fu = 0.88 to obtain fAUC0-24.",
        "Set to 0 for drug-free controls, where prob_survival_7d = 0."
      ),
      source_name = "AUC0-24 (Kroustali 2026 Methods, Pharmacokinetics; Results, Single-Dose and Multidose Experiments; Figure 1B)"
    ),
    MIC = list(
      description = "Fluconazole MIC against the challenge Candida auris isolate by EUCAST reference broth microdilution (median of triplicate)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Kroustali 2026 Table 1, column EUCAST: 2, 4, 8, 16, 32, and 128 mg/L across the nine C. auris isolates (CBS10913, 68, 72, 2588, 74, 65, 28, 35, 33). Must be positive.",
      source_name = "EUCAST MIC (Kroustali 2026 Table 1)"
    )
  )

  population <- list(
    species = "Galleria mellonella (greater wax moth larva, last instar)",
    n_subjects = 126L,
    n_studies = 1L,
    weight_range = "400-500 mg",
    weight_median = "450 mg (assumed mean larval weight for mg/kg dosing)",
    organism = paste(
      "Nine Candida auris isolates spanning clades I, II, IV, and V (Table 1):",
      "CBS10913 (clade II, WT, EUCAST MIC 2 mg/L), 68, 65, and 33 (clades I,",
      "V, and IV, WT, EUCAST MIC 4 mg/L), 28 and 35 (clades V and IV, WT,",
      "EUCAST MIC 8 mg/L), 72 (clade I, WT, EUCAST MIC 16 mg/L), 2588 (clade",
      "I, WT, EUCAST MIC 32 mg/L), and 74 (clade I, ERG11 Y132F, EUCAST MIC",
      "128 mg/L)"
    ),
    disease_state = paste(
      "Lethal disseminated candidiasis (LD90 inoculum: 2 x 10^6 CFU/larva for",
      "CBS10913 and 2 x 10^5 CFU/larva for all other C. auris isolates; 20 uL",
      "into hemocoel via last left proleg); incubated at 37 C; 100% 7-day",
      "mortality in drug-free controls"
    ),
    dose_range = paste(
      "Humanized fluconazole doses of 25 and 48 mg/kg every 24 h for 4 days",
      "(20 uL into first right proleg starting 2 h post-infection), matching",
      "human 400 and 800 mg/day AUC0-24 (n = 7 larvae/group for survival plus",
      "n = 7 drug-free controls per isolate)"
    ),
    regions = "Greece (Attikon University General Hospital, Athens)",
    notes = paste(
      "Companion EUCAST fit to Kroustali_2026_fluconazole_gmellonella_cauris_clsi_surv.",
      "Hemolymph unbound fraction: 88.74% +/- 0.68% in vitro and 87.92% in",
      "vivo; 88% applied consistently throughout PK/PD analysis."
    )
  )

  ini({
    # Kroustali 2026 Methods (PK/PD Analysis), Results (PK/PD Analysis), and
    # Figure 5 (right panel). Normalized to [0, 1] probability scale.
    emax <- fixed(1)
    label("Maximum 7-day larval survival probability ceiling (fraction)") # Methods and Figure 5: normalized 0-100% survival sigmoid, Emin = 0, Emax = 100% = 1

    lec50 <- log(16.3)
    label("fAUC0-24/EUCAST MIC giving 50% 7-day survival, EI50 (h)") # Results (PK/PD Analysis) and Figure 5 right: EI50 = 16.3 (95% CI 13.2-19.5)

    # Hill slope back-solved from the printed quantile triple (EI50 = 16.3,
    # EI80 = 38.3, EI90 = 63.2): ln(4)/ln(38.3/16.3) = 1.6228,
    # ln(9)/ln(63.2/16.3) = 1.6214, ln(9/4)/ln(63.2/38.3) = 1.6191.
    # Verified against the Figure 5 right curve (211 pixel columns, RMSE 0.53%).
    lhill <- log(1.622)
    label("Hill coefficient of the 7-day survival fAUC0-24/EUCAST MIC curve (unitless)") # back-solved from printed EI50 = 16.3, EI80 = 38.3, EI90 = 63.2 (Results and Figure 5 right); verified against Figure 5 right

    fu <- fixed(0.88)
    label("Unbound fraction of fluconazole in Galleria mellonella hemolymph (fraction)") # Results (Multidose Experiments): 'An unbound fraction of 88% was consistently applied throughout the PK/PD analysis'

    addSd <- fixed(0)
    label("Additive residual SD on 7-day survival probability (fraction)") # not reported (Figure 5 gives R^2 = 0.974 only)
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    pkpd_index <- fu * AUC_FLUCONAZOLE / MIC

    prob_survival_7d <- emax * pkpd_index^hill / (pkpd_index^hill + ec50^hill)
    prob_survival_7d ~ add(addSd)
  })
}
