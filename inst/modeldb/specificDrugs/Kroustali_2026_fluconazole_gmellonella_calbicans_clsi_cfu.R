Kroustali_2026_fluconazole_gmellonella_calbicans_clsi_cfu <- function() {
  description <- paste(
    "Preclinical (Galleria mellonella larva; Candida albicans infection).",
    "Sigmoid Emax PK/PD-index model of Kroustali 2026 relating the 24-hour",
    "change in hemolymph C. albicans burden (log10 CFU/mL from baseline at",
    "2 h post-infection) to free-drug hemolymph fAUC0-24/MIC using CLSI",
    "broth microdilution MICs across four C. albicans validation isolates",
    "(CLSI MIC 0.5-16 mg/L; Figure 2E black curve, R^2 = 0.98).",
    "dlog10cfu = e0 + (emax - e0) * X^hill / (X^hill + ec50^hill), and",
    "log_cfu = log10_cfu0 + dlog10cfu. Kroustali 2026 printed net stasis /",
    "50% Emax = 35.5 (95% CI 20.9-58.8) and 1-log kill = 825 (304-2138)",
    "without tabulating the asymptotes or Hill slope; e0 = 1.25 log10",
    "CFU/mL, emax = -1.25 log10 CFU/mL (symmetric around zero, making stasis",
    "coincide exactly with 50% Emax), and hill = 0.699 were recovered by",
    "digitising the Figure 2E black curve (232 pixel columns, free-fit",
    "RMSE 0.004 log10 CFU/mL) and cross-verified against the printed 1-log",
    "kill target (823.0 vs 825, -0.25%). There is no PK ODE: exposure enters",
    "via AUC_FLUCONAZOLE (total 0-24 h AUC) and MIC, scaled by the measured",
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
    "Structural model: Methods (PK/PD Analysis). Baseline burden, targets,",
    "and curve: Results (Validation of the G. mellonella Infection Model)",
    "and Figure 2E. Unbound fraction: Results (Multidose Experiments).",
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
        "for the humanized 25 mg/kg dose. The model multiplies by fu = 0.88 to",
        "obtain fAUC0-24. Set to 0 for drug-free growth controls, where",
        "dlog10cfu reduces to e0."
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
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "400-500 mg",
    weight_median = "450 mg (assumed mean larval weight for mg/kg dosing)",
    organism = paste(
      "Four Candida albicans validation isolates (Table 1): K-1 (WT, CLSI MIC",
      "0.5 mg/L), 1713 (1 mg/L), 3008 (4 mg/L), and 98-210 (16 mg/L)"
    ),
    disease_state = paste(
      "Lethal disseminated candidiasis (LD90 inoculum: 5 x 10^5 CFU/larva for",
      "K-1 and 98-210; 4 x 10^5 CFU/larva for 1713 and 3008); baseline",
      "hemolymph burden at start of therapy (2 h post-infection) 4.18 +/- 0.15",
      "log10 CFU/mL; untreated controls grew by 1.06 +/- 0.13 log10 CFU/mL",
      "over 24 h (Results, Validation of the G. mellonella Infection Model)"
    ),
    dose_range = "Humanized fluconazole dose of 25 mg/kg q24h (hemolymph pooled from 2-3 larvae per timepoint at 2 h and 24 h post-infection)",
    regions = "Greece (Attikon University General Hospital, Athens)",
    notes = paste(
      "Validation fit against murine disseminated candidiasis literature",
      "(Andes 1999, Louie 1998: 50% Emax fAUC0-24/CLSI MIC 16.4-38.7 vs",
      "35.5 here). Hemolymph unbound fraction 88% applied throughout."
    )
  )

  ini({
    # Kroustali 2026 Methods (PK/PD Analysis) and Figure 2E (black curve):
    # E = E0 + (Emax - E0) * EI^n / (EI50^n + EI^n).
    # Printed: stasis / 50% Emax = 35.5 and 1-log kill = 825. Because net
    # stasis (E = 0) equals 50% Emax (EI50 = 35.5), the asymptotes are
    # symmetric (e0 = -emax). Digitising the Figure 2E black curve (232 pixel
    # columns; free-fit Etop = 1.244, Ebot = -1.259, EI50 = 35.43, n = 0.698,
    # RMSE = 0.0039) yields e0 = 1.25, emax = -1.25, hill = 0.699, reproducing
    # stasis = 35.50 exactly and 1-log kill = 823.0 vs printed 825 (-0.25%).
    e0 <- 1.25
    label("Change in hemolymph C. albicans burden over 24 h at zero exposure, E0 (log10 CFU/mL)") # digitised from Figure 2E black curve (asymptote not printed; symmetric with emax so stasis = 50% Emax)

    emax <- -1.25
    label("Change in hemolymph C. albicans burden over 24 h at saturating exposure, Emax (log10 CFU/mL)") # digitised from Figure 2E black curve (asymptote not printed; symmetric with e0 so stasis = 50% Emax)

    lec50 <- log(35.5)
    label("fAUC0-24/CLSI MIC giving 50% of maximal 24-h CFU effect and stasis, EI50 (h)") # Results and Figure 2E: Stasis/50% Emax = 35.5 (95% CI 20.9-58.8)

    lhill <- log(0.699)
    label("Hill coefficient of the 24-h CFU fAUC0-24/CLSI MIC curve (unitless)") # digitised from Figure 2E black curve and algebraically verified against printed 1-log kill = 825

    fu <- fixed(0.88)
    label("Unbound fraction of fluconazole in Galleria mellonella hemolymph (fraction)") # Results (Multidose Experiments): 'An unbound fraction of 88% was consistently applied throughout the PK/PD analysis'

    log10_cfu0 <- fixed(4.18)
    label("Baseline hemolymph C. albicans burden at start of therapy, 2 h post-infection (log10 CFU/mL)") # Results (Validation of the G. mellonella Infection Model): 'Starting from 4.18 +/- 0.15 log10CFU/mL'

    addSd <- fixed(0)
    label("Additive residual SD on 24-h hemolymph log_cfu (log10 CFU/mL)") # not reported (Figure 2E gives R^2 = 0.98 only)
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
