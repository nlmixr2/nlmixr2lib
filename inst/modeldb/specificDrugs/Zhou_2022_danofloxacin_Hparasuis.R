Zhou_2022_danofloxacin_Hparasuis <- function() {
  description <- paste0(
    "Preclinical (pig, crossbred piglet, ex vivo porcine serum; Haemophilus parasuis). ",
    "Ex vivo sigmoid Emax PK/PD-index model for the antibacterial effect of danofloxacin ",
    "against swine-origin Haemophilus parasuis in porcine serum collected from piglets after ",
    "a single 2.5 mg/kg intramuscular dose (Zhou 2022 Table 2, H. parasuis Mean row; Figure 4D). ",
    "The observation Cc is the SIGNED change in log10 CFU/mL over 24 h of ex vivo incubation ",
    "(positive = net bacterial growth, negative = net bacterial kill) from an initial inoculum ",
    "of ~10^6 CFU/mL. Exposure enters through the canonical covariates AUC_DANOFLOXACIN_SERUM ",
    "(ex vivo serum AUC24h = C_serum * 24 h, in mg*h/L) and MIC (porcine SERUM MIC of the test ",
    "isolate, in mg/L; note Zhou 2022 found a 4.33-fold potentiation in porcine serum versus ",
    "HTM broth, so supply MIC_serum or MIC_HTM / 4.33), forming the PK/PD index AUC24h/MIC (h). ",
    "Methods prints E = E0 + Emax * C^N / (EC50^N + C^N), omitting the (Emax - E0) span factor; ",
    "Figure 4D (plateau near -4.9 log10 CFU/mL) and Table 2 bacteriostatic, bactericidal, and ",
    "eradication targets confirm that Table 2 Emax (-4.89) is the saturating plateau, so the ",
    "canonical plateau form E = e0 + (emax - e0) * ce^hill / (ec50^hill + ce^hill) is encoded. ",
    "Parameters are the Table 2 species-level means across three H. parasuis strains (4-10, ",
    "5-2, LM15): e0 = 2.28 log10 CFU/mL, emax = -4.89 log10 CFU/mL, ec50 = 23.3 h, hill = 1.92. ",
    "Solving this mean curve for E = 0, -3, and -4 yields AUC24h/MIC = 15.7, 39.8, and 64.5 h ",
    "against Table 2 means of per-strain targets 14.6, 37.8, and 62.9 h. No between-subject ",
    "variance components or residual error SD were reported, so there are no eta parameters ",
    "and addSd is held at 0 for typical-value simulation. Sibling models from the same paper: ",
    "Zhou_2022_danofloxacin_piglet_iv, Zhou_2022_danofloxacin_piglet_im, ",
    "Zhou_2022_danofloxacin_Pmultocida."
  )
  reference <- paste(
    "Zhou Y-F, Sun Z, Wang R-L, Li J-G, Niu C-Y, Li X-A, Feng Y-Y, Sun J, Liu Y-H, Liao X-P. (2022).",
    "Comparison of PK/PD Targets and Cutoff Values for Danofloxacin Against Pasteurella multocida",
    "and Haemophilus parasuis in Piglets.",
    "Frontiers in Veterinary Science 9:811967.",
    "doi:10.3389/fvets.2022.811967. PMID: 35187143. PMCID: PMC8847440.",
    "Model equation: Materials and Methods, 'Ex vivo Time-Kill and PK/PD Index Target for Efficacy'.",
    "Parameter estimates: Table 2 (H. parasuis Mean row), Figure 4D, Supplementary Figures S3E-S3F, and Supplementary Data Sheet 6.",
    sep = " "
  )
  vignette <- "Zhou_2022_danofloxacin_piglet"
  units <- list(
    time = "h",
    dosing = "mg*h/L (danofloxacin serum AUC24h supplied as covariate AUC_DANOFLOXACIN_SERUM)",
    concentration = "log10 CFU/mL (observation: signed 24 h change in bacterial count)"
  )

  depends <- c("AUC_DANOFLOXACIN_SERUM", "MIC")

  covariateData <- list(
    AUC_DANOFLOXACIN_SERUM = list(
      description = "Danofloxacin serum area under the concentration-time curve over 24 h (AUC24h), numerator of the AUC24h/MIC PK/PD index",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "In the ex vivo time-kill assay, filtered serum drawn at each post-IM sampling time ",
        "(0-48 h after 2.5 mg/kg IM in piglets) is incubated at constant concentration C_serum ",
        "for 24 h, so AUC24h = C_serum * 24 h (mg*h/L, numerically identical to ug*h/mL; ",
        "Supplementary Data Sheet 6). Set to 0 for drug-free pre-dose control serum so the ",
        "sigmoid term vanishes and Cc equals e0. When translating to in vivo dosing, supply the ",
        "24 h serum AUC from Zhou_2022_danofloxacin_piglet_im or another piglet PK model."
      ),
      source_name = "AUC24h (numerator of AUC24h/MIC in Zhou 2022 Materials and Methods, Table 2, and Supplementary Data Sheet 6)"
    ),
    MIC = list(
      description = "Danofloxacin minimum inhibitory concentration (MIC) in porcine serum against the test Haemophilus parasuis isolate",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Table 2 challenge isolates: H. parasuis 4-10 (MIC in serum = 0.063 mg/L, exact dilution ",
        "step 0.0625 mg/L), 5-2 (0.063 mg/L), and LM15 (0.031 mg/L, exact step 0.03125 mg/L). ",
        "IMPORTANT: Across n = 14 H. parasuis isolates (Supplementary Figure S1 and Supplementary ",
        "Data Sheet 8), danofloxacin MIC in porcine serum was markedly lower than in Haemophilus ",
        "test medium (HTM) broth, with a geometric-mean HTM/serum ratio of 4.33 (0.78 vs 0.18 mg/L, ",
        "P < 0.05). Supply the SERUM MIC here (or divide an HTM broth MIC by 4.33 when bridging ",
        "broth susceptibility distributions to serum PK/PD targets, as Zhou 2022 does for COPD ",
        "and dose calculations). Must be strictly positive."
      ),
      source_name = "MIC in serum (Zhou 2022 Table 2)"
    )
  )

  population <- list(
    species = "pig (crossbred piglet, Duroc x Landrace x Yorkshire; ex vivo porcine serum, Haemophilus parasuis)",
    n_subjects = 3L,
    n_studies = 1L,
    weight_range = "9.3 +/- 1.9 kg (mean +/- SD, 12 donor piglets)",
    organism = paste0(
      "Three swine-origin Haemophilus parasuis strains: 4-10 (serum MIC 0.063 mg/L), 5-2 ",
      "(serum MIC 0.063 mg/L), and LM15 (serum MIC 0.031 mg/L). Surveillance collection for ",
      "ECOFF: n = 263 clinical H. parasuis isolates collected in China 2015-2020 (HTM MIC range ",
      "0.004-128 mg/L, MIC50 0.25 mg/L, MIC90 4 mg/L, ECOFF 4 mg/L; Supplementary Table S1)."
    ),
    system = paste0(
      "Ex vivo time-kill assay in filtered porcine serum collected at 0-48 h after 2.5 mg/kg IM ",
      "danofloxacin in 12 piglets, inoculated to ~10^6 CFU/mL and enumerated by drop-plate counts ",
      "at 3, 6, 9, and 24 h (LOD 40 CFU/mL = 1.60 log10 CFU/mL). Fitted in WinNonlin 5.2 per ",
      "strain (R^2 = 0.97-0.98) and averaged across the three strains."
    ),
    disease_state = "ex vivo (serum from healthy piglets; swine respiratory pathogen H. parasuis)",
    dose_range = "Donor piglets received a single 2.5 mg/kg IM dose of danofloxacin; ex vivo serum AUC24h/MIC spanned 0 to ~1000 h",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = paste0(
      "Table 2 reports per-strain sigmoid Emax estimates and their arithmetic mean +/- SD: ",
      "4-10 (E0 = 2.05, Emax = -5.24, EC50 = 31.8, N = 1.64, R^2 = 0.97; targets 16.8 / 50.5 / 79.3 h), ",
      "5-2 (E0 = 2.88, Emax = -4.59, EC50 = 12.8, N = 1.80, R^2 = 0.98; targets 10.2 / 24.6 / 50.5 h), ",
      "LM15 (E0 = 1.91, Emax = -4.83, EC50 = 25.4, N = 2.31, R^2 = 0.97; targets 16.8 / 38.4 / 58.9 h), ",
      "Mean (E0 = 2.28 +/- 0.43, Emax = -4.89 +/- 0.27, EC50 = 23.3 +/- 7.89, N = 1.92 +/- 0.29; ",
      "mean targets 14.6 / 37.8 / 62.9 h). The P. multocida species-level ex vivo PD model is ",
      "packaged separately as Zhou_2022_danofloxacin_Pmultocida."
    )
  )

  ini({
    # =================================================================
    # Zhou 2022 Table 2, H. parasuis Mean row -- ex vivo sigmoid Emax
    # =================================================================
    # Methods prints E = E0 + Emax * C^N / (EC50^N + C^N), which omits
    # the (Emax - E0) span factor. Both Figure 4D (saturating plateau
    # near -4.9 log10 CFU/mL) and Table 2's targets (E = 0, -3, -4)
    # establish that Emax (-4.89) is the saturating plateau, i.e.
    #   E = e0 + (emax - e0) * ce^hill / (ec50^hill + ce^hill).
    # e0 and emax are signed log10 changes (natural scale). EC50 is
    # strictly positive (log scale). Hill coefficient N was estimated on
    # the natural scale in WinNonlin 5.2 and is kept bare (`hill`).
    e0 <- 2.28
    label("Change in log10 CFU/mL over 24 h in drug-free porcine serum E0 (log10 CFU/mL)") # Zhou 2022 Table 2, H. parasuis Mean, E0 = 2.28 +/- 0.43 (4-10: 2.05, 5-2: 2.88, LM15: 1.91)
    emax <- -4.89
    label("Change in log10 CFU/mL over 24 h at saturating danofloxacin exposure Emax; negative = kill (log10 CFU/mL)") # Zhou 2022 Table 2, H. parasuis Mean, Emax = -4.89 +/- 0.27 (4-10: -5.24, 5-2: -4.59, LM15: -4.83)
    lec50 <- log(23.3)
    label("AUC24h/MIC producing half of the maximal antibacterial effect EC50 (h)") # Zhou 2022 Table 2, H. parasuis Mean, EC50 = 23.3 +/- 7.89 h (4-10: 31.8, 5-2: 12.8, LM15: 25.4)
    hill <- 1.92
    label("Hill coefficient N, steepness of the AUC24h/MIC-effect curve (unitless)") # Zhou 2022 Table 2, H. parasuis Mean, N = 1.92 +/- 0.29 (4-10: 1.64, 5-2: 1.80, LM15: 2.31); natural scale per WinNonlin 5.2

    # =================================================================
    # Residual error -- not reported
    # =================================================================
    # Zhou 2022 Table 2 reports R^2 = 0.97-0.98 only and no residual SD,
    # so addSd is held at 0 for deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on 24 h log10 CFU/mL change; not reported in Zhou 2022 (log10 CFU/mL)") # Zhou 2022 Table 2 reports R^2 only; no residual error SD
  })

  model({
    ec50 <- exp(lec50)

    # Ex vivo serum PK/PD index AUC24h/MIC (h). Supply serum MIC (or HTM MIC / 4.33).
    ce <- AUC_DANOFLOXACIN_SERUM / MIC

    # Zhou 2022 sigmoid Emax equation in canonical plateau form.
    # Cc is the signed change in log10 CFU/mL over 24 h of ex vivo
    # incubation (positive = net growth, negative = net kill).
    Cc <- e0 + (emax - e0) * ce^hill / (ec50^hill + ce^hill)
    Cc ~ add(addSd)
  })
}
