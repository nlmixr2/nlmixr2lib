Zhou_2022_danofloxacin_Pmultocida <- function() {
  description <- paste0(
    "Preclinical (pig, crossbred piglet, ex vivo porcine serum; Pasteurella multocida). ",
    "Ex vivo sigmoid Emax PK/PD-index model for the antibacterial effect of danofloxacin ",
    "against swine-origin Pasteurella multocida in porcine serum collected from piglets after ",
    "a single 2.5 mg/kg intramuscular dose (Zhou 2022 Table 2, P. multocida Mean row; Figure 4C). ",
    "The observation Cc is the SIGNED change in log10 CFU/mL over 24 h of ex vivo incubation ",
    "(positive = net bacterial growth, negative = net bacterial kill) from an initial inoculum ",
    "of ~10^6 CFU/mL. Exposure enters through the canonical covariates AUC_DANOFLOXACIN_SERUM ",
    "(ex vivo serum AUC24h = C_serum * 24 h, in mg*h/L) and MIC (serum MIC of the test isolate, ",
    "in mg/L), forming the PK/PD index AUC24h/MIC (h). Methods prints ",
    "E = E0 + Emax * C^N / (EC50^N + C^N), omitting the (Emax - E0) span factor; Figure 4C ",
    "(plateau near -4.3 log10 CFU/mL) and Table 2 bacteriostatic, bactericidal, and eradication ",
    "targets confirm that Table 2 Emax (-4.49) is the saturating plateau, so the canonical ",
    "plateau form E = e0 + (emax - e0) * ce^hill / (ec50^hill + ce^hill) is encoded here. ",
    "Parameters are the Table 2 species-level means across two P. multocida strains (NM5-7, ",
    "MIC 0.125 mg/L; CVCC434, MIC 0.031 mg/L): e0 = 2.12 log10 CFU/mL, emax = -4.49 log10 CFU/mL, ",
    "ec50 = 37.8 h, hill = 5.67. Solving this mean curve for E = 0, -3, and -4 yields AUC24h/MIC ",
    "= 33.1, 47.0, and 59.0 h against Table 2 means of per-strain targets 32.0, 49.8, and 66.9 h. ",
    "No between-subject variance components or residual error SD were reported, so there are ",
    "no eta parameters and addSd is held at 0 for typical-value simulation. Sibling models ",
    "from the same paper: Zhou_2022_danofloxacin_piglet_iv, Zhou_2022_danofloxacin_piglet_im, ",
    "Zhou_2022_danofloxacin_Hparasuis."
  )
  reference <- paste(
    "Zhou Y-F, Sun Z, Wang R-L, Li J-G, Niu C-Y, Li X-A, Feng Y-Y, Sun J, Liu Y-H, Liao X-P. (2022).",
    "Comparison of PK/PD Targets and Cutoff Values for Danofloxacin Against Pasteurella multocida",
    "and Haemophilus parasuis in Piglets.",
    "Frontiers in Veterinary Science 9:811967.",
    "doi:10.3389/fvets.2022.811967. PMID: 35187143. PMCID: PMC8847440.",
    "Model equation: Materials and Methods, 'Ex vivo Time-Kill and PK/PD Index Target for Efficacy'.",
    "Parameter estimates: Table 2 (P. multocida Mean row), Figure 4C, Supplementary Figure S3D, and Supplementary Data Sheet 6.",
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
      description = "Danofloxacin minimum inhibitory concentration (MIC) in porcine serum against the test Pasteurella multocida isolate",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Table 2 challenge isolates: P. multocida NM5-7 (MIC in serum = 0.125 mg/L, text prints ",
        "0.13 mg/L) and CVCC434 (MIC in serum = 0.031 mg/L, exact dilution step 0.03125 mg/L). ",
        "Across n = 7 P. multocida isolates tested in both Mueller-Hinton broth and porcine serum ",
        "(Supplementary Figure S1 and Supplementary Data Sheet 8), no significant serum potentiation ",
        "was observed (geometric mean 0.25 vs 0.28 mg/L, NS), so broth and serum MICs are ",
        "interchangeable for P. multocida. Must be strictly positive."
      ),
      source_name = "MIC in serum (Zhou 2022 Table 2)"
    )
  )

  population <- list(
    species = "pig (crossbred piglet, Duroc x Landrace x Yorkshire; ex vivo porcine serum, Pasteurella multocida)",
    n_subjects = 2L,
    n_studies = 1L,
    weight_range = "9.3 +/- 1.9 kg (mean +/- SD, 12 donor piglets)",
    organism = paste0(
      "Two swine-origin Pasteurella multocida strains: NM5-7 (serum MIC 0.125 mg/L) and CVCC434 ",
      "(serum MIC 0.031 mg/L). Surveillance collection for ECOFF: n = 931 swine-origin P. multocida ",
      "isolates (MIC50 0.016 mg/L, MIC90 0.06 mg/L, ECOFF 0.03 mg/L; Supplementary Table S1)."
    ),
    system = paste0(
      "Ex vivo time-kill assay in filtered porcine serum collected at 0-48 h after 2.5 mg/kg IM ",
      "danofloxacin in 12 piglets, inoculated to ~10^6 CFU/mL and enumerated by drop-plate counts ",
      "at 3, 6, 9, and 24 h (LOD 40 CFU/mL = 1.60 log10 CFU/mL). Fitted in WinNonlin 5.2 per ",
      "strain (R^2 = 0.93 for NM5-7, 0.96 for CVCC434) and averaged across the two strains."
    ),
    disease_state = "ex vivo (serum from healthy piglets; swine respiratory pathogen P. multocida)",
    dose_range = "Donor piglets received a single 2.5 mg/kg IM dose of danofloxacin; ex vivo serum AUC24h/MIC spanned 0 to ~1000 h",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = paste0(
      "Table 2 reports per-strain sigmoid Emax estimates and their arithmetic mean +/- SD: ",
      "NM5-7 (E0 = 2.95, Emax = -4.29, EC50 = 38.9, N = 3.13, R^2 = 0.93; targets 33.1 / 58.7 / 86.8 h), ",
      "CVCC434 (E0 = 1.29, Emax = -4.69, EC50 = 36.7, N = 8.20, R^2 = 0.96; targets 30.9 / 40.9 / 47.1 h), ",
      "Mean (E0 = 2.12 +/- 0.83, Emax = -4.49 +/- 0.20, EC50 = 37.8 +/- 1.10, N = 5.67 +/- 2.54; ",
      "mean targets 32.0 / 49.8 / 66.9 h). The H. parasuis species-level ex vivo PD model is ",
      "packaged separately as Zhou_2022_danofloxacin_Hparasuis."
    )
  )

  ini({
    # =================================================================
    # Zhou 2022 Table 2, P. multocida Mean row -- ex vivo sigmoid Emax
    # =================================================================
    # Methods prints E = E0 + Emax * C^N / (EC50^N + C^N), which omits
    # the (Emax - E0) span factor. Both Figure 4C (saturating plateau
    # near -4.3 log10 CFU/mL) and Table 2's targets (E = 0, -3, -4)
    # establish that Emax (-4.49) is the saturating plateau, i.e.
    #   E = e0 + (emax - e0) * ce^hill / (ec50^hill + ce^hill).
    # e0 and emax are signed log10 changes (natural scale). EC50 is
    # strictly positive (log scale). Hill coefficient N was estimated on
    # the natural scale in WinNonlin 5.2 and is kept bare (`hill`).
    e0 <- 2.12
    label("Change in log10 CFU/mL over 24 h in drug-free porcine serum E0 (log10 CFU/mL)") # Zhou 2022 Table 2, P. multocida Mean, E0 = 2.12 +/- 0.83 (NM5-7: 2.95, CVCC434: 1.29)
    emax <- -4.49
    label("Change in log10 CFU/mL over 24 h at saturating danofloxacin exposure Emax; negative = kill (log10 CFU/mL)") # Zhou 2022 Table 2, P. multocida Mean, Emax = -4.49 +/- 0.20 (NM5-7: -4.29, CVCC434: -4.69)
    lec50 <- log(37.8)
    label("AUC24h/MIC producing half of the maximal antibacterial effect EC50 (h)") # Zhou 2022 Table 2, P. multocida Mean, EC50 = 37.8 +/- 1.10 h (NM5-7: 38.9, CVCC434: 36.7)
    hill <- 5.67
    label("Hill coefficient N, steepness of the AUC24h/MIC-effect curve (unitless)") # Zhou 2022 Table 2, P. multocida Mean, N = 5.67 +/- 2.54 (NM5-7: 3.13, CVCC434: 8.20); natural scale per WinNonlin 5.2

    # =================================================================
    # Residual error -- not reported
    # =================================================================
    # Zhou 2022 Table 2 reports R^2 = 0.93-0.96 only and no residual SD,
    # so addSd is held at 0 for deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on 24 h log10 CFU/mL change; not reported in Zhou 2022 (log10 CFU/mL)") # Zhou 2022 Table 2 reports R^2 only; no residual error SD
  })

  model({
    ec50 <- exp(lec50)

    # Ex vivo serum PK/PD index AUC24h/MIC (h).
    ce <- AUC_DANOFLOXACIN_SERUM / MIC

    # Zhou 2022 sigmoid Emax equation in canonical plateau form.
    # Cc is the signed change in log10 CFU/mL over 24 h of ex vivo
    # incubation (positive = net growth, negative = net kill).
    Cc <- e0 + (emax - e0) * ce^hill / (ec50^hill + ce^hill)
    Cc ~ add(addSd)
  })
}
