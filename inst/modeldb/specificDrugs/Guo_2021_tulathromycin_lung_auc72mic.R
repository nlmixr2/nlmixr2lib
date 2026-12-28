Guo_2021_tulathromycin_lung_auc72mic <- function() {
  description <- paste0(
    "Preclinical (guinea pig, neutropenic, Haemophilus parasuis-infected). In vivo inhibitory sigmoid ",
    "Emax PK/PD-index model for the effect of a single intramuscular dose of tulathromycin on the lung ",
    "H. parasuis load 72 h after dosing. This file carries the fit driven by the AUC72h/MIC index ",
    "computed from lung pharmacokinetics (Guo 2021 Table 3, lung / AUC0-72h/MIC column). ",
    "Guo 2021 equation (Materials and Methods, PKs and PDs Analyses): ",
    "E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N), where E is the SIGNED change in lung ",
    "log10 CFU relative to the untreated control (negative = reduction) and Ce is the PK/PD index. ",
    "NOTE THE INVERTED NAMING: Guo 2021 defines its Emax as the value for the untreated control ",
    "(-0.40) and its E0 as the maximal antibacterial effect (-6.62); this file maps them onto the ",
    "canonical e0 (effect at zero exposure) and emax (maximal drug effect) without changing any value. ",
    "Parameters: e0 = -0.40, emax = -6.62 log10 CFU, EC50 = 1245.04 h, N = 1.21 (R^2 = 0.9985). ",
    "The index is formed in model() as AUC_TULATHROMYCIN_LUNG / mic with the strain 13R guinea pig serum MIC of ",
    "0.03 ug/mL, the denominator Guo 2021 uses for both the serum and the lung index (the Table 5 ",
    "indices at the measured doses equal the Table 1 and Table 2 AUC0-168h divided by 0.03). ",
    "The Results text gives this EC50 as 1,227.11 h, which is the Table 3 AUC0-168h/MIC lung 2-log10 target copied into the sentence; the Table 3 value 1,245.04 is used. Neither EC50 reproduces the Table 3 targets for this fit: the printed targets (235.31, 570.23, 992.30, 1710.68 h) give E = -1.13, -2.14, -3.09 and -4.10 on the printed curve, so the targets were not computed from exactly these four printed parameters (see the vignette Errata). ",
    "There is NO PK component: Guo 2021 analysed serum and lung concentrations non-compartmentally ",
    "(WinNonlin 5.2) and published no structural PK model, so exposure enters as the covariate ",
    "AUC_TULATHROMYCIN_LUNG (lung-tissue AUC0-72h). Neither between-animal variability nor a residual error was reported, so there ",
    "are no etas and addSd is fixed at 0. Sibling models from the same paper: Guo_2021_tulathromycin_serum_auc72mic, Guo_2021_tulathromycin_serum_auc168mic, Guo_2021_tulathromycin_lung_auc168mic."
  )
  reference <- paste(
    "Guo L-L, Gao R-Y, Wang L-H, Lin S-J, Fang B-H, Zhao Y-D.",
    "In vivo Pharmacokinetic/Pharmacodynamic (PK/PD) Profiles of Tulathromycin in an",
    "Experimental Intraperitoneal Haemophilus parasuis Infection Model in Neutropenic Guinea Pigs.",
    "Frontiers in Veterinary Science. 2021;8:715887. doi:10.3389/fvets.2021.715887.",
    "PMID: 34869712. PMCID: PMC8632807.",
    "Model equation from Materials and Methods (PKs and PDs Analyses); parameter values from",
    "Table 3, lung / AUC0-72h/MIC column; serum MIC of strain 13R from Results (Susceptibility Testing).",
    sep = " "
  )
  vignette <- "Guo_2021_tulathromycin"

  units <- list(
    time = "h",
    dosing = "ug*h/g (tulathromycin lung-tissue AUC0-72h, supplied as a covariate)",
    concentration = "log10 CFU/lung (observation: signed change in lung H. parasuis load relative to the untreated control)"
  )

  depends <- c("AUC_TULATHROMYCIN_LUNG")

  covariateData <- list(
    AUC_TULATHROMYCIN_LUNG = list(
      description = "Tulathromycin lung area under the concentration-time curve from 0 to 72 h after a single intramuscular dose (AUC0-72h/MIC numerator)",
      units = "ug*h/g",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Guo 2021 drives its sigmoid Emax model with Ce = AUC0-72h/MIC, the lung AUC0-72h/MIC ratio ",
        "formed with the strain 13R serum MIC of 0.03 ug/mL. Guo 2021 Table 5 does not list measured AUC0-72h values: its AUC0-72h/MIC column lies exactly on a straight line in dose at every dose, measured or not (-181.44 + 461.80 h per mg/kg), so the index the paper fitted is that dose-proportional line. AUC0-72h itself is not printed; the vignette derives it from the supplementary concentrations. ",
        "Set to 0 for the untreated control so the sigmoid term vanishes and the prediction equals e0."
      ),
      source_name = "AUC0-72h/MIC (numerator of the PK/PD index AUC0-72h/MIC, Guo 2021 Table 3 and Table 5)"
    )
  )

  population <- list(
    species = "guinea pig (neutropenic, Haemophilus parasuis-infected)",
    n_subjects = 72L,
    n_studies = 1L,
    age_range = "three weeks old at purchase",
    weight_range = "240-250 g at purchase",
    sex_female_pct = NA_real_,
    disease_state = "Cyclophosphamide-induced neutropenia (100 mg/kg/day intraperitoneally for 3 days; leukocytes < 1000/mm^3) and intraperitoneal Haemophilus parasuis 13R infection (0.2 mL containing about 10^9 CFU, the ID95)",
    dose_range = "Single intramuscular dose of tulathromycin (Draxxin) 0 (saline), 1, 2, 4, 6, 8, 10, 15 or 20 mg/kg given 2 h after infection (PD cohort); 1, 10 or 20 mg/kg (PK cohort)",
    regions = "China (Qingdao Agricultural University)",
    organism = "Haemophilus parasuis serotype 13 strain 13R; tulathromycin MIC 0.03 ug/mL in guinea pig serum and 0.5 ug/mL in CAMHB",
    notes = paste0(
      "PD cohort: 8 animals per dose group in 9 groups (72 animals), lungs harvested 72 h after ",
      "dosing; untreated-control lung load 6.24 log10 CFU. PK cohort: 384 animals in 3 dose groups ",
      "with destructive sampling (8 animals at each of 16 times, 0.083-168 h), serum and lung assayed ",
      "by LC-MS/MS. Guo 2021 fitted the same sigmoid Emax structure separately to AUC0-72h/MIC and ",
      "AUC0-168h/MIC computed from serum and from lung PK, and reports all four parameter sets in ",
      "Table 3, so all four are packaged."
    )
  )

  ini({
    # Guo 2021 equation (Materials and Methods, PKs and PDs Analyses):
    #   E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N)
    # with Guo 2021 Emax the untreated-control value and E0 the maximal
    # antibacterial effect: E equals Emax at Ce = 0 and approaches E0 at
    # saturating exposure. The canonical roles used here are
    #   e0   <- Guo 2021 Emax (effect at zero exposure)
    #   emax <- Guo 2021 E0   (maximal drug effect)
    # and model() writes the identical E = e0 - (e0 - emax) * f.
    # e0 and emax are signed, so they stay on the natural scale.
    e0 <- -0.40
    label("Change in lung H. parasuis load versus untreated control at zero exposure (log10 CFU)") # Guo 2021 Table 3, lung / AUC0-72h/MIC, Emax = -0.40
    emax <- -6.62
    label("Maximal change in lung H. parasuis load versus untreated control; negative = reduction (log10 CFU)") # Guo 2021 Table 3, lung / AUC0-72h/MIC, E0 = -6.62
    lec50 <- log(1245.04)
    label("AUC0-72h/MIC index producing half the maximal effect EC50 (h)") # Guo 2021 Table 3, lung / AUC0-72h/MIC, EC50 = 1245.04
    lhill <- log(1.21)
    label("Hill coefficient N, steepness of the index-effect curve (unitless)") # Guo 2021 Table 3, lung / AUC0-72h/MIC, Slope (N) = 1.21

    # Measured property of the challenge strain, not an estimate. Guo 2021
    # divides both the serum and the lung AUC by the serum MIC: Table 5
    # AUC0-168h/MIC at 20 mg/kg is 2986.61 h (serum) and 14498.35 h (lung),
    # the Table 1 and Table 2 AUC0-168h (89.60 and 434.95) divided by 0.03.
    mic <- fixed(0.03)
    label("Tulathromycin MIC against H. parasuis 13R in guinea pig serum (ug/mL)") # Guo 2021 Results (Susceptibility Testing): MIC 0.03 ug/mL in serum

    # No residual SD is reported for the PK/PD fit.
    addSd <- fixed(0)
    label("Additive residual SD; 0; not reported in Guo 2021 (log10 CFU)") # Guo 2021 reports R^2 = 0.9985 only (Results, Tulathromycin PK/PD Profiles)
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC0-72h/MIC (h)
    ce <- AUC_TULATHROMYCIN_LUNG / mic

    # Guo 2021 sigmoid Emax equation in canonical roles. Cc is the signed
    # change in lung H. parasuis load relative to the untreated control,
    # 72 h after a single dose (log10 CFU; negative = reduction).
    Cc <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
