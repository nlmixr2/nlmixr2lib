Ronaghinia_2021_tylosin_ftmic <- function() {
  description <- paste(
    "In silico (mink PK/PD simulation; Staphylococcus delphini). Inhibitory sigmoid",
    "Imax PK/PD-index model for tylosin, driven by fT>MIC (the time in a 24 h",
    "interval that the free serum concentration exceeds the MIC): Ronaghinia 2021",
    "Eq. 8, E = E0 - Imax * Index^gamma / (Index50^gamma + Index^gamma), fitted to",
    "the same 52 simulated datasets as Ronaghinia_2021_tylosin_faucmic. E is the",
    "log10 of the 24 h area under the total-bacteria concentration-time curve",
    "(log10 CFU*h/mL). Parameters are the means over the four MIC-specific fits",
    "(Table 3): E0 = 10.43, Imax = 5.05, Index50 = 12.06 h, gamma = 3.50",
    "(R^2 = 0.997). Table 3 fits the index in hours; the covariate FTMIC_TYLOSIN is",
    "the percentage of the 24 h interval and the model converts it to hours. This",
    "index fitted worse than fAUC/MIC (AIC -29.4 vs -57.8). No variability or",
    "residual error was reported."
  )
  reference <- paste(
    "Ronaghinia AA, Birch JM, Frandsen HL, Toutain PL, Damborg P, Struve T. (2021).",
    "Evaluating a tylosin dosage regimen for treatment of Staphylococcus delphini",
    "infection in mink (Neovison vison): a pharmacokinetic-pharmacodynamic approach.",
    "Veterinary Research 52:34. doi:10.1186/s13567-021-00906-0. PMCID: PMC7913401.",
    "Model equation: Eq. 8. Parameter estimates: Table 3, fT>MIC (h) column.",
    "Targets: Table 4. Fitted curves: Figure 8 (bottom row).",
    sep = " "
  )
  vignette <- "Ronaghinia_2021_tylosin"

  units <- list(
    time = "h",
    dosing = "none (exposure enters as the FTMIC_TYLOSIN covariate)",
    concentration = "log10 CFU*h/mL (log10_auc_cfu observation)"
  )

  depends <- c("FTMIC_TYLOSIN")

  covariateData <- list(
    FTMIC_TYLOSIN = list(
      description = "Percentage of a 24 h interval during which the free serum tylosin concentration exceeds the MIC of the Staphylococcus delphini strain (fT>MIC)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Ronaghinia 2021 computed fT(%)>MIC non-compartmentally in Phoenix from the simulated free",
        "serum profiles but fitted Eq. 8 with the index in hours (Table 3 'fT>MIC (h)', Index50 =",
        "12.06 h, which the Results call 50% of 24 h). The model uses FTMIC_TYLOSIN / 100 * 24.",
        "Carried whole rather than as an exposure and a MIC because time above MIC depends on the",
        "whole profile. Set to 0 for the drug-free control.",
        sep = " "
      ),
      source_name = "fT(%) > MIC (Ronaghinia 2021 Methods 'Prediction of the TYL PKPD index', Table 3, Table 4)"
    )
  )

  population <- list(
    species = "in silico (mink PK with in vitro Staphylococcus delphini PD)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Staphylococcus delphini; simulated MICs 0.125, 0.25, 0.5 and 1 mg/L",
    disease_state = "not applicable (simulation)",
    dose_range = "drug-free control and 12 single daily oral doses in twofold steps",
    regions = "Denmark",
    notes = "Table 3 reports the mean (SE) of four fits, one per MIC level. Table 4 targets: 10.30 h (bacteriostatic) and 13.20 h, 55% (bactericidal)."
  )

  paper_specific_compartments <- c("log10_auc_cfu")

  ini({
    le0 <- log(10.43)
    label("Log10 AUC0-24 of total bacteria at zero exposure E0 (log10 CFU*h/mL)") # Table 3: E0 mean = 10.43 (SE 0.01)
    limax <- log(5.05)
    label("Maximal reduction of the log10 AUC0-24 of total bacteria Imax (log10 CFU*h/mL)") # Table 3: Imax mean = 5.05 (SE 0.15)
    lec50 <- log(12.06)
    label("fT>MIC producing half the maximal effect Index50 (h)") # Table 3: Index50 mean = 12.06 h (SE 0.15)
    lhill <- log(3.50)
    label("Sigmoidicity coefficient gamma (unitless)") # Table 3: Gamma mean = 3.50 (SE 0.14)

    addSd <- fixed(0)
    label("Additive residual SD on the log10 AUC of total bacteria (log10 CFU*h/mL)") # not reported; Table 3 gives AIC and R^2 only
  })

  model({
    e0 <- exp(le0)
    imax <- exp(limax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Percentage of the 24 h interval -> hours, the scale of Table 3
    pkpd_index <- FTMIC_TYLOSIN / 100 * 24

    # Eq. 8
    log10_auc_cfu <- e0 - imax * pkpd_index^hill / (ec50^hill + pkpd_index^hill)
    log10_auc_cfu ~ add(addSd)
  })
}
