Ronaghinia_2021_tylosin_faucmic <- function() {
  description <- paste(
    "In silico (mink PK/PD simulation; Staphylococcus delphini). Inhibitory sigmoid",
    "Imax PK/PD-index model for tylosin, driven by fAUC0-24/MIC: Ronaghinia 2021",
    "Eq. 8, E = E0 - Imax * Index^gamma / (Index50^gamma + Index^gamma), fitted in",
    "WinNonlin to 52 simulated datasets (13 single daily oral doses x 4 MICs of",
    "0.125-1 mg/L) from the coupled model Ronaghinia_2021_tylosin_mink_pkpd. E is",
    "the log10 of the 24 h area under the total-bacteria concentration-time curve",
    "(Log10AUCtotbact, log10 CFU*h/mL) for an initial load of 5 x 10^5 CFU/mL.",
    "Parameters are the means over the four MIC-specific fits (Table 3): E0 = 10.47,",
    "Imax = 4.15, Index50 = 48.95 h, gamma = 1.75 (R^2 = 0.9997). The paper selected",
    "this index over fT>MIC (AIC -57.8 vs -29.4). Exposure enters as the unbound",
    "serum AUC0-24 (AUC_TYLOSIN_UNBOUND) and the MIC (MIC), which the model divides. No",
    "variability or residual error was reported. Sibling: Ronaghinia_2021_tylosin_ftmic."
  )
  reference <- paste(
    "Ronaghinia AA, Birch JM, Frandsen HL, Toutain PL, Damborg P, Struve T. (2021).",
    "Evaluating a tylosin dosage regimen for treatment of Staphylococcus delphini",
    "infection in mink (Neovison vison): a pharmacokinetic-pharmacodynamic approach.",
    "Veterinary Research 52:34. doi:10.1186/s13567-021-00906-0. PMCID: PMC7913401.",
    "Model equation: Eq. 8. Parameter estimates: Table 3, fAUCpo,0-24h/MIC column.",
    "Targets: Table 4. Fitted curves: Figure 8 (top row).",
    sep = " "
  )
  vignette <- "Ronaghinia_2021_tylosin"

  units <- list(
    time = "h",
    dosing = "none (exposure enters as the AUC_TYLOSIN_UNBOUND and MIC covariates)",
    concentration = "log10 CFU*h/mL (log10_auc_cfu observation)"
  )

  depends <- c("AUC_TYLOSIN_UNBOUND", "MIC")

  covariateData <- list(
    AUC_TYLOSIN_UNBOUND = list(
      description = "Unbound (free) serum tylosin AUC over 0-24 h after a single daily oral dose, the numerator of the fAUC0-24/MIC index",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Ronaghinia 2021 took fAUCpo,0-24 from the mink PK model with a free fraction of 69%",
        "(Methods 'Prediction of the TYL PKPD index'). With the Table 2 typical values a 10 mg/kg",
        "oral dose gives a total AUC0-24 of about 1.20 mg*h/L and so about 0.83 mg*h/L unbound.",
        "Set to 0 for the drug-free control so the prediction reduces to E0.",
        sep = " "
      ),
      source_name = "fAUCpo,0-24 (Ronaghinia 2021 Methods, Eq. 8 and Table 3)"
    ),
    MIC = list(
      description = "Tylosin MIC of the simulated Staphylococcus delphini strain",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Denominator of the index. Ronaghinia 2021 used 0.125, 0.25, 0.5 and 1 mg/L (Figure 8 panels). Must be positive.",
      source_name = "MIC (Ronaghinia 2021 Figure 8 panels)"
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
    notes = "Table 3 reports the mean (SE) of four fits, one per MIC level. Bacteriostatic and bactericidal targets (no change and a one-log10 reduction of the initial load at 24 h) are 48.91 and 98.72 h (Table 4), i.e. 2.04 and 4.11 after dividing by 24 h."
  )

  paper_specific_compartments <- c("log10_auc_cfu")

  ini({
    le0 <- log(10.47)
    label("Log10 AUC0-24 of total bacteria at zero exposure E0 (log10 CFU*h/mL)") # Table 3: E0 mean = 10.47 (SE 0.02)
    limax <- log(4.15)
    label("Maximal reduction of the log10 AUC0-24 of total bacteria Imax (log10 CFU*h/mL)") # Table 3: Imax mean = 4.15 (SE 0.09)
    lec50 <- log(48.95)
    label("fAUC0-24/MIC producing half the maximal effect Index50 (h)") # Table 3: Index50 mean = 48.95 h (SE 1.66)
    lhill <- log(1.75)
    label("Sigmoidicity coefficient gamma (unitless)") # Table 3: Gamma mean = 1.75 (SE 0.08)

    addSd <- fixed(0)
    label("Additive residual SD on the log10 AUC of total bacteria (log10 CFU*h/mL)") # not reported; Table 3 gives AIC and R^2 only
  })

  model({
    e0 <- exp(le0)
    imax <- exp(limax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    pkpd_index <- AUC_TYLOSIN_UNBOUND / MIC

    # Eq. 8
    log10_auc_cfu <- e0 - imax * pkpd_index^hill / (ec50^hill + pkpd_index^hill)
    log10_auc_cfu ~ add(addSd)
  })
}
