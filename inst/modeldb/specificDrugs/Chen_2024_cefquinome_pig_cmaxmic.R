Chen_2024_cefquinome_pig_cmaxmic <- function() {
  description <- paste0(
    "Preclinical (pig, crossbred Landrace x Large White x Duroc). Inhibitory sigmoid Emax PK/PD-index ",
    "model for the antibacterial effect of intramuscular cefquinome against Actinobacillus ",
    "pleuropneumoniae CVCC259 in an intratracheal porcine lung infection model, driven by fCmax/MIC: ",
    "the peak FREE (unbound) lung interstitial-fluid cefquinome concentration, measured by lung ",
    "microdialysis, divided by the MIC of 0.008 ug/mL. Chen 2024 fitted this index as a comparator ",
    "(R^2 = 0.72, the weakest of its three indices; the selected %fT>MIC fit is ",
    "Chen_2024_cefquinome_pig_tmic) and printed no parameter values for it; the fitted curve is ",
    "drawn in Figure 5B. emax, EC50 and N were DIGITISED BY THE MAINTAINERS from that curve, with ",
    "e0 held at the control-group change of 2.28 log10 CFU/g that Chen 2024 Table 2 reports (the ",
    "drawn curve runs into the y-axis line near x = 0, so its own intercept cannot be read). ",
    "CAUTION: the drawn curve fixes the SHAPE over the plotted range (fCmax/MIC 0-800) but not the ",
    "individual parameters. With N near 0.2 it is still falling at the right edge, so emax ",
    "(-7.98) is an extrapolation far below every observed effect (lowest about -4.1 log10 CFU/g) ",
    "and trades off against EC50 and N; use the model only within the plotted index range. ",
    "Equation 3 of Chen 2024 is E = Emax - (Emax - E0) * Ce^N / (Ce^N + EC50^N), with the paper's ",
    "Emax being the untreated-control change and its E0 the maximal drug effect (inverted relative ",
    "to the usual convention); this file uses the canonical e0 (zero exposure) and emax (maximal ",
    "effect). E is the change in lung A. pleuropneumoniae count (log10 CFU/g) over the 24 h after ",
    "the first dose relative to the start-of-treatment burden (mean 6.57 log10 CFU/g). ",
    "There is NO PK component; exposure enters as the covariate CMAXMIC_CEFQ. No variability or ",
    "residual error was reported, so there are no etas and addSd is FIXED at 0. Sibling models: ",
    "Chen_2024_cefquinome_pig_tmic and Chen_2024_cefquinome_pig_aucmic."
  )
  reference <- paste(
    "Chen Y, Li M, Su D, Xiong S, Feng Y, Deng Q, Ding H. (2024).",
    "Lung microdialysis and in vivo PK/PD integration of cefquinome against Actinobacillus",
    "pleuropneumoniae in a porcine experimental lung infection model.",
    "Frontiers in Veterinary Science 11:1390336. doi:10.3389/fvets.2024.1390336.",
    "PMID: 38596468. PMCID: PMC11002211.",
    "Model equation: Materials and methods, 'Data analysis', equation 3.",
    "Parameters digitised from Figure 5B; e0 from Table 2.",
    sep = " "
  )
  vignette <- "Chen_2024_cefquinome_pig"

  units <- list(
    time = "h",
    dosing = "unitless (cefquinome fCmax/MIC index, supplied as a covariate)",
    concentration = "log10 CFU/g (observation: change in lung bacterial count over 24 h)"
  )

  covariateData <- list(
    CMAXMIC_CEFQ = list(
      description = "Cefquinome PK/PD index: the peak free lung interstitial-fluid cefquinome concentration (lung microdialysis dialysate) divided by the MIC of 0.008 ug/mL",
      units = "(unitless)",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Chen 2024 computed the index non-compartmentally from the lung dialysate concentrations ",
        "of the single-dose PK study (Figure 3, Table 1) combined with the A. pleuropneumoniae ",
        "CVCC259 MIC of 0.008 ug/mL, for each of the ten dose-fractionation regimens. The ",
        "regimens span about 28-740 in Figure 5B. Set to 0 for an untreated record, which ",
        "returns e0."
      ),
      source_name = "fCmax/MIC (Chen 2024 Data analysis; Figure 5B x-axis)"
    )
  )

  population <- list(
    species = "pig (crossbred Landrace x Large White x Duroc), infected with Actinobacillus pleuropneumoniae",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "6 weeks",
    weight_range = "13.5-15.0 kg",
    organism = "Actinobacillus pleuropneumoniae standard strain CVCC259; cefquinome MIC 0.008 ug/mL",
    disease_state = "experimentally induced Actinobacillus pleuropneumoniae pneumonia (porcine pleuropneumonia)",
    dose_range = "Intramuscular cefquinome, total daily doses of 0.25, 0.5, 1, 2 and 4 mg/kg given once or as two equal doses 12 h apart, 3 pigs per regimen",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = "Same pigs and data as Chen_2024_cefquinome_pig_tmic; see that file's population for the full description."
  )

  ini({
    # Canonical roles (see Chen_2024_cefquinome_pig_tmic): e0 is Chen
    # 2024's 'Emax' (control-group change), emax is its 'E0'.
    e0 <- 2.28
    label("Change in lung A. pleuropneumoniae count over 24 h at zero exposure (log10 CFU/g)") # Chen 2024 Table 2, 'Emax (delta Log10 CFU/g)' = 2.28, the untreated-control change; the same control pigs sit at x = 0 in all three Figure 5 panels, whose drawn curves leave the y-axis line too steeply for their intercept to be read
    emax <- -7.979
    label("Maximal change in lung A. pleuropneumoniae count over 24 h; negative = reduction (log10 CFU/g)") # digitised by the maintainers from the fitted curve of Chen 2024 Figure 5B (rms 0.37 px), e0 held at 2.28; an extrapolation beyond the plotted range
    lec50 <- log(212.6)
    label("Log fCmax/MIC producing 50% of the maximal antibacterial effect EC50 (unitless)") # digitised by the maintainers from the fitted curve of Chen 2024 Figure 5B
    lhill <- log(0.2143)
    label("Log Hill coefficient N of the fCmax/MIC-effect curve (unitless)") # digitised by the maintainers from the fitted curve of Chen 2024 Figure 5B

    # Chen 2024 reports R^2 = 0.72 only, with no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change in log10 CFU/g; not reported in Chen 2024 (log10 CFU/g)") # not reported; Chen 2024 gives R^2 = 0.72 only
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    ce <- CMAXMIC_CEFQ

    # Chen 2024 equation 3 with canonical parameter roles; Cc is the
    # signed 24 h change in lung log10 CFU/g (negative = reduction).
    Cc <- e0 - (e0 - emax) * ce^hill / (ce^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
