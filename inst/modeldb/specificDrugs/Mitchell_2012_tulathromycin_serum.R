Mitchell_2012_danofloxacin_serum <- function() {
  description <- paste0(
    "In vitro (Mycoplasma mycoides subsp. mycoides Small Colony strain B237, adult bovine serum). ",
    "Static-concentration time-kill sigmoid Emax PK/PD-index model for the antimycoplasmal effect of ",
    "tulathromycin against MmmSC strain B237, the agent of contagious bovine pleuropneumonia, in adult bovine ",
    "serum. Mitchell 2012 equation 1: E = E0 + (Emax - E0) * Ce^N / (EC50^N + Ce^N), ",
    "where E is the signed change in log10 CFU/mL over 24 h (positive = net growth), E0 the change in the ",
    "drug-free control, Emax the change at saturating exposure and Ce the index AUC24h/MIC. Parameters ",
    "(Table 1, adult bovine serum, TUL): e0 = 0.88, emax = -2.63 log10 CFU/mL, EC50 = 239.99 h, N = 0.57; ",
    "MIC 0.06 ug/L = 0.00006 mg/L (adult bovine serum, 1e6 CFU/mL inoculum). There is NO PK component: exposure enters as the ",
    "covariate AUC_TULA (24 h times the static concentration), divided by mic. The output log_cfu ",
    "is the 24 h count, log10 of the 1e6 CFU/mL starting titre plus E. No variance components were ",
    "estimated; addSd is fixed at 0 for typical-value simulation. Sibling models from the same paper: ",
    "Mitchell_2012_danofloxacin_serum, Mitchell_2012_oxytetracycline_medium, ",
    "Mitchell_2012_oxytetracycline_serum, Mitchell_2012_danofloxacin_medium, Mitchell_2012_danofloxacin_serum."
  )
  reference <- paste(
    "Mitchell JD, McKellar QA, McKeever DJ. (2012).",
    "Pharmacodynamics of antimicrobials against Mycoplasma mycoides mycoides small colony,",
    "the causative agent of contagious bovine pleuropneumonia.",
    "PLoS One 7(8):e44158.",
    "doi:10.1371/journal.pone.0044158. PMCID: PMC3428318.",
    "Model equation: Materials and Methods, Pharmacodynamic analysis (equation 1).",
    "Parameter estimates: Table 1, Adult Bovine Serum, TUL.",
    sep = " "
  )
  vignette <- "Mitchell_2012_mycoplasma_antimicrobials"

  units <- list(
    time = "h",
    dosing = "mg*h/L (tulathromycin AUC over the 24 h incubation, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation: count after 24 h of incubation)"
  )

  depends <- c("AUC_TULA")

  covariateData <- list(
    AUC_TULA = list(
      description = "Tulathromycin exposure over the 24 h static-concentration incubation (AUC24h), the numerator of the AUC24h/MIC index",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Mitchell 2012 incubated MmmSC B237 for 24 h at fixed tulathromycin concentrations set as ",
        "multiples of the serum MIC, so AUC24h = 24 h * concentration. Set to 0 for drug-free ",
        "control records so the sigmoid vanishes and the 24 h change reduces to e0. To drive the model ",
        "from an in vivo exposure, supply the 24 h AUC in the matching matrix."
      ),
      source_name = "AUC (numerator of the 24 h AUC:MIC ratio Ce, Mitchell 2012 equation 1 and Table 1)"
    )
  )

  population <- list(
    species = "in vitro (Mycoplasma mycoides subsp. mycoides Small Colony, strain B237)",
    n_subjects = 1L,
    n_studies = 1L,
    organism = "MmmSC strain B237, a virulent field strain originally isolated in Kenya; tulathromycin MIC 0.06 ug/L (0.00006 mg/L) in adult bovine serum at 1e6 CFU/mL",
    system = "Static-concentration time-kill assay in adult bovine serum (99:1 serum:artificial medium for MIC; serum for time-kill): 2 mL cultures inoculated at 1e6 CFU/mL (MmmSC reached a maximum titre of only 1e7 CFU/mL in serum) with multiples of the MIC, incubated 24 h at 37 C, sampled at 0, 2, 4, 8 and 24 h; limit of detection 2 log10 CFU/mL. Each concentration tested on at least two occasions and the 24 h changes averaged before fitting a sigmoid Emax model in Phoenix WinNonlin 6.2",
    disease_state = "in vitro; agent of contagious bovine pleuropneumonia (cattle)",
    notes = paste0(
      "Mitchell 2012 fitted one sigmoid Emax model per drug (danofloxacin, oxytetracycline, ",
      "tulathromycin) and matrix (artificial medium, adult bovine serum) for strain B237 and tabulates ",
      "the six parameter sets in Table 1; all six are packaged. For strain Tan8 only the maximum effect ",
      "is reported, so no Tan8 model is packaged."
    )
  )

  ini({
    # Mitchell 2012 equation 1, E = E0 + (Emax - E0) * Ce^N / (EC50^N + Ce^N);
    # Emax is the effect at saturating exposure. e0 and emax are signed
    # log10 changes on the natural scale; EC50 and N are carried as logs.
    e0 <- 0.88
    label("Change in log10 CFU/mL over 24 h in the drug-free control E0 (log10 CFU/mL)") # Mitchell 2012 Table 1, Adult Bovine Serum, TUL, row E0 = 0.88
    emax <- -2.63
    label("Change in log10 CFU/mL over 24 h at saturating tulathromycin exposure Emax; negative = kill (log10 CFU/mL)") # Mitchell 2012 Table 1, Adult Bovine Serum, TUL, row Emax = -2.63
    lec50 <- log(239.99)
    label("Log AUC24h/MIC producing half the maximal effect EC50 (h)") # Mitchell 2012 Table 1, Adult Bovine Serum, TUL, row EC50 = 239.99
    lhill <- log(0.57)
    label("Log Hill coefficient N of the AUC24h/MIC-effect curve (unitless)") # Mitchell 2012 Table 1, Adult Bovine Serum, TUL, row N = 0.57

    mic <- fixed(0.00006)
    label("Tulathromycin MIC against MmmSC B237 in adult bovine serum (mg/L)") # Mitchell 2012 Results, Determination of MIC: MICs in adult bovine serum were 2.0 mg/L, 0.3 mg/L and 0.06 ug/L (= 0.00006 mg/L) for OTC, danofloxacin and tulathromycin

    log10_cfu0 <- fixed(6)
    label("log10 starting MmmSC titre in the adult bovine serum time-kill assay (log10 CFU/mL)") # Mitchell 2012 Methods, Time-kill studies: time-kill studies in adult bovine serum used initial titres of 10^6 cfu/mL in 2 mL

    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported in Mitchell 2012 (log10 CFU/mL)") # Mitchell 2012 reports no residual error for the sigmoid fits
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index: 24 h AUC divided by the MIC (h).
    ce <- AUC_TULA / mic

    # Mitchell 2012 equation 1: signed 24 h change in log10 CFU/mL; e0 at
    # zero exposure, approaching emax at saturating exposure.
    eff_log10 <- e0 + (emax - e0) * ce^hill / (ec50^hill + ce^hill)

    # Count after the 24 h incubation (time-invariant: the model describes
    # the 24 h endpoint only, and applies no limit-of-detection floor).
    log_cfu <- log10_cfu0 + eff_log10
    log_cfu ~ add(addSd)
  })
}
