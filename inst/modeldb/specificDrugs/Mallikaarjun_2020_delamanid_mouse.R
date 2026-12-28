Mallikaarjun_2020_delamanid_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, SLC:ICR, chronic Mycobacterium tuberculosis Kurono",
    "lung infection). Inhibitory sigmoid Emax exposure-response model of",
    "delamanid lung bacterial burden after 4 weeks of oral treatment, driven",
    "by the plasma AUC0-24/MIC ratio (Mallikaarjun 2020 Table 2, mouse row;",
    "Hill coefficient fixed at 1). The paper fitted the log10 CFU/lung",
    "reduction from the untreated-control mean; the model adds back that mean",
    "(7.132 log10 CFU/lung, Table 1) so it predicts the absolute burden.",
    "Algebraic model with no ODE and no time dependence: the average daily",
    "plasma AUC0-24 of the fourth treatment week enters as a covariate and",
    "is divided by the Kurono-strain MIC (0.012 mg/L). The EC80 (AUC0-24/MIC",
    "252) is the paper's mouse pharmacodynamic target. No residual error was",
    "reported, so addSd is fixed at 0. Siblings: the hollow-fiber fits",
    "Mallikaarjun_2020_delamanid_hfs_logphase and",
    "Mallikaarjun_2020_delamanid_hfs_ph58, the hollow-fiber PK model",
    "Mallikaarjun_2020_delamanid_hfs_pk and the human early bactericidal",
    "activity fit Mallikaarjun_2020_delamanid_eba."
  )
  reference <- paste(
    "Mallikaarjun S, Chapagain ML, Sasaki T, Hariguchi N, Deshpande D,",
    "Srivastava S, Berg A, Hirota K, Inoue Y, Matsumoto M, Hafkin J,",
    "Geiter L, Wang X, Gumbo T, Liu Y. Cumulative fraction of response for",
    "once- and twice-daily delamanid in patients with pulmonary",
    "multidrug-resistant tuberculosis. Antimicrob Agents Chemother.",
    "2020;65(1):e01207-20. doi:10.1128/AAC.01207-20.",
    "PMCID: PMC7927872. Equation 1 (Methods); parameters from Table 2;",
    "untreated-control burden and regimen exposures from Table 1."
  )
  vignette <- "Mallikaarjun_2020_delamanid"
  units <- list(
    time = "day (end of the 28-day treatment; the model has no time dependence)",
    dosing = "mg*h/L (delamanid plasma AUC0-24, supplied as a covariate)",
    concentration = "log10 CFU/lung (log_cfu)"
  )

  depends <- c("AUC_DELAMANID")

  covariateData <- list(
    AUC_DELAMANID = list(
      description = "Delamanid plasma area under the concentration-time curve over 24 h (AUC0-24), numerator of the AUC0-24/MIC PK/PD index",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Mouse plasma AUC0-24 averaged over the fourth (last) treatment week: the weekly AUC504-672 divided by 7, simulated by nonparametric superposition of single-dose plasma data in uninfected mice (Mallikaarjun 2020 Table 1, column 'AUC 0-24 h', 0.579 to 13.896 mg*h/L across the eight regimens). Divided by the model parameter mic (0.012 mg/L) to form AUC0-24/MIC. Set to 0 for untreated controls.",
      source_name = "AUC0-24 (Table 1) / AUC0-24/MIC (Table 2, Figure 1) x MIC"
    )
  )

  population <- list(
    species = "mouse (SLC:ICR)",
    n_subjects = 39L,
    n_studies = 1L,
    organism = "Mycobacterium tuberculosis Kurono (ATCC 35812); delamanid MIC 0.012 mg/L",
    disease_state = paste(
      "Chronic pulmonary tuberculosis: tail-vein infection with 1.2 x 10^3 CFU",
      "per mouse; treatment started 4 weeks after infection (mean burden",
      "5.964 log10 CFU/lung at the start of treatment) and lasted 28 days; lungs",
      "were cultured at the end of treatment"
    ),
    dose_range = paste(
      "Oral gavage for 28 days: 10 mg/kg once daily, 2.5 mg/kg twice daily,",
      "10 mg/kg three times weekly, 2.5 mg/kg once daily, 2.5 mg/kg three",
      "times weekly, 10 mg/kg once weekly, 0.625 mg/kg once daily and",
      "2.5 mg/kg once weekly, plus untreated controls"
    ),
    regions = "Japan (Otsuka Pharmaceutical)",
    notes = paste(
      "Five mice per regimen (four in the 2.5 mg/kg three-times-weekly group)",
      "and five untreated controls; n_subjects counts the 39 treated mice",
      "plotted in Figure 1. Exposures were simulated, not measured, in the",
      "infected mice: single-dose plasma PK at 0.625, 2.5 and 10 mg/kg in",
      "uninfected mice (Table S1) was superposed in Phoenix WinNonlin 6.3. The",
      "Emax fit was done in SAS 9.3. AUC0-24/MIC was selected as the PK/PD index",
      "(corrected AIC 2.55, r^2 0.99, versus 21.03 for %T>MIC and 22.07 for",
      "Cmax/MIC); only the AUC0-24/MIC fit has printed parameters."
    )
  )

  ini({
    # Kurono-strain MIC: a measured design constant, not estimated.
    mic <- fixed(0.012)
    label("Delamanid MIC of M. tuberculosis Kurono (mg/L)") # Methods (PK/PD index and PDT assessments in mice) and Table 1 footnote: 'The MIC was 0.012 mg/liter'

    # Untreated-control burden at the end of the 4-week treatment period. The
    # paper fitted the reduction from this mean, so it is a fixed design value.
    le0 <- fixed(log(7.132))
    label("Lung burden of untreated controls at the end of treatment E0; per lung (log10 CFU)") # Table 1, row 'No treatment', 'Avg value' = 7.132 (5.763-8.501)

    lemax <- log(2.96)
    label("Maximal reduction in lung burden from untreated controls Emax; per lung (log10 CFU)") # Table 2, Mouse, Emax = 2.96 (2.63-3.28)
    lhill <- fixed(log(1))
    label("Hill coefficient H (unitless)") # Table 2, Mouse, Hill coefficient = '1 (fixed) (NE)'
    lec50 <- log(63)
    label("AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 2, Mouse, EC50 = 63 (40-99); EC80 = 63 x 4 = 252 as printed

    addSd <- fixed(0)
    label("Additive residual SD; not reported; per lung (log10 CFU)") # Results report r^2 = 0.99 and corrected AIC only
  })

  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    hill <- exp(lhill)
    ec50 <- exp(lec50)

    # PK/PD index AUC0-24/MIC (h).
    aucmic <- AUC_DELAMANID / mic

    # Equation 1: the log10 CFU/lung reduction is an inhibitory sigmoid Emax
    # function of AUC0-24/MIC; subtracting it from the untreated-control mean
    # gives the absolute burden.
    log_cfu <- e0 - emax * aucmic^hill / (ec50^hill + aucmic^hill)
    log_cfu ~ add(addSd)
  })
}
