Mallikaarjun_2020_delamanid_hfs_logphase <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of tuberculosis, HFS-TB;",
    "Mycobacterium tuberculosis H37Rv in log-phase growth). Inhibitory",
    "sigmoid Emax exposure-response model of the day-7 delamanid bacterial",
    "burden driven by the AUC0-24/MIC ratio (Mallikaarjun 2020 Table 2,",
    "'Log-phase growth' row). The paper fitted the log10 CFU/mL reduction",
    "from the time-matched untreated control; the model adds back the day-7",
    "control mean (6.64 log10 CFU/mL, Table S3) so it predicts the absolute",
    "burden. Algebraic model with no ODE and no time dependence: the",
    "hollow-fiber AUC0-24 on day 7 enters as a covariate and is divided by",
    "the H37Rv MIC (0.015 mg/L). The EC80 (AUC0-24/MIC 506) is a",
    "site-of-infection target; the paper divides it by a mouse lung-to-plasma",
    "ratio of 2.6 to obtain the plasma-equivalent target of 195. No residual",
    "error was reported, so addSd is fixed at 0. Siblings: the pH 5.8 fit",
    "Mallikaarjun_2020_delamanid_hfs_ph58, the hollow-fiber PK model",
    "Mallikaarjun_2020_delamanid_hfs_pk, the mouse fit",
    "Mallikaarjun_2020_delamanid_mouse and the human early bactericidal",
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
    "day-7 untreated-control burden from supplemental Table S3."
  )
  vignette <- "Mallikaarjun_2020_delamanid"
  units <- list(
    time = "day (day-7 readout; the model has no time dependence)",
    dosing = "mg*h/L (delamanid hollow-fiber AUC0-24, supplied as a covariate)",
    concentration = "log10 CFU/mL (log_cfu)"
  )

  depends <- c("AUC_DELAMANID")

  covariateData <- list(
    AUC_DELAMANID = list(
      description = "Delamanid area under the concentration-time curve over 24 h (AUC0-24) in the hollow-fiber central compartment, numerator of the AUC0-24/MIC PK/PD index",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Hollow-fiber AUC0-24 on day 7, derived from the one-compartment model of the central-compartment concentrations (Mallikaarjun_2020_delamanid_hfs_pk). The paper fitted against the TARGETED AUC0-24/MIC for log-phase growth (Figure 2A legend), 5 to 1280 (targeted AUC0-24 0.076 to 19.5 mg*h/L, Table S3). Divided by the model parameter mic (0.015 mg/L). This is a site-of-infection exposure, not a plasma AUC; the paper relates it to plasma by dividing the target by the mean mouse lung-to-plasma AUC ratio of 2.6. Set to 0 for untreated controls.",
      source_name = "AUC0-24 (Table S3) / AUC0-24/MIC (Table 2, Figure 2A) x MIC"
    )
  )

  population <- list(
    species = "in vitro (hollow fiber system model of tuberculosis, HFS-TB; Mycobacterium tuberculosis H37Rv, ATCC 27294)",
    n_subjects = 30L,
    n_studies = 1L,
    organism = "Mycobacterium tuberculosis H37Rv (ATCC 27294) in log-phase growth; delamanid MIC 0.015 mg/L",
    system = paste(
      "Polysulfone hollow-fiber cartridges (FiberCell Systems) with 20 mL of",
      "6 log10 CFU/mL log-phase culture in the peripheral compartment, in",
      "Middlebrook 7H9 broth with 10% OADC, 0.1% Tween 80 and 10% bovine serum",
      "albumin. Delamanid was infused over 4 h once daily for 28 days into the",
      "central compartment, mimicking the human Cmax at 4 h and a 30 h",
      "half-life; peak targets used a Cmax/AUC0-24 ratio of 0.051 seen at",
      "steady state in patients. The peripheral compartment was cultured on",
      "days 3, 7, 10, 14, 21 and 28; the burden at the start of treatment",
      "(day 1) was 6.15 log10 CFU/mL."
    ),
    disease_state = "in vitro model of pulmonary tuberculosis (log-phase-growth bacilli)",
    dose_range = "nine exposures targeting AUC0-24/MIC 5, 10, 20, 40, 80, 160, 320, 640 and 1280 (AUC0-24 0.076-19.5 mg*h/L; human-equivalent daily doses 8.736-2240 mg) plus untreated controls (Table S3)",
    notes = paste(
      "Day 7 was analysed because all regimens failed after day 7 through",
      "regrowth, attributed to resistance emerging under monotherapy. Table S3",
      "gives n = 3 for the mean day-7 burden of each regimen; n_subjects counts",
      "the 10 arms x 3. Analyses in S-ADAPT and ADAPT 5. The Hill coefficient",
      "was estimated (1.86, 95% CI 1.16-3.16)."
    )
  )

  ini({
    # H37Rv MIC: a measured design constant, not estimated.
    mic <- fixed(0.015)
    label("Delamanid MIC of M. tuberculosis H37Rv (mg/L)") # Results (PDT for delamanid from HFS-TB): 'determined to be 0.015 mg/liter'

    # Day-7 untreated-control burden. The paper fitted the reduction from the
    # time-matched control, so it is a fixed design value.
    le0 <- fixed(log(6.64))
    label("Day-7 burden of the untreated control E0 (log10 CFU/mL)") # Table S3, regimen 1 (Control), log10 CFU/mL at day 7 = 6.64 +/- 0.16

    lemax <- log(1.49)
    label("Maximal reduction in burden from the untreated control Emax (log10 CFU/mL)") # Table 2, HFS log-phase growth, Emax = 1.49 (1.26-1.82)
    lhill <- log(1.86)
    label("Hill coefficient H (unitless)") # Table 2, HFS log-phase growth, Hill coefficient = 1.86 (1.16-3.16)
    lec50 <- log(240)
    label("AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 2, HFS log-phase growth, EC50 = 240 (171-369); EC80 = 240 x 4^(1/1.86) = 506 as printed

    addSd <- fixed(0)
    label("Additive residual SD; not reported (log10 CFU/mL)") # Table 2 reports estimates and 95% CIs only
  })

  model({
    e0 <- exp(le0)
    emax <- exp(lemax)
    hill <- exp(lhill)
    ec50 <- exp(lec50)

    # PK/PD index AUC0-24/MIC (h).
    aucmic <- AUC_DELAMANID / mic

    # Equation 1 applied to the day-7 reduction from the untreated control.
    log_cfu <- e0 - emax * aucmic^hill / (ec50^hill + aucmic^hill)
    log_cfu ~ add(addSd)
  })
}
