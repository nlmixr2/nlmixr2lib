Mallikaarjun_2020_delamanid_hfs_ph58 <- function() {
  description <- paste(
    "In vitro (hollow fiber system model of tuberculosis, HFS-TB;",
    "Mycobacterium tuberculosis H37Rv cultured at pH 5.8). Inhibitory",
    "sigmoid Emax exposure-response model of the day-7 delamanid bacterial",
    "burden of slowly replicating bacilli under acidic conditions, driven by",
    "the AUC0-24/MIC ratio (Mallikaarjun 2020 Table 2, 'pH 5.8 culture' row).",
    "The paper fitted the log10 CFU/mL reduction from the time-matched",
    "untreated control; the model adds back the day-7 control mean",
    "(7.89 log10 CFU/mL, Table S4) so it predicts the absolute burden.",
    "Algebraic model with no ODE and no time dependence: the hollow-fiber",
    "AUC0-24 on day 7 enters as a covariate and is divided by the H37Rv MIC",
    "(0.015 mg/L). The EC80 (AUC0-24/MIC 522) is a site-of-infection target;",
    "the paper divides it by a mouse lung-to-plasma ratio of 2.6 to obtain",
    "the plasma-equivalent target of 201. The Hill coefficient was reported",
    "as imprecise. No residual error was reported, so addSd is fixed at 0.",
    "Siblings: Mallikaarjun_2020_delamanid_hfs_logphase,",
    "Mallikaarjun_2020_delamanid_hfs_pk, Mallikaarjun_2020_delamanid_mouse",
    "and Mallikaarjun_2020_delamanid_eba."
  )
  reference <- paste(
    "Mallikaarjun S, Chapagain ML, Sasaki T, Hariguchi N, Deshpande D,",
    "Srivastava S, Berg A, Hirota K, Inoue Y, Matsumoto M, Hafkin J,",
    "Geiter L, Wang X, Gumbo T, Liu Y. Cumulative fraction of response for",
    "once- and twice-daily delamanid in patients with pulmonary",
    "multidrug-resistant tuberculosis. Antimicrob Agents Chemother.",
    "2020;65(1):e01207-20. doi:10.1128/AAC.01207-20.",
    "PMCID: PMC7927872. Equation 1 (Methods); parameters from Table 2;",
    "day-7 untreated-control burden from supplemental Table S4."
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
      notes = "Hollow-fiber AUC0-24 on day 7, derived from the one-compartment model of the central-compartment concentrations (Mallikaarjun_2020_delamanid_hfs_pk). The paper fitted against the OBSERVED AUC0-24/MIC for the pH 5.8 study (Figure 2B legend; plotted range about 150 to 5600), whereas Table S4 lists the targets, 80 to 5120 (targeted AUC0-24 1.22 to 78 mg*h/L). Divided by the model parameter mic (0.015 mg/L). This is a site-of-infection exposure, not a plasma AUC; the paper relates it to plasma by dividing the target by the mean mouse lung-to-plasma AUC ratio of 2.6. Set to 0 for untreated controls.",
      source_name = "AUC0-24 (Table S4) / AUC0-24/MIC (Table 2, Figure 2B) x MIC"
    )
  )

  population <- list(
    species = "in vitro (hollow fiber system model of tuberculosis, HFS-TB; Mycobacterium tuberculosis H37Rv, ATCC 27294)",
    n_subjects = 24L,
    n_studies = 1L,
    organism = "Mycobacterium tuberculosis H37Rv (ATCC 27294), nonreplicating, propagated at pH 5.8; delamanid MIC 0.015 mg/L",
    system = paste(
      "Polysulfone hollow-fiber cartridges (FiberCell Systems) inoculated with",
      "5 log10 CFU/mL acid-adapted H37Rv in the peripheral compartment, in",
      "Middlebrook 7H9 broth with 0.1% Tween 80 and 10% bovine serum albumin",
      "at pH 5.8. Delamanid was infused over 4 h once daily for 28 days into",
      "the central compartment, mimicking the human Cmax at 4 h and a 30 h",
      "half-life; peak targets used a Cmax/AUC0-24 ratio of 0.051. The burden",
      "at the start of treatment (day 1) was 5.98 log10 CFU/mL."
    ),
    disease_state = "in vitro model of slowly replicating tuberculosis bacilli in acidic (caseous-lesion-like) conditions",
    dose_range = "seven exposures targeting AUC0-24/MIC 80, 160, 320, 640, 1280, 2560 and 5120 (AUC0-24 1.22-78 mg*h/L; human-equivalent daily doses 140-8960 mg) plus untreated controls (Table S4)",
    notes = paste(
      "Day 7 was analysed because all regimens failed after day 7 through",
      "regrowth. Table S4 gives n = 3 for the mean day-7 burden of each",
      "regimen; n_subjects counts the 8 arms x 3. Analyses in S-ADAPT and",
      "ADAPT 5. The two highest exposures were added because acid-adapted",
      "bacilli were expected to need more drug."
    )
  )

  ini({
    # H37Rv MIC: a measured design constant, not estimated.
    mic <- fixed(0.015)
    label("Delamanid MIC of M. tuberculosis H37Rv (mg/L)") # Results (PDT for delamanid from HFS-TB): 'determined to be 0.015 mg/liter'

    # Day-7 untreated-control burden. The paper fitted the reduction from the
    # time-matched control, so it is a fixed design value.
    le0 <- fixed(log(7.89))
    label("Day-7 burden of the untreated control E0 (log10 CFU/mL)") # Table S4, 'Non-treated control', log10 CFU/mL at day 7 = 7.89 +/- 0.20

    lemax <- log(2.35)
    label("Maximal reduction in burden from the untreated control Emax (log10 CFU/mL)") # Table 2, HFS pH 5.8 culture, Emax = 2.35 (1.90-2.79)
    lhill <- log(1.5)
    label("Hill coefficient H (unitless)") # Table 2, HFS pH 5.8 culture, Hill coefficient = '1.5 (imprecise)'
    lec50 <- log(207)
    label("AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 2, HFS pH 5.8 culture, EC50 = 207 (87-361); EC80 = 207 x 4^(1/1.5) = 522 as printed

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
