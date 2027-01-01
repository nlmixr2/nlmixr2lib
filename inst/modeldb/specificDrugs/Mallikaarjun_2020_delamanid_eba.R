Mallikaarjun_2020_delamanid_eba <- function() {
  description <- paste(
    "Inhibitory sigmoid Emax exposure-response model of the early",
    "bactericidal activity (EBA) of delamanid monotherapy in adults with",
    "drug-susceptible pulmonary tuberculosis (Mallikaarjun 2020 Table 2,",
    "'Human EBA' row; NONMEM 7.3 on trials 242-06-101 and 242-05-102). The",
    "sputum log10 CFU/mL reduction from baseline is an inhibitory sigmoid",
    "function of the individual plasma AUC0-24/MIC (AUC0-24 on day 14 of",
    "trial 101 or day 7 of trial 102, divided by the baseline-isolate MIC),",
    "with a random effect on the maximum reduction (Imax). The model",
    "subtracts the reduction from the subject's baseline sputum burden so it",
    "predicts the absolute end-of-treatment log10 CFU/mL. Algebraic model",
    "with no ODE: AUC_DELAMANID, MIC and SPUTUM_BL_LOG10CFU enter as",
    "covariates. The EC80 (AUC0-24/MIC 171) is the paper's human",
    "pharmacodynamic target. The paper reports neither the Imax variance nor",
    "a residual error, so etalemax and addSd are fixed at 0. Siblings:",
    "Mallikaarjun_2020_delamanid_mouse,",
    "Mallikaarjun_2020_delamanid_hfs_logphase,",
    "Mallikaarjun_2020_delamanid_hfs_ph58 and",
    "Mallikaarjun_2020_delamanid_hfs_pk."
  )
  reference <- paste(
    "Mallikaarjun S, Chapagain ML, Sasaki T, Hariguchi N, Deshpande D,",
    "Srivastava S, Berg A, Hirota K, Inoue Y, Matsumoto M, Hafkin J,",
    "Geiter L, Wang X, Gumbo T, Liu Y. Cumulative fraction of response for",
    "once- and twice-daily delamanid in patients with pulmonary",
    "multidrug-resistant tuberculosis. Antimicrob Agents Chemother.",
    "2020;65(1):e01207-20. doi:10.1128/AAC.01207-20.",
    "PMCID: PMC7927872. Equation 1 (Methods); parameters from Table 2;",
    "data summaries in supplemental Tables S5-S7; goodness of fit in",
    "Figures S4 and S5."
  )
  vignette <- "Mallikaarjun_2020_delamanid"
  units <- list(
    time = "day (end of the 7- or 14-day EBA period; the model has no time dependence)",
    dosing = "mg*h/L (delamanid plasma AUC0-24, supplied as a covariate)",
    concentration = "log10 CFU/mL sputum (log_cfu)"
  )

  depends <- c("AUC_DELAMANID", "MIC", "SPUTUM_BL_LOG10CFU")

  covariateData <- list(
    AUC_DELAMANID = list(
      description = "Delamanid plasma area under the concentration-time curve over 24 h (AUC0-24), numerator of the AUC0-24/MIC PK/PD index",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Individual plasma AUC0-24 by the linear trapezoidal rule over the last dosing interval: day 14 in trial 101 (100-400 mg once daily) and day 7 in trial 102 (400 mg once daily). Group means 2.10-5.15 mg*h/L, individual range 0.564-9.06 mg*h/L (Table S7). Divided by MIC to form AUC0-24/MIC (range 44-1511).",
      source_name = "AUC0-24h (Tables S6 and S7)"
    ),
    MIC = list(
      description = "Delamanid MIC against the subject's baseline Mycobacterium tuberculosis isolate",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Agar proportion method on the baseline isolate; 0.006-0.05 mg/L in the EBA trials (Tables S6 and S7). Must be positive.",
      source_name = "MIC (Tables S6 and S7)"
    ),
    SPUTUM_BL_LOG10CFU = list(
      description = "Baseline (pre-treatment) sputum Mycobacterium tuberculosis burden",
      units = "log10 CFU/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Overnight sputum collection before the first dose; group means 6.72-7.06 log10 CFU/mL, range 5.48-8.19 (Table S7). The paper modelled the reduction from this value; it enters the model only to convert the predicted reduction into an absolute burden.",
      source_name = "Baseline log10CFU (Tables S6 and S7)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 53L,
    n_studies = 2L,
    disease_state = "smear-positive, drug-susceptible pulmonary tuberculosis (early bactericidal activity trials)",
    dose_range = "delamanid monotherapy 100, 200, 300 or 400 mg once daily for 14 days (trial 242-06-101, NCT00401271; n = 11, 10, 9, 11) and 400 mg once daily for 7 days (trial 242-05-102; n = 12)",
    notes = paste(
      "Bactericidal activity is the reduction in sputum log10 CFU/mL from",
      "baseline to the lowest value over the treatment period (trial 101,",
      "day 14) or to day 7 (trial 102); individual reductions ranged from",
      "-0.643 to 3.77 log10 CFU/mL (Table S7). An inhibitory sigmoid Emax",
      "model with a random effect on Imax gave the best fit (Figure 3; goodness",
      "of fit Figure S4, visual predictive check Figure S5)."
    )
  )

  ini({
    lemax <- log(0.626)
    label("Maximal reduction in sputum burden from baseline Imax (log10 CFU/mL)") # Table 2, Human EBA, Emax = 0.626 (0.448-0.835)
    lhill <- log(4.39)
    label("Hill coefficient H (unitless)") # Table 2, Human EBA, Hill coefficient = 4.39 (1.30-8.14)
    lec50 <- log(125)
    label("AUC0-24/MIC at half-maximal effect EC50 (h)") # Table 2, Human EBA, EC50 = 125 (57.9-213); EC80 = 125 x 4^(1/4.39) = 171 as printed

    # Results: 'random effect on maximum inhibition (Imax)'; the variance is not reported
    etalemax ~ fixed(0)

    addSd <- fixed(0)
    label("Additive residual SD; not reported (log10 CFU/mL)") # Table 2 and Figures S4-S5 give no residual error estimate
  })

  model({
    emax <- exp(lemax + etalemax)
    hill <- exp(lhill)
    ec50 <- exp(lec50)

    # PK/PD index: individual plasma AUC0-24 divided by the baseline-isolate MIC (h).
    aucmic <- AUC_DELAMANID / MIC

    # Equation 1: sputum log10 CFU/mL reduction from baseline.
    cfu_reduction <- emax * aucmic^hill / (ec50^hill + aucmic^hill)
    log_cfu <- SPUTUM_BL_LOG10CFU - cfu_reduction
    log_cfu ~ add(addSd)
  })
}
