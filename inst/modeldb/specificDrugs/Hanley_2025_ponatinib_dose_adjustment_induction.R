Hanley_2025_ponatinib_dose_adjustment_induction <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-tolerability model for the time to ",
    "first adverse-event-related ponatinib dose reduction or interruption ",
    "from Day 1 of Cycle 1 to the end of induction (Cycles 1-3, 84 days) ",
    "in adults with newly diagnosed Philadelphia chromosome-positive acute ",
    "lymphoblastic leukemia (Ph+ ALL) treated with ponatinib 30 mg once ",
    "daily plus reduced-intensity chemotherapy in the Phase 3 PhALLCON ",
    "study (Hanley 2025, NCT03589326, n = 164). The model returns the ",
    "RELATIVE hazard exp(log(0.992) * CAV), where CAV is the individual ",
    "ponatinib normalized cumulative exposure (NCE, ng/mL) from time 0 to ",
    "the last nonzero ponatinib dose before the event (or end of dosing ",
    "if censored), entering LINEARLY and UNCENTRED. The relationship is ",
    "NOT statistically significant (HR 0.992 per 1 ng/mL, 95% CI ",
    "0.975-1.01, p = 0.321), so no covariate analysis was performed; the ",
    "model is packaged so this null result is reproducible. NO BASELINE ",
    "HAZARD IS ENCODED: a Cox regression is semiparametric and leaves ",
    "h0(t) unspecified, so only RATIOS of hr between exposures are ",
    "meaningful. No PK layer, no ODE, no dosing, no between-subject ",
    "variability, and no residual error. Companion post-induction model ",
    "in Hanley_2025_ponatinib_dose_adjustment_postinduction."
  )
  reference <- paste(
    "Hanley MJ, Larson TR, Diderichsen PM, Largajolli A, Hui K, Srimani J,",
    "Wang B, Vorog A, Gupta N. Population Pharmacokinetic and",
    "Exposure-Response Analyses for Ponatinib in the Phase 3 PhALLCON",
    "Study. Clin Transl Sci. 2025;18(3):e70175. doi:10.1111/cts.70175.",
    "PMCID PMC11873365. Hazard ratio from Table 2 (induction row).",
    "Individual ponatinib exposures were derived in the source by Bayesian",
    "re-estimation of the population PK model of Hanley MJ et al.",
    "J Clin Pharmacol. 2022;62(4):555-567 (doi:10.1002/jcph.1990).",
    sep = " "
  )
  vignette <- "Hanley_2025_ponatinib"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "hr (relative hazard of first AE-related dose reduction or interruption during induction, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual ponatinib normalized cumulative exposure (NCE), equal to the average plasma ponatinib concentration from time 0 to the last nonzero ponatinib dose before the first AE-related dose reduction or interruption during induction (or entire period of dosing if censored). Supplied as data: this model has no PK layer.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Defined in Hanley 2025 Section 2.2 as NCE_{day i} = (1 / t_{day i}) *",
        "integral from 0 to t_{day i} of C(tau) dtau, where C(tau) is the",
        "individual predicted plasma ponatinib concentration from Bayesian",
        "re-estimation of the Hanley 2022 population PK model",
        "(doi:10.1002/jcph.1990) using each patient's actual dosing history,",
        "and t_{day i} is the time of the last nonzero ponatinib dose before",
        "the first AE-related dose reduction or interruption (or entire dosing",
        "period if no event). Enters LINEARLY and UNCENTRED in ng/mL; Table 2",
        "footnote a states the hazard ratio corresponds to a 1 ng/mL increase",
        "in ponatinib NCE. Figures 3-5 show individual PhALLCON NCE values",
        "spanning roughly 10-82 ng/mL."
      ),
      source_name = "NCE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 164L,
    n_studies = 1L,
    n_observations = "164 right-censored times to first AE-related ponatinib dose reduction or interruption during induction (Day 1 of Cycle 1 to end of Cycle 3), one per patient (Hanley 2025 Section 3.4)",
    age_range = "5th-95th percentile 25.3-75.0 years across the PhALLCON PK population (n = 166; Hanley 2025 Figure 2); full range not reported in this paper",
    weight_range = "5th-95th percentile 50.0-110 kg across the PhALLCON PK population (n = 166; Hanley 2025 Figure 2); full range not reported in this paper",
    sex_female_pct = NA_real_,
    disease_state = "Newly diagnosed Philadelphia chromosome-positive acute lymphoblastic leukemia (Ph+ ALL) in the Phase 3 PhALLCON study (NCT03589326, data cutoff August 12, 2022)",
    dose_range = "Ponatinib 30 mg orally once daily during induction (Cycles 1-3, 28-day cycles; stepwise dose reductions to 15 or 10 mg QD permitted for AEs) combined with reduced-intensity chemotherapy (vincristine and dexamethasone during induction)",
    regions = "Global (includes 8 patients enrolled in Japan under a country-specific protocol amendment who were included in PK and exposure-safety/dose-adjustment analyses)",
    notes = paste(
      "Hanley 2025 Sections 2, 2.5, and 3.4. Of 166 ponatinib-treated",
      "PhALLCON patients in the Bayesian re-estimation PK set, 164 had both",
      "PK and dosing information available for the induction exposure-dose",
      "adjustment analysis. Additional PK-cohort 5th-95th percentiles from",
      "Figure 2: baseline albumin 34.0-47.0 g/L, ALT 9.25-108 U/L,",
      "bilirubin 0.190-1.21 mg/dL, CrCL 63.2-227 mL/min. Because exposure",
      "was not statistically significant (p = 0.321), no covariate search",
      "was conducted for this endpoint."
    )
  )

  ini({
    # ==================================================================
    # Hanley 2025 Table 2, 'Estimated hazard ratios for ponatinib exposure
    # in the final time-to-event models describing first AE-related
    # ponatinib dose reduction or interruption', row 'Dose reduction or
    # interruption from Day 1 of Cycle 1 to the end of induction':
    # HR 0.992 (95% CI 0.975-1.01), p = 0.321 per 1 ng/mL increase in
    # ponatinib NCE. Fitted in R 4.0.2 (Section 2.2).
    #
    # Log-scale CI symmetry check: log(0.992) = -0.008032; midpoint of
    # log(0.975) and log(1.01) is -0.007684 (exp = 0.9923, matching 0.992
    # within 3-significant-figure rounding).
    #
    # NO BASELINE HAZARD IS ENCODED: a semiparametric Cox fit leaves
    # h0(t) unspecified and the paper prints none. No between-subject
    # variability, no residual error, and no observation endpoint.
    # ==================================================================
    cov_cav_haz <- log(0.992); label("Log hazard ratio for first AE-related dose reduction or interruption during induction per 1 ng/mL increase in ponatinib NCE; log scale; HR 0.992 (1/(ng/mL))") # Table 2 induction row: HR 0.992 (95% CI 0.975-1.01), p = 0.321 per 1 ng/mL NCE
  })

  model({
    # Linear predictor and relative hazard against a hypothetical
    # zero-exposure patient (CAV = 0). Under proportional hazards,
    # h(t) = h0(t) * hr for any baseline hazard h0(t); only ratios of hr
    # between two exposure levels are meaningful.
    lhr <- cov_cav_haz * CAV
    hr <- exp(lhr)
  })
}
