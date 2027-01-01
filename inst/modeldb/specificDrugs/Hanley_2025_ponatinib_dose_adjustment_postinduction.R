Hanley_2025_ponatinib_dose_adjustment_postinduction <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-tolerability model for the time to ",
    "first adverse-event-related ponatinib dose reduction or interruption ",
    "after Day 1 of Cycle 4 (post-induction phase: consolidation and ",
    "maintenance) in adults with newly diagnosed Philadelphia ",
    "chromosome-positive acute lymphoblastic leukemia (Ph+ ALL) who ",
    "achieved MRD-negative complete remission at end of induction without ",
    "an induction AE-related dose reduction or interruption in the Phase ",
    "3 PhALLCON study (Hanley 2025, NCT03589326, n = 51). The model ",
    "returns the RELATIVE hazard exp(log(1.06) * CAV), where CAV is the ",
    "individual ponatinib normalized cumulative exposure (NCE, ng/mL) ",
    "from time 0 to the last nonzero ponatinib dose before the event (or ",
    "end of dosing if censored), entering LINEARLY and UNCENTRED. Higher ",
    "ponatinib exposure was significantly associated with increased ",
    "hazard of post-induction AE-related dose reduction or interruption ",
    "(HR 1.06 per 1 ng/mL, 95% CI 1.00-1.12, p = 0.0454); no additional ",
    "baseline covariates were retained in stepwise selection. NO BASELINE ",
    "HAZARD IS ENCODED: a Cox regression is semiparametric and leaves ",
    "h0(t) unspecified, so only RATIOS of hr between exposures are ",
    "meaningful. No PK layer, no ODE, no dosing, no between-subject ",
    "variability, and no residual error. Companion induction model in ",
    "Hanley_2025_ponatinib_dose_adjustment_induction."
  )
  reference <- paste(
    "Hanley MJ, Larson TR, Diderichsen PM, Largajolli A, Hui K, Srimani J,",
    "Wang B, Vorog A, Gupta N. Population Pharmacokinetic and",
    "Exposure-Response Analyses for Ponatinib in the Phase 3 PhALLCON",
    "Study. Clin Transl Sci. 2025;18(3):e70175. doi:10.1111/cts.70175.",
    "PMCID PMC11873365. Hazard ratio from Table 2 (post-induction row);",
    "screened covariates from Supporting Information Table S1.",
    "Individual ponatinib exposures were derived in the source by Bayesian",
    "re-estimation of the population PK model of Hanley MJ et al.",
    "J Clin Pharmacol. 2022;62(4):555-567 (doi:10.1002/jcph.1990).",
    sep = " "
  )
  vignette <- "Hanley_2025_ponatinib"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "hr (relative hazard of first AE-related dose reduction or interruption after Day 1 of Cycle 4, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual ponatinib normalized cumulative exposure (NCE), equal to the average plasma ponatinib concentration from time 0 to the last nonzero ponatinib dose before the first post-induction AE-related dose reduction or interruption (or entire period of dosing if censored). Supplied as data: this model has no PK layer.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Defined in Hanley 2025 Section 2.2 as NCE_{day i} = (1 / t_{day i}) *",
        "integral from 0 to t_{day i} of C(tau) dtau, where C(tau) is the",
        "individual predicted plasma ponatinib concentration from Bayesian",
        "re-estimation of the Hanley 2022 population PK model",
        "(doi:10.1002/jcph.1990) using each patient's actual dosing history",
        "(including the protocol-specified step-down from 30 mg QD to 15 mg QD",
        "at Day 1 of Cycle 4 upon MRD-negative CR), and t_{day i} is the time",
        "of the last nonzero ponatinib dose before the first post-induction",
        "AE-related dose reduction or interruption (or entire dosing period if",
        "no event). Enters LINEARLY and UNCENTRED in ng/mL; Table 2 footnote a",
        "states the hazard ratio corresponds to a 1 ng/mL increase in",
        "ponatinib NCE."
      ),
      source_name = "NCE"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in forward addition (p < 0.01) / backward elimination (p < 0.001) per Supporting Information Table S1 ('Sex'); not retained in the final model and no coefficient reported (Section 3.4)."
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Race was screened per Supporting Information Table S1 ('Race'); not retained in the final model and no coefficient reported (Section 3.4)."
    ),
    RACE_BLACK = list(
      description = "Black race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Race was screened per Supporting Information Table S1 ('Race'); not retained in the final model and no coefficient reported (Section 3.4)."
    ),
    RACE_OTHER = list(
      description = "Other race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Race was screened per Supporting Information Table S1 ('Race'); not retained in the final model and no coefficient reported (Section 3.4)."
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status",
      units = "(binary)",
      type = "binary",
      notes = "Screened per Supporting Information Table S1 ('ECOG performance status'); category coding not printed, not retained in the final model, and no coefficient reported (Section 3.4)."
    ),
    PRIOR_CHEMO = list(
      description = "Prior optional prephase or chemotherapy induction",
      units = "(binary)",
      type = "binary",
      notes = "Screened per Supporting Information Table S1 ('Prior optional prephase or chemotherapy induction'); not retained in the final model and no coefficient reported (Section 3.4)."
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      notes = "Screened per Supporting Information Table S1 ('Age'); not retained in the final model and no coefficient reported (Section 3.4)."
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened per Supporting Information Table S1 ('Body weight'); not retained in the final model and no coefficient reported (Section 3.4)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 51L,
    n_studies = 1L,
    n_observations = "51 right-censored times to first AE-related ponatinib dose reduction or interruption after Day 1 of Cycle 4, one per patient (Hanley 2025 Section 3.4); 7.8% (4/51) experienced an event (Discussion, Section 4)",
    age_range = "5th-95th percentile 25.3-75.0 years across the PhALLCON PK population (n = 166; Hanley 2025 Figure 2); subgroup range not reported separately",
    weight_range = "5th-95th percentile 50.0-110 kg across the PhALLCON PK population (n = 166; Hanley 2025 Figure 2); subgroup range not reported separately",
    sex_female_pct = NA_real_,
    disease_state = "Newly diagnosed Ph+ ALL in the Phase 3 PhALLCON study (NCT03589326, data cutoff August 12, 2022), restricted to efficacy responders who achieved MRD-negative CR at end of induction and had no AE-related ponatinib dose reduction or interruption during induction (Section 2.5)",
    dose_range = "Ponatinib 30 mg orally once daily during induction (Cycles 1-3), reduced per protocol to 15 mg QD at Day 1 of Cycle 4 upon MRD-negative CR (re-escalation to 30 mg QD allowed upon loss of MRD negativity; stepwise reduction to 10 mg QD allowed for AEs), combined with consolidation (Cycles 4-9: alternating cytarabine and methotrexate) and maintenance (Cycles 10-20: vincristine and prednisone)",
    regions = "Global (PhALLCON study)",
    notes = paste(
      "Hanley 2025 Sections 2, 2.5, 3.4, and 4. Event incidence after Day 1",
      "of Cycle 4 was 7.8% in the ponatinib post-induction analysis set",
      "(4 of 51 patients) vs 9.1% in the imatinib arm (Section 4). Covariates",
      "listed in Supporting Information Table S1 (sex, race, ECOG",
      "performance status, prior optional prephase or chemotherapy",
      "induction, age, body weight) were screened via forward addition",
      "(p < 0.01) and backward elimination (p < 0.001); none was retained",
      "(see covariatesDataExcluded)."
    )
  )

  ini({
    # ==================================================================
    # Hanley 2025 Table 2, 'Estimated hazard ratios for ponatinib exposure
    # in the final time-to-event models describing first AE-related
    # ponatinib dose reduction or interruption', row 'Dose reduction or
    # interruption after Day 1 of Cycle 4':
    # HR 1.06 (95% CI 1.00-1.12), p = 0.0454 per 1 ng/mL increase in
    # ponatinib NCE. Fitted in R 4.0.2 (Section 2.2).
    #
    # Log-scale CI symmetry check: log(1.06) = 0.05827; midpoint of
    # log(1.00) and log(1.12) is 0.05666 (exp = 1.0583, matching 1.06
    # within 3-significant-figure rounding).
    #
    # NO BASELINE HAZARD IS ENCODED: a semiparametric Cox fit leaves
    # h0(t) unspecified and the paper prints none. No between-subject
    # variability, no residual error, and no observation endpoint.
    # ==================================================================
    cov_cav_haz <- log(1.06); label("Log hazard ratio for first AE-related dose reduction or interruption after Day 1 of Cycle 4 per 1 ng/mL increase in ponatinib NCE; log scale; HR 1.06 (1/(ng/mL))") # Table 2 post-induction row: HR 1.06 (95% CI 1.00-1.12), p = 0.0454 per 1 ng/mL NCE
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
