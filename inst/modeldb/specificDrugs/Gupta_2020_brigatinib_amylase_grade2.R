Gupta_2020_brigatinib_amylase_grade2 <- function() {
  description <- paste0(
    "Binomial logistic-regression exposure-SAFETY model for grade >= 2 ",
    "amylase increase as a function of the natural log of the brigatinib daily AUC ",
    "time-averaged from the first dose to the first occurrence of the ",
    "event (or to the end of treatment), in adults with advanced ",
    "malignancies, mostly ALK-positive non-small cell lung cancer, pooled ",
    "from the phase I/II brigatinib trial (NCT01449461, 30-300 mg/day) and ",
    "the randomized phase II ALTA trial (NCT02094573, 90 mg once daily or ",
    "180 mg once daily after a 7-day lead-in at 90 mg) (Gupta 2020, ",
    "safety population n = 337). The probability is expit(-9.2568 + 0.6990 * ",
    "log(AUC)), with AUC in ng*h/mL (AUC_BRIG_EVT * 1000). The exposure ",
    "effect is statistically significant (P = 0.044); no other covariate ",
    "is in the printed final model. There is no PK layer and no ODE: the ",
    "exposure metric is supplied as a data column, derived in the source ",
    "analysis from the individual CL/F of the population PK model ",
    "packaged as Gupta_2021_brigatinib. No between-subject random effect ",
    "and no residual error are estimated (Bernoulli likelihood). Eleven ",
    "companion exposure-response models in the Gupta_2020_brigatinib_* ",
    "family."
  )
  reference <- paste(
    "Gupta N, Wang X, Offman E, Rich B, Kerstein D, Hanley M,",
    "Diderichsen PM, Zhang P, Venkatakrishnan K. (2020).",
    "Brigatinib Dose Rationale in Anaplastic Lymphoma Kinase-Positive",
    "Non-Small Cell Lung Cancer: Exposure-Response Analyses of Pivotal ALTA",
    "Study. CPT Pharmacometrics Syst Pharmacol 9:718-730.",
    "doi:10.1002/psp4.12569.",
    "Individual brigatinib exposures derive from the population PK model",
    "of Gupta 2021; see modellib('Gupta_2021_brigatinib')."
  )
  vignette <- "Gupta_2020_brigatinib_exposure_response"
  units <- list(
    time = "n/a (static landmark exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_BRIG_EVT covariate column)",
    concentration = "prob_amylase_increase_grade2 (probability of grade >= 2 amylase increase, 0-1; also logit_amylase_increase_grade2)"
  )

  covariateData <- list(
    AUC_BRIG_EVT = list(
      description = "Individual brigatinib daily AUC time-averaged from the first dose to the first occurrence of grade >= 2 amylase increase, or to the end of treatment for a patient without the event: cumulative dose to the event / individual CL/F / days to the event (Gupta 2020 Supplementary Table S2, equation 3). Supplied as data: this model has no PK layer.",
      units = "ug*h/mL/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters on the natural-log scale in ng*h/mL, log(1000 *",
        "AUC_BRIG_EVT). The CL/F is the individual estimate of the Gupta",
        "2021 population PK model. Figure 4b plots observed values up to",
        "about 80 ug*h/mL/day. For an uninterrupted regimen the value",
        "approaches dose / (CL/F): 8.5 ug*h/mL/day at 90 mg and 17.0 at",
        "180 mg for the typical patient (albumin 38 g/L, CL/F 10.6 L/h)."
      ),
      source_name = "Time-averaged AUC until event (h*ng/mL)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 337L,
    n_studies = 2L,
    n_observations = "337 binary grade >= 2 amylase-increase records, one per patient; 25 events (14 / 136 phase I/II, 11 / 201 ALTA; Table 3)",
    age_range = "18-83 years (median 55; Gupta 2020 Table 1, safety population)",
    weight_range = "not reported for the exposure-response populations",
    sex_female_pct = 57.6,
    race_ethnicity = c(White = 71.8, Asian = 24.0, Black = 2.1),
    disease_state = "Advanced malignancies (phase I/II) and locally advanced or metastatic ALK-positive non-small cell lung cancer after crizotinib (ALTA). ECOG 0 / 1 / 2 in 32.6 / 63.2 / 4.2 percent; prior chemotherapy 74.2 percent; prior crizotinib 82.8 percent.",
    dose_range = "Phase I/II: brigatinib 30-300 mg once daily or 60, 90 or 120 mg twice daily, and phase II regimens of 90, 180 and 180 mg with lead-in. ALTA: 90 mg once daily or 180 mg once daily after a 7-day lead-in at 90 mg.",
    regions = "Multinational (phase I/II and ALTA); per-region counts not reported.",
    notes = "Safety exposure-response population: all patients who received at least one brigatinib dose, were in the population PK analysis and had at least one post-baseline safety assessment (phase I/II n = 136, ALTA n = 201). Adverse events graded by CTCAE v4.03; first occurrence used."
  )

  ini({
    # Gupta 2020 Results, safety exposure-response analysis: 'intercept beta
    # (SD): -9.2568 (3.38), P = 0.006; log time-averaged exposure until event
    # beta (SD): 0.6990 (0.3466), P = 0.044'. The exposure axis of Figure 4b
    # is in h*ng/mL, and the printed coefficients reproduce the Results'
    # typical-patient probabilities only with the natural log of AUC in
    # ng*h/mL (see the vignette).
    logit_ref <- -9.2568; label("Logit of the probability of grade >= 2 amylase increase at a time-averaged AUC of 1 ng*h/mL (unitless)") # Results, safety exposure-response: intercept beta -9.2568 (SD 3.38), P = 0.006
    cov_auc_logit <- 0.6990; label("Log-odds of grade >= 2 amylase increase per unit natural log of the time-averaged AUC (unitless)") # Results, safety exposure-response: log time-averaged exposure beta 0.6990 (SD 0.3466), P = 0.044

    # The source is a binomial logistic regression (Bernoulli likelihood,
    # no random effects). The tiny additive residual below exists only so
    # rxode2 has an error model to attach to the typical-value
    # probability; it is not a published quantity.
    addSd_prob_amylase_increase_grade2 <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # The exposure enters as the natural log of the time-averaged AUC in
    # ng*h/mL; AUC_BRIG_EVT is in ug*h/mL/day.
    logit_amylase_increase_grade2 <- logit_ref + cov_auc_logit * log(1000 * AUC_BRIG_EVT)

    prob_amylase_increase_grade2 <- expit(logit_amylase_increase_grade2)

    prob_amylase_increase_grade2 ~ add(addSd_prob_amylase_increase_grade2)
  })
}
