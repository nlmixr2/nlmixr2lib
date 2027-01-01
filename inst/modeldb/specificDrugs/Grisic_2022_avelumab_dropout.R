Grisic_2022_avelumab_dropout <- function() {
  description <- paste(
    "Visit-level logistic regression model of the probability of dropout from",
    "tumor-size assessment in adults with metastatic Merkel cell carcinoma",
    "treated with avelumab 10 mg/kg every 2 weeks (JAVELIN Merkel 200 part A).",
    "logit(p) = theta0 + theta_CBTS * CBTS + theta_PD * PD, with CBTS the",
    "fractional change from baseline of the tumor size predicted by the joint",
    "PK / tumor-growth model modellib('Grisic_2022_avelumab') and PD the RECIST",
    "1.1 progression flag (at least 20% and 5 mm above the nadir). All three",
    "coefficients are fixed; no random effects. Used by the authors to",
    "simulate informative dropout in the tumor-size VPC.",
    sep = " "
  )
  reference <- paste(
    "Grisic A-M, Xiong W, Tanneau L, Jonsson S, Friberg LE, Karlsson MO,",
    "Dai H, Zheng J, Girard P, Khandelwal A. Model-Based Characterization of",
    "the Bidirectional Interaction Between Pharmacokinetics and Tumor Growth",
    "Dynamics in Patients with Metastatic Merkel Cell Carcinoma Treated with",
    "Avelumab. Clin Cancer Res. 2022;28(7):1363-1371.",
    "doi:10.1158/1078-0432.CCR-21-2662.",
    "Coefficients from Table 1 (Dropout rows); equations 7-8 in Results.",
    sep = " "
  )
  vignette <- "Grisic_2022_avelumab"
  units <- list(
    time = "h",
    dosing = "n/a (no dose events; avelumab acts through the tumor-size covariates)",
    concentration = "probability (prob_dropout is the per-visit probability of dropout, 0-1)"
  )

  covariateData <- list(
    RCFB_SLD_PRED = list(
      description = "Model-predicted fractional change from baseline in tumor size, (TS(t) - TS(0)) / TS(0).",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      source_name = "CBTS",
      notes = paste(
        "Time-varying; evaluated at each planned tumor assessment.",
        "Supplied from the tumor_size prediction of modellib('Grisic_2022_avelumab')",
        "(sum of longest diameters of up to five target lesions, RECIST 1.1).",
        "Entered linearly in the logit (Eq. 7) with no centring; -0.5 is a 50% shrinkage."
      )
    ),
    PROGRESSION_SLD = list(
      description = "RECIST 1.1 progressive disease at the visit: tumor size at least 20% above its nadir so far and at least 5 mm above it.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no progressive disease at this visit)",
      source_name = "PD",
      notes = paste(
        "Time-varying; the nadir includes the baseline tumor size. In a simulation",
        "it is derived from the same predicted tumor size that gives RCFB_SLD_PRED."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 77L,
    n_studies = 1L,
    disease_state = "Metastatic Merkel cell carcinoma after prior chemotherapy (JAVELIN Merkel 200 part A).",
    dose_range = "Avelumab 10 mg/kg IV every 2 weeks.",
    regions = "Multinational (JAVELIN Merkel 200).",
    sampling_window = "Tumor assessments every 6 weeks for 12 months, then every 12 weeks.",
    notes = paste(
      "338 tumor-size observations from 77 patients. Dropout was assumed to occur",
      "at the next planned tumor assessment after the last avelumab dose; dropout",
      "can only occur at a visit, which is why a logistic rather than a",
      "time-to-event model was used (Methods)."
    )
  )

  paper_specific_parameters <- c("logitprob_dropout")

  ini({
    # Table 1 'Dropout' rows, all fixed in the final model; Eq. 7.
    logitprob_dropout <- fixed(-2.03); label("Logit of the per-visit dropout probability at no change from baseline and no progression, theta0 (unitless)") # Table 1 'Dropout: Intercept logit' = -2.03 (fixed)
    cov_rcfb_sld_pred_prob_dropout <- fixed(1.76); label("Change in the dropout logit per unit fractional change from baseline in predicted tumor size, theta_CBTS (unitless)") # Table 1 'Dropout: Effect of relative change from baseline TS' = 1.76 (fixed)
    cov_progression_sld_prob_dropout <- fixed(1.91); label("Change in the dropout logit with RECIST 1.1 progressive disease, theta_PRD (unitless)") # Table 1 'Dropout: Effect of progressive disease' = 1.91 (fixed)
  })

  model({
    # Eqs. 7-8.
    logit_dropout <- logitprob_dropout +
      cov_rcfb_sld_pred_prob_dropout * RCFB_SLD_PRED +
      cov_progression_sld_prob_dropout * PROGRESSION_SLD
    prob_dropout <- expit(logit_dropout)
  })
}
