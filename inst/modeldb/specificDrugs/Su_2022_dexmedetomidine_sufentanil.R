Su_2022_dexmedetomidine_sufentanil <- function() {
  description <- paste(
    "Logit response-surface model for the probability of NO haemodynamic",
    "response to endotracheal intubation as a function of the intravenous",
    "doses of sufentanil (DOSE_SUFENTANIL_UGKG, ug/kg) and dexmedetomidine",
    "(DOSE_DEXMEDETOMIDINE_UGKG, ug/kg) during propofol anaesthesia",
    "induction in 112 female gynaecological-surgery patients (Su 2022,",
    "ChiCTR1800015273). logit(P) = -beta0 + beta1 * Dsuf + beta2 * Ddex +",
    "beta3 * Dsuf * Ddex; the interaction coefficient beta3 was estimated",
    "to be non-significant and FIXED at 0, so the interaction is additive.",
    "There is no pharmacokinetic layer and no ODE: the two per-kg doses",
    "enter as data columns, as in the naive-pooled MATLAB fit. ED50suf =",
    "beta0/beta1 = 0.37 ug/kg and ED50dex = beta0/beta2 = 1.64 ug/kg.",
    "Bernoulli likelihood in the source; this implementation exposes the",
    "typical-value probability with a placeholder additive residual (see",
    "vignette Assumptions and deviations).",
    sep = " "
  )
  reference <- paste(
    "Su P, Zhang Y, Yu Z, Yan L, Gao Z, Yin Y, Guo X. A Response Surface",
    "Analysis of the Combination of Dexmedetomidine and Sufentanil for",
    "Attenuating the Haemodynamic Response to Endotracheal Intubation.",
    "Dose Response. 2022;20(2):15593258221092367.",
    "doi:10.1177/15593258221092367. PMCID: PMC9005746.",
    sep = " "
  )
  vignette <- "Su_2022_dexmedetomidine_sufentanil"
  units <- list(
    time = "n/a (static dose-response logit regression; no time dimension)",
    dosing = paste(
      "n/a (no dose events; the two doses enter as the",
      "DOSE_SUFENTANIL_UGKG and DOSE_DEXMEDETOMIDINE_UGKG covariate",
      "columns, both in ug/kg)"
    ),
    concentration = paste(
      "prob_no_response (probability of no haemodynamic response to",
      "endotracheal intubation, 0-1)"
    )
  )

  covariateData <- list(
    DOSE_SUFENTANIL_UGKG = list(
      description = "Intravenous sufentanil dose per kilogram of body weight",
      units = "ug/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The prespecified per-kg sufentanil dose of the patient's drug",
        "pair (Su 2022 Table 1): 0.1, 0.15, 0.2, 0.3, 0.4 or 0.5 ug/kg,",
        "given intravenously 5 min before intubation. Enters LINEARLY and",
        "UNCENTRED on the logit of the probability of no haemodynamic",
        "response; its coefficient is beta1. Note the main-text sentence",
        "'Dsuf and Ddex are the doses of dexmedetomidine and sufentanil,",
        "respectively' transposes the two labels; the ED50 definitions",
        "ED50suf = beta0/beta1 and ED50dex = beta0/beta2 (Su 2022 Eq. 2)",
        "and the numeric ED50 values fix Dsuf as the sufentanil dose.",
        "Well-formed member of the auto-approved DOSE_<DRUG>_<UNITS>",
        "family."
      ),
      source_name = "Dsuf"
    ),
    DOSE_DEXMEDETOMIDINE_UGKG = list(
      description = "Intravenous dexmedetomidine dose per kilogram of body weight",
      units = "ug/kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The prespecified per-kg dexmedetomidine dose of the patient's",
        "drug pair (Su 2022 Table 1): 0, 0.3, 0.5, 0.7, 0.9 or 1.1 ug/kg,",
        "infused over 15 min and completed 10 min before intubation.",
        "Enters LINEARLY and UNCENTRED on the logit of the probability of",
        "no haemodynamic response; its coefficient is beta2. See the",
        "DOSE_SUFENTANIL_UGKG note on the transposed main-text labels.",
        "Well-formed member of the auto-approved DOSE_<DRUG>_<UNITS>",
        "family."
      ),
      source_name = "Ddex"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 112L,
    n_studies = 1L,
    age_range = "18-60 years (eligibility); mean 32 +/- 7 years",
    weight_range = "mean 54 +/- 6 kg (within 25% of ideal body weight)",
    height_mean = "159 +/- 5 cm",
    sex_female_pct = 100,
    disease_state = paste(
      "ASA physical status I (all enrolled patients were classified ASA I",
      "in the final cohort) women undergoing scheduled gynaecological",
      "surgery; propofol target-controlled-infusion anaesthesia induction",
      "(target 4 ug/mL), rocuronium 0.6 mg/kg."
    ),
    dose_range = paste(
      "24 drug pairs of 5 patients each (Su 2022 Table 1): dexmedetomidine",
      "0 to 1.1 ug/kg IV combined with sufentanil 0.1 to 0.5 ug/kg IV."
    ),
    regions = "China (single centre, Tongji Hospital, Wuhan)",
    n_observations = paste(
      "112 binary per-patient outcomes (120 enrolled; 8 excluded for",
      "hypotension (3) or bradycardia (5) during induction)."
    ),
    notes = paste(
      "Randomised, double-blind simulation-of-slices response-surface",
      "trial (ChiCTR1800015273), enrolled 2 April 2018 to 10 March 2019.",
      "Primary outcome: the haemodynamic (MAP and HR) response was scored 1",
      "(no response) when the change in MAP and HR at every post-intubation",
      "time point stayed within 15% of the pre-stimulation value, else 0.",
      "Model parameters and ED50 values from Su 2022 Table 2; the",
      "dexmedetomidine-vs-ED50suf/ED95suf predictions from Table 3.",
      "The CV% beside each estimate is the bootstrap coefficient of",
      "variation (1000 resamples, Su 2022 Eq. 4), i.e. parameter",
      "uncertainty, not between-subject variability: the model is a",
      "naive-pooled fit with no IIV and no residual error."
    )
  )

  ini({
    # -----------------------------------------------------------------
    # Su 2022 Table 2 'Model Parameters, Measures of Fitness for Logit
    # Response Surface'. The naive-pooled logit response surface (Eq. 1):
    #   P = 1 / (1 + exp(beta0 - beta1*Dsuf - beta2*Ddex - beta3*Dsuf*Ddex))
    # is algebraically P = expit(-beta0 + beta1*Dsuf + beta2*Ddex +
    # beta3*Dsuf*Ddex), so the logit intercept is -beta0 and the dose
    # slopes are +beta1, +beta2, +beta3. The CV% in Table 2 is the
    # bootstrap coefficient of variation (Eq. 4, 1000 resamples), i.e.
    # parameter uncertainty; this naive-pooled model carries no IIV.
    # -----------------------------------------------------------------

    logite0 <- -8.57
    label("Logit of the probability of no haemodynamic response at zero dose of both drugs, -beta0 (unitless)") # Su 2022 Table 2: beta0 = 8.57 (bootstrap CV 21%); logit intercept is -beta0

    cov_dose_sufentanil_logit <- 22.86
    label("Increase in the logit of no-response probability per ug/kg of sufentanil, beta1 (kg/ug)") # Su 2022 Table 2: beta1 = 22.86 (bootstrap CV 22%); ED50suf = beta0/beta1 = 0.37 ug/kg

    cov_dose_dexmedetomidine_logit <- 5.21
    label("Increase in the logit of no-response probability per ug/kg of dexmedetomidine, beta2 (kg/ug)") # Su 2022 Table 2: beta2 = 5.21 (bootstrap CV 22%); ED50dex = beta0/beta2 = 1.64 ug/kg

    # Interaction coefficient. Su 2022 built the model from the additive
    # form (beta3 = 0) and tested the interaction: adding beta3 lowered
    # the OFV only from 82.66 to 80.62 (change 2.04 < 3.84, the chi-square
    # 1-df 0.05 threshold), so beta3 was not significant and the final
    # model is additive with beta3 FIXED at 0 (Results; Table 2).
    cov_dose_sufentanil_dexmedetomidine_logit <- fixed(0)
    label("Interaction of sufentanil and dexmedetomidine dose on the logit, beta3 (kg^2/ug^2)") # Su 2022 Table 2: additive model, beta3 = 0 (fixed); interaction not significant

    # Residual-error placeholder. The source likelihood is Bernoulli over
    # the binary per-patient response (Su 2022 Eq. 3, -2LL over R = 0/1).
    # nlmixr2 / rxode2 do not natively express a Bernoulli observation for
    # a probability output in ini() / model(); following
    # AlHuniti_2017_naloxegol and Shin_2014_sevoflurane the observation is
    # the typical-value probability with a placeholder additive residual.
    addSd_prob_no_response <- fixed(0.001)
    label("Placeholder additive residual SD on the typical-value no-response probability; the source likelihood is Bernoulli (fraction)") # not from the source; see vignette Assumptions and deviations
  })

  model({
    # Logit of the probability of no haemodynamic response to intubation
    # (Su 2022 Eq. 1, rearranged to the logit scale). The interaction term
    # is retained explicitly so the additive finding (beta3 = 0) is visible;
    # it contributes nothing while cov_dose_sufentanil_dexmedetomidine_logit
    # is fixed at 0.
    logit_no_response <- logite0 +
      cov_dose_sufentanil_logit * DOSE_SUFENTANIL_UGKG +
      cov_dose_dexmedetomidine_logit * DOSE_DEXMEDETOMIDINE_UGKG +
      cov_dose_sufentanil_dexmedetomidine_logit *
        DOSE_SUFENTANIL_UGKG * DOSE_DEXMEDETOMIDINE_UGKG

    prob_no_response <- expit(logit_no_response)

    # Deterministic probability of the event. Downstream callers can sample
    # binary outcomes with rbinom(n, 1, prob_no_response) on the rxSolve
    # output.
    prob_no_response ~ add(addSd_prob_no_response)
  })
}
