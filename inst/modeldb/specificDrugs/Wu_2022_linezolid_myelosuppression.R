Wu_2022_linezolid_myelosuppression <- function() {
  description <- paste(
    "Binomial logistic exposure-toxicity model for linezolid-associated",
    "myelosuppression (thrombocytopenia or anaemia) in Chinese critically",
    "ill adults (Wu 2022): probability = 1 / (1 + exp(3.767 - 0.481 *",
    "Cmin)), where Cmin is the individual steady-state trough plasma",
    "concentration (mg/L) supplied as the CTROUGH covariate. The",
    "probability is 50% at a trough of 7.8 mg/L. No PK layer: the paper",
    "predicted each trough by maximum a posteriori Bayesian estimation from",
    "the companion population PK model (Wu_2022_linezolid).",
    sep = " "
  )
  reference <- paste(
    "Wu F, Zhang XS, Dai Y, Zhou ZY, Zhang CH, Han L, Xu FM, Wang YX,",
    "Shi DW, Lin GY, Yu XB, Chen F.",
    "Dosage Strategy of Linezolid According to the Trough Concentration",
    "Target and Renal Function in Chinese Critically Ill Patients.",
    "Front Pharmacol. 2022;13:844567.",
    "doi:10.3389/fphar.2022.844567.",
    "PMCID PMC9035989.",
    sep = " "
  )
  vignette <- "Wu_2022_linezolid"
  units <- list(
    time = "h",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "prob_myelosuppression (probability of linezolid-associated myelosuppression, 0-1; also logit_myelosuppression)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Individual linezolid steady-state trough plasma concentration (Cmin), per subject.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma concentration at STEADY STATE. Wu 2022 Statistical",
        "Analyses: 'The Cmin and AUC0-24 at steady state of each patient",
        "were predicted via the maximum a posteriori probability (MAP)",
        "Bayesian function of NONMEM using the final PK model as the",
        "Bayesian prior', i.e. empirical-Bayes troughs from",
        "modellib('Wu_2022_linezolid'). Enters LINEARLY and UNCENTRED, so",
        "the slope 0.481 is per mg/L; supplying ng/mL would multiply the",
        "slope's effect by 1000.",
        sep = " "
      ),
      source_name = "Cmin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 83L,
    n_studies = 1L,
    n_observations = "83 binary myelosuppression outcomes (one per patient); 34 events (40.97%)",
    age_range = "16-99 years (median 62) (Table 1)",
    weight_range = "40-110 kg (median 64) (Table 1)",
    sex_female_pct = 34.94,
    race_ethnicity = "Chinese (single-centre study in China)",
    disease_state = paste(
      "Critically ill adults in intensive care receiving intravenous",
      "linezolid for confirmed or suspected Gram-positive infection.",
      "Excluded: renal replacement therapy, ECMO, baseline platelets",
      "< 75 x 10^9/L, low baseline haemoglobin or neutrophils, bilirubin",
      "> 5 x ULN.",
      sep = " "
    ),
    dose_range = "Intravenous linezolid, median 20.17 mg/kg/day (range 11.33-33.27), mostly 600 mg every 12 h",
    regions = "China (single centre: First Affiliated Hospital of Wenzhou Medical University)",
    notes = paste(
      "Myelosuppression = thrombocytopenia (platelets < 125 x 10^9/L AND a",
      ">= 25% fall from baseline) or anaemia (>= 25% fall in haemoglobin",
      "from baseline), baseline being the start of linezolid therapy.",
      "Thrombocytopenia 30 (36.14%), anaemia 14 (16.87%) (Table 1). Median",
      "time to myelosuppression 12 days (Kaplan-Meier, Figure 3); the",
      "logistic model has no time dimension. Treatment duration median 8",
      "days (range 4-58).",
      sep = " "
    )
  )

  ini({
    # Wu 2022 Results, 'Linezolid Therapeutic Target Analyses':
    #   probability of myelosuppression = 1 / [1 + exp(3.767 - 0.481 * Cmin)]
    # i.e. logit(p) = -3.767 + 0.481 * Cmin. The stated 50% threshold,
    # 3.767 / 0.481 = 7.83 mg/L, reproduces the printed 7.8 mg/L.
    # No standard errors or confidence intervals are reported.
    logit_ref <- -3.767; label("Logit of the myelosuppression probability at CTROUGH = 0 mg/L (unitless)") # Results, logistic equation: exp(3.767 - 0.481*Cmin) -> intercept -3.767
    cov_ctrough_logit <- 0.481; label("Log-odds of myelosuppression per 1 mg/L increase in steady-state trough (1/(mg/L))") # Results, logistic equation: slope 0.481 on Cmin

    # The source is a binomial logistic regression (SPSS); a Bernoulli
    # likelihood has no residual SD and no random effects. The fixed
    # additive residual below only gives rxode2 an error model to attach to
    # the typical-value probability; it is not a published quantity.
    addSd_prob_myelosuppression <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_myelosuppression <- logit_ref + cov_ctrough_logit * CTROUGH
    prob_myelosuppression <- expit(logit_myelosuppression)

    prob_myelosuppression ~ add(addSd_prob_myelosuppression)
  })
}
