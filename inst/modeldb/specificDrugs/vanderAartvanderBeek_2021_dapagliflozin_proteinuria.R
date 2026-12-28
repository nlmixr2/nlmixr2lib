vanderAartvanderBeek_2021_dapagliflozin_proteinuria <- function() {
  description <- paste(
    "Linear exposure-response model for the week-6 change from baseline",
    "in 24-h urinary protein excretion (proteinuria) in adults with",
    "non-diabetic chronic kidney disease treated with dapagliflozin 10 mg",
    "once daily or placebo (van der Aart-van der Beek 2021, DIAMOND",
    "cross-over trial). The change is a typical-value intercept (placebo",
    "response) plus a slope on the individual dapagliflozin AUC",
    "(AUC_DAPA, 0 on placebo). The change was log-transformed for the",
    "fit. The exposure effect was null (beta = 0.00%, p = 0.69), and the",
    "paper neither prints nor plots the intercept. No IIV or residual",
    "error is reported, so the model gives the typical value only."
  )
  reference <- paste(
    "van der Aart-van der Beek AB, Koomen JV, Dekkers CCJ, Barbour SJ,",
    "Boulton DW, Gansevoort RT, Greasley PJ, Abdul Gafor AH, Laverman GD,",
    "Li Q, Lim SK, Stevens J, Vervloet MG, Singh S, Cattran DC, Reich HN,",
    "Cherney DZI, Heerspink HJL. Evaluation of the Pharmacokinetics and",
    "Exposure-Response Relationship of Dapagliflozin in Patients without",
    "Diabetes and with Chronic Kidney Disease. Clin Pharmacokinet.",
    "2021;60(4):517-525. doi:10.1007/s40262-020-00956-1."
  )
  vignette <- "vanderAartvanderBeek_2021_dapagliflozin"
  units <- list(
    time = "h",
    dosing = "n/a (no dosing events; dapagliflozin exposure enters through the AUC_DAPA covariate)",
    concentration = "percent change from baseline in 24-h urinary protein excretion at week 6 (not a drug concentration)"
  )

  covariateData <- list(
    AUC_DAPA = list(
      description = "Individual dapagliflozin AUC0-inf after a 10 mg dose, equal to the steady-state 24 h AUC of 10 mg once daily",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Computed by the authors as 10 mg divided by the individual",
        "empirical-Bayes CL/F of the population PK model",
        "(modellib('vanderAartvanderBeek_2021_dapagliflozin')); under linear",
        "PK this equals the steady-state AUC over the 24 h dosing interval.",
        "Set to 0 for the placebo period. Median 740.9 ng*h/mL (2.5th-97.5th",
        "percentiles 434.0-1615.3). The model divides it by 100 because the",
        "slope is reported per 100 ng*h/mL."
      ),
      source_name = "AUC0-inf"
    )
  )

  paper_specific_parameters <- c("logratio_placebo")

  population <- list(
    species = "human",
    n_subjects = 48L,
    n_studies = 1L,
    age_mean_sd = "50.8 (13.8) years",
    weight_mean_sd = "81.0 (20.2) kg",
    sex_female_pct = 31.2,
    race_ethnicity = c(Caucasian = 56.3, Asian = 29.2, `Hispanic or Latino` = 4.2, Other = 10.4),
    disease_state = paste(
      "Adults with chronic kidney disease without diabetes: 24-h urinary",
      "protein excretion > 500 and <= 3500 mg/day, eGFR >= 25 mL/min/1.73 m^2,",
      "on a stable ACE inhibitor or angiotensin II receptor blocker."
    ),
    dose_range = "Placebo and dapagliflozin 10 mg once daily, 6 weeks each, cross-over with a 6-week wash-out.",
    regions = "Canada, Malaysia, the Netherlands (author affiliations of the DIAMOND trial sites).",
    notes = paste(
      "DIAMOND trial (NCT03190694). Change from baseline at week 6 of each",
      "period; linear mixed-effects model with a random intercept per",
      "patient and AUC0-inf as fixed effect (nlme::lme, full maximum",
      "likelihood). Baseline demographics in Table 1, changes in Table 3."
    )
  )

  ini({
    # The intercept is neither printed nor plotted (proteinuria is not in
    # Figure 3). With a null slope it is the mean log change over both
    # periods; it is approximated here by the mean of the log of the Table 3
    # placebo (-23.0%) and dapagliflozin (-10.1%) median changes.
    logratio_placebo <- (log(1 - 0.230) + log(1 - 0.101)) / 2; label("Log week-6 / baseline proteinuria ratio at AUC_DAPA = 0, placebo response (unitless)") # Approximated from Table 3 medians -23.0% (placebo) and -10.1% (dapagliflozin); not printed
    slope_drug <- 0; label("Change in the log proteinuria ratio per 100 ng*h/mL of AUC_DAPA (unitless)") # Results: beta = 0.00% per 100 ng h/mL (p = 0.69)
  })

  model({
    upropctcfb <- 100 * (exp(logratio_placebo + slope_drug * AUC_DAPA / 100) - 1)
  })
}
