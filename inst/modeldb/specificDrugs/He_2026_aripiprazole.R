He_2026_aripiprazole <- function() {
  description <- paste(
    "Multivariable binary logistic regression (risk nomogram) for the",
    "probability that the steady-state TOTAL aripiprazole plasma concentration",
    "(aripiprazole + dehydroaripiprazole) is subtherapeutic, i.e. below the",
    "150 ng/mL lower limit of the AGNP reference range, in hospitalised Chinese",
    "adults with schizophrenia on once-daily oral aripiprazole (He 2026). The",
    "logit is linear and uncentred in the daily aripiprazole dose (mg/day) with",
    "additive shifts for male sex and concomitant valproate. Fitted to 409",
    "routine therapeutic-drug-monitoring samples drawn 12-24 h after the last",
    "dose at steady state, restricted to concentrations of 150-500 ng/mL",
    "(controls) or below 150 ng/mL (cases); samples above 500 ng/mL were",
    "excluded before the fit, so the model predicts P(below 150 | not above",
    "500), not the unconditional probability. No PK layer, no ODE, no",
    "random effects: the model is algebraic and the probability is the output."
  )
  reference <- paste(
    "He J, Zhai Y, Chen Y, Zhang Y, Shen D, Lei Y, Chen Y, Ding J.",
    "Development and Internal Validation of a Nomogram for Subtherapeutic Total",
    "Aripiprazole Concentrations: A Retrospective Real-World Study.",
    "Drug Des Devel Ther. 2026;20:642609 (published online 14 October 2026).",
    "doi:10.2147/DDDT.S642609.",
    "The final equation is printed in the Results section 'Factors Influencing",
    "the Subtherapeutic Concentrations: Multivariate Logistic Regression",
    "Analysis'; the covariate coding is Table 3."
  )
  vignette <- "He_2026_aripiprazole"
  units <- list(
    time = "n/a (static landmark regression on steady-state trough-window TDM samples; no time dimension)",
    dosing = "n/a (no dose records; the once-daily oral aripiprazole dose enters as the covariate DOSE_ARI_MGD in mg/day)",
    concentration = "prob_subtherapeutic (probability that the steady-state total aripiprazole + dehydroaripiprazole concentration is below 150 ng/mL, 0-1; also logit_subtherapeutic)"
  )

  covariateData <- list(
    DOSE_ARI_MGD = list(
      description = "Patient's own once-daily oral aripiprazole dose at steady state, in mg/day.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Uncentred and unscaled: the coefficient is per 1 mg/day (He 2026 Table 3 'Continuous variable'). Observed range 5-30 mg/day, median 10 (IQR 10-20) (He 2026 Table 1). Do not extrapolate outside 5-30 mg/day.",
      source_name = "Daily dose"
    ),
    SEXF = list(
      description = "Sex indicator; 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female); the source coded Gender as Female = 0, Male = 1",
      notes = "He 2026 Table 3 codes Gender with male = 1, so the published male-sex coefficient multiplies (1 - SEXF) inside model(); no sign change on the coefficient. 74.8% of samples were from women (Table 1).",
      source_name = "Gender"
    ),
    CONMED_VPA = list(
      description = "Concomitant valproate indicator; 1 = taking valproate for at least 14 days before the TDM sample, 0 = not.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant valproate)",
      notes = "He 2026 Table 3 'Valproate: Yes = 1, No = 0'. 31.8% of samples (Table 1). Inclusion criterion (6) required combination therapy of at least 14 days.",
      source_name = "Valproate"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age, dichotomised at 44 years (<= 44 = 0, > 44 = 1)",
      units = "years",
      type = "continuous",
      notes = "Forced into the multivariable model a priori (He 2026 Results) and dropped at P > 0.05; univariate OR 1.485 (Table 4)."
    ),
    CONMED_CLOZAPINE = list(
      description = "Concomitant clozapine (Yes = 1)",
      units = "(binary)",
      type = "binary",
      notes = "Significant univariately (OR 0.2916, Table 4) but not retained in the multivariable model."
    ),
    CONMED_RISPERIDONE = list(
      description = "Concomitant risperidone (Yes = 1)",
      units = "(binary)",
      type = "binary",
      notes = "Significant univariately (OR 2.428, Table 4) but not retained in the multivariable model."
    ),
    CONMED_PAROXETINE = list(
      description = "Concomitant paroxetine (CYP2D6 inhibitor; Yes = 1)",
      units = "(binary)",
      type = "binary",
      notes = "Forced into the multivariable model a priori and not retained."
    ),
    CONMED_FLUVOXAMINE = list(
      description = "Concomitant fluvoxamine (Yes = 1)",
      units = "(binary)",
      type = "binary",
      notes = "Forced into the multivariable model a priori and not retained."
    ),
    CONMED_CITALOPRAM = list(
      description = "Concomitant citalopram (Yes = 1)",
      units = "(binary)",
      type = "binary",
      notes = "Forced into the multivariable model a priori and not retained."
    ),
    FORM_ARI = list(
      description = "Aripiprazole dosage form (conventional tablet reference; orally disintegrating tablet and oral film as dummy variables)",
      units = "(categorical)",
      type = "categorical",
      notes = "Significant univariately (ODT OR 0.3281, film OR 0.2423, Table 4) but not retained in the multivariable model; the paper reports no interaction of dosage form with dose or valproate (all P > 0.05)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_observations = 409L,
    n_studies = 1L,
    n_events = 94L,
    age_range = "18-76 years, median 32.0 (IQR 25.0-43.25) (He 2026 Results and Table 1)",
    weight_range = "BMI 14.17-46.99 kg/m^2, median 23.53 (IQR 20.06-26.88); body weight not reported (Table 1)",
    sex_female_pct = 74.82,
    race_ethnicity = c(Asian = 100),
    disease_state = "Hospitalised adults with schizophrenia (ICD-10 or DSM-5) on once-daily oral aripiprazole at steady state (at least 14 days on a fixed dose), adherence confirmed from nursing administration records.",
    dose_range = "Oral aripiprazole 5-30 mg once daily, median 10 (IQR 10-20) mg/day; conventional tablets 65.3%, orally disintegrating tablets 26.7%, oral film 8.1% of samples (Table 1). Treatment duration 14-86 days, median 22.",
    regions = "China (Xi'an Mental Health Center, single centre, January 2023 to March 2026)",
    notes = paste(
      "Unit of analysis is the TDM sample, not the patient: a patient could",
      "contribute several samples when the concomitant regimen changed, and the",
      "paper does not report the number of distinct patients. 94 of 409 samples",
      "(22.98%) were below 150 ng/mL. Samples above 500 ng/mL, with",
      "undetectable concentrations, from overdose, or with missed doses were",
      "excluded, as were 5 outliers (beyond 1.5 IQR). Total concentration =",
      "aripiprazole + dehydroaripiprazole by HPLC-MS/MS (LLOQ 28.69 and 27.14",
      "ng/mL), sampled 12-24 h after the last dose. 31.8% of samples were on",
      "concomitant valproate; 17 samples were on aripiprazole monotherapy."
    )
  )

  ini({
    # ==================================================================
    # He 2026 Results, 'Factors Influencing the Subtherapeutic
    # Concentrations: Multivariate Logistic Regression Analysis':
    #
    #   logit(P) = 3.825 + 1.367 x Gender - 0.645 x Daily dose
    #              + 1.472 x Valproate
    #
    # with Gender male = 1 / female = 0, Daily dose in mg/day
    # (continuous) and Valproate yes = 1 / no = 0 (Table 3). Each
    # coefficient is confirmed by its printed odds ratio (abstract and
    # Results). Both columns are rounded to 3 decimals independently,
    # so the test is an interval one: a real b exists with
    # round(b, 3) == coefficient AND round(exp(b), 3) == OR for all
    # three (e.g. b in [-0.6453, -0.6450] for the dose row, whose
    # exp(-0.645) = 0.5247 while ln(0.525) = -0.6444).
    # Covariates are NOT centred; the intercept is the logit for a
    # female patient without valproate extrapolated to 0 mg/day.
    # ==================================================================
    logit_ref <- 3.825; label("Logit of P(total aripiprazole < 150 ng/mL) for a female patient without valproate at 0 mg/day (unitless)") # He 2026 Results, logistic regression equation, constant 3.825

    cov_sexm_logit <- 1.367; label("Log-odds of a subtherapeutic total concentration for male vs female sex (unitless)") # He 2026 Results equation 1.367 x Gender; OR 3.922 (95% CI 1.732-9.169), P = 0.0012
    cov_dose_ari_logit <- -0.645; label("Log-odds of a subtherapeutic total concentration per 1 mg/day increase in daily aripiprazole dose (1/(mg/day))") # He 2026 Results equation -0.645 x Daily dose; OR 0.525 (95% CI 0.444-0.608), P < 0.001
    cov_conmed_vpa_logit <- 1.472; label("Log-odds of a subtherapeutic total concentration with vs without concomitant valproate (unitless)") # He 2026 Results equation 1.472 x Valproate; OR 4.360 (95% CI 2.013-9.883), P < 0.001

    # ----- No between-subject variability, no residual error -----
    # The source is an ordinary binary logistic regression (SPSS / R
    # rms); a Bernoulli likelihood has no sigma and no random effects
    # were estimated. The tiny fixed additive residual exists only so
    # rxode2 has an error model to attach to the typical-value
    # probability; it is NOT a published quantity.
    addSd_prob_subtherapeutic <- fixed(0.001); label("Placeholder additive residual SD on the typical-value probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # He 2026 codes Gender male = 1; SEXF is 1 for female, so the male
    # indicator is (1 - SEXF).
    logit_subtherapeutic <- logit_ref +
      cov_sexm_logit * (1 - SEXF) +
      cov_dose_ari_logit * DOSE_ARI_MGD +
      cov_conmed_vpa_logit * CONMED_VPA

    prob_subtherapeutic <- expit(logit_subtherapeutic)

    prob_subtherapeutic ~ add(addSd_prob_subtherapeutic)
  })
}
