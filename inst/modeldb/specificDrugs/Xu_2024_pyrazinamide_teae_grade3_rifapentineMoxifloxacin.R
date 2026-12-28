Xu_2024_pyrazinamide_teae_grade3_rifapentineMoxifloxacin <- function() {
  description <- paste(
    "Logistic-regression exposure-safety model for the probability of any",
    "grade 3 or higher adverse event during treatment as a function of the",
    "individual steady-state pyrazinamide AUC and age, in participants with",
    "drug-susceptible pulmonary tuberculosis on the 4-month",
    "rifapentine-moxifloxacin regimen (isoniazid, rifapentine, pyrazinamide,",
    "moxifloxacin) of TBTC Study 31 / ACTG A5349 (Xu 2024, n = 763).",
    "Multivariable odds ratios 1.22 per 100 mg*h/L AUCss and 1.19 per",
    "10 years of age. The intercept is not printed: it is anchored on the",
    "paper's statement that an AUCss of 349 mg*h/L corresponds to an 18%",
    "probability, taken at the median age of 31 years. No PK layer:",
    "AUC_PYRAZINAMIDE is a data column (see modellib('Xu_2024_pyrazinamide')).",
    sep = " "
  )
  reference <- paste(
    "Xu AY, Velasquez GE, Zhang N, Chang VK, Phillips PPJ, Nahid P, Dorman SE,",
    "Kurbatova EV, Whitworth WC, Sizemore E, Bryant K, Carr W, Brown NE,",
    "Engle ML, Nhung NV, Nsubuga P, Diacon A, Dooley KE, Chaisson RE,",
    "Swindells S, Savic RM.",
    "Pyrazinamide Safety, Efficacy, and Dosing for Treating Drug-Susceptible",
    "Pulmonary Tuberculosis: A Phase 3, Randomized Controlled Clinical Trial.",
    "Am J Respir Crit Care Med. 2024;210(11):1358-1369.",
    "doi:10.1164/rccm.202401-0165OC.",
    "Odds ratios from data supplement Table E5 (multivariable, primary",
    "analysis); intercept anchored on the Results statement for the",
    "therapeutic-window upper bound (Figure 5B).",
    sep = " "
  )
  vignette <- "Xu_2024_pyrazinamide"
  units <- list(
    time = "n/a (static landmark exposure-safety regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_PYRAZINAMIDE covariate column)",
    concentration = "prob_teae_grade3 (probability of any grade >= 3 adverse event during treatment, 0-1; also logit_teae_grade3)"
  )

  covariateData <- list(
    AUC_PYRAZINAMIDE = list(
      description = "Individual steady-state pyrazinamide plasma AUC over the 24 h dosing interval (AUCss), from the companion population PK model.",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Empirical-Bayes AUCss from the final S31/A5349 population PK model,",
        "i.e. F * DOSE / CL for the subject; computable from",
        "modellib('Xu_2024_pyrazinamide'). Enters linearly per 100 mg*h/L.",
        "Rifapentine-moxifloxacin arm median 327 (range 165-951) mg*h/L",
        "(Table E4)."
      ),
      source_name = "Pyrazinamide AUCss"
    ),
    AGE = list(
      description = "Age at baseline.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear on the logit per 10 years (Table E5, multivariable OR 1.19).",
        "Centred at the arm median of 31 years (Table E4) so that the",
        "intercept anchor (18% at AUCss 349 mg*h/L) applies to a",
        "median-aged participant; the paper does not state the age at which",
        "its anchor and Figure 5B are evaluated."
      ),
      source_name = "Age"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 763L,
    n_studies = 1L,
    n_events = 139L,
    age_range = "14-72 years",
    age_median = "31 years",
    weight_range = "40-118 kg",
    weight_median = "53 kg",
    sex_female_pct = 29,
    race_ethnicity = c(Black = 70, Asian = 12, `Mixed/multiracial` = 17, White = 1.6),
    disease_state = "Drug-susceptible pulmonary tuberculosis; 4-month rifapentine-moxifloxacin regimen.",
    dose_range = "Pyrazinamide 1000, 1500 or 2000 mg once daily by weight band for 8 weeks, after food, with isoniazid, rifapentine and moxifloxacin.",
    regions = "International multicentre trial; 74% of arm participants at sub-Saharan African sites.",
    notes = paste(
      "Rifapentine-moxifloxacin arm safety population with pyrazinamide PK",
      "(Table E4, n = 763). Outcome: any grade 3 or higher adverse event",
      "during treatment and up to 14 days after treatment discontinuation;",
      "observed in 18.22% (139/763) (Table E8). Regression fitted with the R",
      "stats package; age was the only other multivariable predictor."
    )
  )

  ini({
    # logit(P) = logit_ref + cov_auc_logit * (AUCss - 349) / 100
    #            + cov_age_logit * (AGE - 31) / 10.
    # Anchor: Results 'In the 4-month rifapentine-moxifloxacin regimen,
    # pyrazinamide AUCss at 349 mg*h/L (95% CI, 299-405 mg*h/L) was
    # associated with 18% probability of grade 3 or higher adverse events'.
    logit_ref <- -1.516347; label("Logit of the probability of a grade >= 3 adverse event at AUCss = 349 mg*h/L and age 31 years (unitless)") # Results: AUCss 349 mg*h/L associated with 18% probability, logit(0.18) = -1.516347; intercept not printed
    cov_auc_logit <- log(1.22); label("Log odds ratio of a grade >= 3 adverse event per 100 mg*h/L increase in AUCss (unitless)") # Table E5 multivariable: OR = 1.22 (95% CI 1.03-1.43) per 100 mg*h/L, P = 0.020
    cov_age_logit <- log(1.19); label("Log odds ratio of a grade >= 3 adverse event per 10-year increase in age (unitless)") # Table E5 multivariable: OR = 1.19 (95% CI 1.02-1.38) per 10 years, P = 0.027

    # Bernoulli likelihood in the source; the additive residual below is a
    # placeholder so rxode2 has an error model to attach to the probability.
    addSd_prob_teae_grade3 <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_teae_grade3 <- logit_ref +
      cov_auc_logit * (AUC_PYRAZINAMIDE - 349) / 100 +
      cov_age_logit * (AGE - 31) / 10
    prob_teae_grade3 <- expit(logit_teae_grade3)
    prob_teae_grade3 ~ add(addSd_prob_teae_grade3)
  })
}
