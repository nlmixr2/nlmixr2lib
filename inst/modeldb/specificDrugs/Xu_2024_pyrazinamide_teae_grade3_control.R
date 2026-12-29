Xu_2024_pyrazinamide_teae_grade3_control <- function() {
  description <- paste(
    "Logistic-regression exposure-safety model for the probability of any",
    "grade 3 or higher adverse event during treatment as a function of the",
    "individual steady-state pyrazinamide AUC, in participants with",
    "drug-susceptible pulmonary tuberculosis on the 6-month control regimen",
    "(isoniazid, rifampicin, pyrazinamide, ethambutol) of TBTC Study 31 /",
    "ACTG A5349 (Xu 2024, n = 731). The age-adjusted odds ratio is 1.39 per",
    "100 mg*h/L. The intercept is not printed: it is anchored on the paper's",
    "statement that an AUCss of 355 mg*h/L corresponds to an 18% probability,",
    "which reproduces the plotted curve of Figure 5A. The age term of the",
    "adjusted regression is not reported and is not encoded. No PK layer:",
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
    "Odds ratio from Results and data supplement Tables E5 / E6; intercept",
    "anchored on the Results statement for the therapeutic-window upper",
    "bound (Figure 5A).",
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
        "Control-arm median 323 (range 165-1053) mg*h/L (Table E4)."
      ),
      source_name = "Pyrazinamide AUCss"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 731L,
    n_studies = 1L,
    n_events = 129L,
    age_range = "13-77 years",
    age_median = "31 years",
    weight_range = "40-122 kg",
    weight_median = "53 kg",
    sex_female_pct = 29,
    race_ethnicity = c(Black = 72, Asian = 12, `Mixed/multiracial` = 15, White = 1.6),
    disease_state = "Drug-susceptible pulmonary tuberculosis; 6-month control regimen.",
    dose_range = "Pyrazinamide 1000, 1500 or 2000 mg once daily by weight band for 8 weeks, fasting, with isoniazid, rifampicin and ethambutol.",
    regions = "International multicentre trial; 74% of control-arm participants at sub-Saharan African sites.",
    notes = paste(
      "Control-arm safety population with pyrazinamide PK (Table E4,",
      "n = 731). Outcome: any grade 3 or higher adverse event during",
      "treatment and up to 14 days after treatment discontinuation; observed",
      "in 17.65% (129/731) (Table E6). Regression fitted with the R stats",
      "package, adjusted for age."
    )
  )

  ini({
    # logit(P) = logit_ref + cov_auc_logit * (AUCss - 355) / 100.
    # Anchor: Results 'pyrazinamide AUCss at 355 mg*h/L (95% CI, 303-414
    # mg*h/L) was associated with 18% probability of grade 3 or higher
    # adverse events'; with the printed odds ratio the curve matches the
    # digitised Figure 5A red line (0.086 at 100 and 0.48 at 790 mg*h/L).
    logit_ref <- -1.516347; label("Logit of the probability of a grade >= 3 adverse event at AUCss = 355 mg*h/L (unitless)") # Results / Figure 5A: AUCss 355 mg*h/L associated with 18% probability, logit(0.18) = -1.516347; intercept not printed
    cov_auc_logit <- log(1.39); label("Log odds ratio of a grade >= 3 adverse event per 100 mg*h/L increase in AUCss (unitless)") # Table E6: adjusted OR = 1.39 (95% CI 1.16-1.67) per 100 mg*h/L, P < 0.001

    # Bernoulli likelihood in the source; the additive residual below is a
    # placeholder so rxode2 has an error model to attach to the probability.
    addSd_prob_teae_grade3 <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_teae_grade3 <- logit_ref + cov_auc_logit * (AUC_PYRAZINAMIDE - 355) / 100
    prob_teae_grade3 <- expit(logit_teae_grade3)
    prob_teae_grade3 ~ add(addSd_prob_teae_grade3)
  })
}
