FDA_2022_upadacitinib_wpnrs4 <- function() {
  description <- paste0(
    "Landmark logistic exposure-response model for the probability of a ",
    "4-point or greater improvement from baseline in the Worst Pruritus NRS ",
    "at week 16 in adolescents and adults with moderate-to-severe atopic ",
    "dermatitis on upadacitinib monotherapy or placebo (sponsor model ",
    "reviewed by FDA for NDA 211675 S-004). The logit is an intercept, ",
    "shifted linearly by age (centred at the 31-year median), plus a sigmoid ",
    "Emax function of the steady-state average upadacitinib concentration ",
    "CAV (0 for placebo). No between-subject variability. Companion models: ",
    "FDA_2022_upadacitinib (population PK that supplies CAV) and the other ",
    "FDA_2022_upadacitinib_* exposure-response endpoints."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research. RINVOQ (upadacitinib) extended-release tablets, NDA 211675",
    "Supplement 4 (S-004; atopic dermatitis). NDA/BLA Multi-disciplinary",
    "Review and Evaluation, Section 18.4.2 'Exposure-response analysis for",
    "efficacy' (Tables 95-97; sponsor report R&D/20/0642). Review completed",
    "2022-01-13; approval 2022-01-14.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2024/211675Orig1s004.pdf",
    sep = " "
  )
  vignette <- "FDA_2022_upadacitinib"
  units <- list(
    time = "n/a (static week-16 landmark logistic regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_wpnrs_improve4 (probability of a >= 4-point Worst Pruritus NRS improvement at week 16, 0-1; not a drug concentration)"
  )

  covariateData <- list(
    CAV = list(
      description = "Steady-state average upadacitinib plasma concentration over the once-daily dosing interval.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Computed from the empirical Bayes PK parameters of the final population PK model (FDA_2022_upadacitinib); placebo subjects enter with CAV = 0, so the intercept is the placebo logit at the median age. Table 94 medians in adults with AD: 14.6 ng/mL (15 mg QD) and 29.0 ng/mL (30 mg QD).",
      source_name = "Cavg"
    ),
    AGE = list(
      description = "Baseline age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Linear shift of the logit intercept centred at the 31-year median ",
        "of the monotherapy set: + 0.0192 * (AGE - 31). The review prints ",
        "the coefficient (Table 96 'Age on intercept' = 0.0192) but neither ",
        "the equation nor the centring value. Centred at the median, the ",
        "placebo response is about 10%, matching Table 97; uncentred it is ",
        "about 16%. Table 95: median 31.0, range 12.0-75.0 years."
      ),
      source_name = "Age (years)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1094L,
    n_studies = 3L,
    age_range = "12-75 years (median 31.0; mean 35.4, SD 16.0)",
    weight_range = "37.0-175 kg (median 74.0; mean 76.4, SD 19.4)",
    sex_female_pct = 45,
    race_ethnicity = c(White = 69, Black = 9, Asian = 19, `Other/Multiple` = 3),
    disease_state = "Moderate-to-severe atopic dermatitis; 10% adolescents; baseline EASI median 25.5 (range 16.0-72.0); baseline vIGA-AD 3 in 53%, 4 in 47%",
    dose_range = "Placebo or extended-release upadacitinib monotherapy 15 or 30 mg QD (phase 2b also 7.5 mg QD) for 16 weeks",
    regions = "Multinational",
    notes = "Monotherapy exposure-response set (review Table 95, N = 1094): all subjects of phase 2b study M16-048, active-arm subjects with PK samples from phase 3 monotherapy studies M16-045 and M18-891, and all placebo subjects. The review does not print the number of subjects in the pruritus analysis; the phase 3 trials scored this endpoint in subjects with baseline Worst Pruritus NRS >= 4. One week-16 record per subject."
  )

  ini({
    logite0 <- -2.30
    label("Logit of the probability of a >= 4-point Worst Pruritus NRS improvement at week 16 on placebo at age 31 (unitless)") # Table 96 'Improvement in Worst Pruritus NRS >= 4' 'Intercept' = -2.30 (95% CI -2.58 to -2.02)
    lemax <- 0.890
    label("Log of the maximal logit increase of the pruritus response produced by upadacitinib (unitless)") # Table 96 pruritus 'Emax' = 0.890 (95% CI 0.712 to 1.07), on the logarithmic scale per Table 98 footnote a
    lec50 <- log(7.62)
    label("Upadacitinib CAV producing half the maximal logit increase (ng/mL)") # Table 96 pruritus 'EC50 (ng/mL)' = 7.62 (95% CI 5.45 to 10.7)
    hill <- 3.21
    label("Hill coefficient of the concentration-response sigmoid (unitless)") # Table 96 pruritus 'Hill Factor' = 3.21 (95% CI 0.0168 to 6.40)
    cov_age_logite0 <- 0.0192
    label("Linear change in the logit intercept per year of age (1/year)") # Table 96 pruritus 'Age on intercept' = 0.0192 (95% CI 0.00993 to 0.0286)

    addSd_prob_wpnrs_improve4 <- fixed(0.001)
    label("Placeholder additive residual SD on prob_wpnrs_improve4; not from the source (unitless)") # not from source; Bernoulli likelihood, see vignette Assumptions and deviations
  })

  model({
    # Centring value: Table 95 median age of the monotherapy set.
    ref_age <- 31
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    logit_wpnrs_improve4 <- logite0 + cov_age_logite0 * (AGE - ref_age) +
      emax * CAV^hill / (CAV^hill + ec50^hill)
    prob_wpnrs_improve4 <- expit(logit_wpnrs_improve4)
    prob_wpnrs_improve4 ~ add(addSd_prob_wpnrs_improve4)
  })
}
