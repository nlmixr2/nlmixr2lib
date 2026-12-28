FDA_2022_upadacitinib_iga01 <- function() {
  description <- paste0(
    "Landmark logistic exposure-response model for the probability of a ",
    "vIGA-AD 0/1 response at week 16 in adolescents and adults with ",
    "moderate-to-severe atopic dermatitis on upadacitinib monotherapy or ",
    "placebo (sponsor model reviewed by FDA for NDA 211675 S-004; 1094 ",
    "subjects). The logit is an intercept plus a sigmoid Emax function of ",
    "the steady-state average upadacitinib concentration CAV (0 for placebo): ",
    "logit P = Int + Emax * CAV^hill / (CAV^hill + EC50^hill), with EC50 ",
    "increasing exponentially with atopic dermatitis disease duration ",
    "(centred at the 20-year median). No between-subject variability. ",
    "Companion models: FDA_2022_upadacitinib (population PK that supplies ",
    "CAV) and the other FDA_2022_upadacitinib_* exposure-response endpoints."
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
    concentration = "prob_iga01 (probability of a vIGA-AD 0/1 response at week 16, 0-1; not a drug concentration)"
  )

  covariateData <- list(
    CAV = list(
      description = "Steady-state average upadacitinib plasma concentration over the once-daily dosing interval.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Computed from the empirical Bayes PK parameters of the final population PK model (FDA_2022_upadacitinib); placebo subjects enter with CAV = 0, so the intercept is the placebo logit. Table 94 medians in adults with AD: 14.6 ng/mL (15 mg QD) and 29.0 ng/mL (30 mg QD).",
      source_name = "Cavg"
    ),
    T_DIAG_ATOPIC_DERMATITIS = list(
      description = "Atopic dermatitis disease duration at baseline (time since diagnosis).",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Exponential effect on EC50 centred at the 20-year median of the ",
        "monotherapy set: EC50 * exp(0.0195 * (T_DIAG_ATOPIC_DERMATITIS - 20)). ",
        "The review prints the coefficient (Table 96 'Disease Duration on ",
        "EC50' = 0.0195) but neither the equation nor the centring value; ",
        "the exponential form matches the log-scale estimation of EC50 and ",
        "reproduces the Table 97 simulated response rates, and an uncentred ",
        "effect does not. Table 95: median 20.0, range 0.0-74.0 years, ",
        "rounded to whole years."
      ),
      source_name = "Disease Duration at Baseline (years)"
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
    disease_state = "Moderate-to-severe atopic dermatitis; 10% adolescents; baseline EASI median 25.5 (range 16.0-72.0); baseline vIGA-AD 3 in 53%, 4 in 47%; disease duration median 20.0 years (range 0-74)",
    dose_range = "Placebo or extended-release upadacitinib monotherapy 15 or 30 mg QD (phase 2b also 7.5 mg QD) for 16 weeks",
    regions = "Multinational",
    notes = "Monotherapy exposure-response set (review Table 95): all subjects of phase 2b study M16-048, active-arm subjects with PK samples from phase 3 monotherapy studies M16-045 and M18-891, and all placebo subjects. One week-16 record per subject."
  )

  ini({
    logite0 <- -2.73
    label("Logit of the probability of a vIGA-AD 0/1 response at week 16 on placebo (unitless)") # Table 96 IGA 0/1 'Intercept' = -2.73 (95% CI -3.06 to -2.40)
    lemax <- 1.18
    label("Log of the maximal logit increase of the vIGA-AD 0/1 response produced by upadacitinib (unitless)") # Table 96 IGA 0/1 'Emax' = 1.18 (95% CI 0.992 to 1.36), on the logarithmic scale per Table 98 footnote a
    lec50 <- log(9.56)
    label("Upadacitinib CAV producing half the maximal logit increase at 20 years disease duration (ng/mL)") # Table 96 IGA 0/1 'EC50 (ng/mL)' = 9.56 (95% CI 7.30 to 12.5)
    hill <- 2.61
    label("Hill coefficient of the concentration-response sigmoid (unitless)") # Table 96 IGA 0/1 'Hill Factor' = 2.61 (95% CI 0.713 to 4.51)
    cov_t_diag_atopic_dermatitis_ec50 <- 0.0195
    label("Log-scale change in EC50 per year of atopic dermatitis disease duration (1/year)") # Table 96 IGA 0/1 'Disease Duration on EC50' = 0.0195 (95% CI 0.00955 to 0.0295)

    addSd_prob_iga01 <- fixed(0.001)
    label("Placeholder additive residual SD on prob_iga01; not from the source (unitless)") # not from source; Bernoulli likelihood, see vignette Assumptions and deviations
  })

  model({
    # Centring value: Table 95 median disease duration of the monotherapy set.
    ref_t_diag <- 20
    emax <- exp(lemax)
    ec50 <- exp(lec50 + cov_t_diag_atopic_dermatitis_ec50 * (T_DIAG_ATOPIC_DERMATITIS - ref_t_diag))
    logit_iga01 <- logite0 + emax * CAV^hill / (CAV^hill + ec50^hill)
    prob_iga01 <- expit(logit_iga01)
    prob_iga01 ~ add(addSd_prob_iga01)
  })
}
