FDA_2022_upadacitinib_iga0 <- function() {
  description <- paste0(
    "Landmark logistic exposure-response model for the probability of a ",
    "vIGA-AD 0 (clear) response at week 16 in adolescents and adults with ",
    "moderate-to-severe atopic dermatitis on upadacitinib monotherapy or ",
    "placebo (sponsor model reviewed by FDA for NDA 211675 S-004; 1094 ",
    "subjects). The logit is an intercept plus a hyperbolic Emax function of ",
    "the steady-state average upadacitinib concentration CAV (0 for placebo): ",
    "logit P = Int + Emax * CAV / (CAV + EC50). No covariates, no ",
    "between-subject variability. Companion models: FDA_2022_upadacitinib ",
    "(population PK that supplies CAV) and the other FDA_2022_upadacitinib_* ",
    "exposure-response endpoints."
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
    concentration = "prob_iga0 (probability of a vIGA-AD 0 response at week 16, 0-1; not a drug concentration)"
  )

  covariateData <- list(
    CAV = list(
      description = "Steady-state average upadacitinib plasma concentration over the once-daily dosing interval.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Computed from the empirical Bayes PK parameters of the final population PK model (FDA_2022_upadacitinib); placebo subjects enter with CAV = 0, so the intercept is the placebo logit. Table 94 medians in adults with AD: 14.6 ng/mL (15 mg QD) and 29.0 ng/mL (30 mg QD).",
      source_name = "Cavg"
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
    notes = "Monotherapy exposure-response set (review Table 95): all subjects of phase 2b study M16-048, active-arm subjects with PK samples from phase 3 monotherapy studies M16-045 and M18-891, and all placebo subjects. One week-16 record per subject."
  )

  ini({
    logite0 <- -4.35
    label("Logit of the probability of a vIGA-AD 0 response at week 16 on placebo (unitless)") # Table 96 IGA 0 'Intercept' = -4.35 (95% CI -5.05 to -3.64)
    lemax <- 1.51
    label("Log of the maximal logit increase of the vIGA-AD 0 response produced by upadacitinib (unitless)") # Table 96 IGA 0 'Emax' = 1.51 (95% CI 1.19 to 1.82), on the logarithmic scale per Table 98 footnote a
    lec50 <- log(12.70)
    label("Upadacitinib CAV producing half the maximal logit increase (ng/mL)") # Table 96 IGA 0 'EC50 (ng/mL)' = 12.70 (95% CI 4.83 to 33.3)

    addSd_prob_iga0 <- fixed(0.001)
    label("Placeholder additive residual SD on prob_iga0; not from the source (unitless)") # not from source; Bernoulli likelihood, see vignette Assumptions and deviations
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    logit_iga0 <- logite0 + emax * CAV / (CAV + ec50)
    prob_iga0 <- expit(logit_iga0)
    prob_iga0 ~ add(addSd_prob_iga0)
  })
}
