FDA_2006_celecoxib_er_dose <- function() {
  description <- paste(
    "Longitudinal mixed-effects logistic dose-response model for the",
    "probability of a JRA-30 Definition of Improvement response (ACR Pedi 30)",
    "in children with juvenile rheumatoid arthritis treated with celecoxib",
    "oral suspension 3 or 6 mg/kg BID, fitted by the sponsor (Pfizer) and",
    "reviewed in the FDA Clinical Pharmacology Review for NDA 20-998 SE5-021",
    "(2006); E-R Model 8. The logit is an exponential time effect running from",
    "an intercept at week 0 to an asymptote, plus a linear slope in the",
    "administered celecoxib dose (mg per BID administration), plus a",
    "subject-level random effect on the logit. Time is the nominal visit week.",
    "The review describes the analysis as exploratory (no placebo arm; dose",
    "and age correlated).",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Clinical Pharmacology Review (with appended Pharmacometrics",
    "Review) for Celebrex (celecoxib) capsules, NDA 20-998 SUPPL-21 (SE5-021),",
    "pediatric exclusivity submission for juvenile rheumatoid arthritis;",
    "reviewers S. C. Nallani and A. Bhattaram, signed 2006-11-22; action date",
    "2006-12-15. E-R model equations PDF p. 52 (document p. 81); estimates",
    "'Summary of Base E-R Model Building Steps for % Responders', Model 8,",
    "PDF p. 59 (document p. 88).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020998s021_celecoxib_Celebrex-ClinPharmRev.pdf",
    sep = " "
  )
  vignette <- "FDA_2006_celecoxib"
  paper_specific_parameters <- c("lkplacebo", "logite_inf")
  units <- list(
    time = "week",
    dosing = "mg",
    concentration = "prob_acrpedi30 (probability of a JRA-30 DOI response, 0-1; not a drug concentration)"
  )
  paper_specific_etas <- c("etalogit")

  covariateData <- list(
    DOSE_CELECOXIB_MG = list(
      description = "Celecoxib dose per BID administration",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The fixed weight-band suspension dose of the subject (25, 50, 75, 100,",
        "150, 200 or 300 mg BID; PDF p. 3). The slope is per mg dose (table",
        "footnote, PDF p. 59). The review simulated doses 25-300 mg."
      ),
      source_name = "DRG (dose, mg)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 152L,
    n_studies = 1L,
    age_range = "2.0-16.9 years (median 11.1-11.3)",
    weight_range = "10.6-92.7 kg (median 35.9-37.3)",
    sex_female_pct = 71.1,
    race_ethnicity = "White 54.6%, Black 9.2%, Asian 2.6%, not listed 33.6%",
    disease_state = "Juvenile rheumatoid arthritis (pauciarticular or polyarticular course)",
    dose_range = "Celecoxib oral suspension 3 or 6 mg/kg BID as fixed weight-band doses of 25-300 mg BID",
    regions = "Not stated in the review",
    notes = paste(
      "570 binary JRA-30 DOI observations at Weeks 2, 4, 8 and 12 (observed,",
      "not last observation carried forward): 73 subjects (274 observations)",
      "on 3 mg/kg BID and 79 subjects (296 observations) on 6 mg/kg BID of",
      "study N49-01-02-195 (PDF p. 50). Laplacian estimation in NONMEM."
    )
  )

  ini({
    # 'Summary of Base E-R Model Building Steps for % Responders', PDF p. 59,
    # Model 8 (Exponential time effect + dose).
    logite0 <- -3.08; label("Logit of response at week 0 without drug effect (unitless)") # PDF p. 59: Model 8 theta1 -3.08 (RSE 47.7%)
    logite_inf <- 1.39; label("Asymptotic logit of response at late times without drug effect (unitless)") # PDF p. 59: Model 8 theta2 1.39 (RSE 52.2%)
    lkplacebo <- log(0.253); label("First-order rate constant of the time effect (1/week)") # PDF p. 59: Model 8 theta3 0.253 (RSE 68.4%)
    cov_dose_logit <- 0.006; label("Change in logit per mg of celecoxib dose (unitless)") # PDF p. 59: Model 8 theta4 0.006 (RSE 44.3%), per mg dose

    etalogit ~ 3.09 # PDF p. 59: Model 8 omega^2 3.09 (variance of the subject random effect on the logit)

    # Placeholder residual: the source likelihood is Bernoulli.
    addSd_prob_acrpedi30 <- fixed(0.001); label("Placeholder additive residual SD on prob_acrpedi30; not from source (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    kplacebo <- exp(lkplacebo)
    # PDF p. 52: lambda = theta2 + (theta1 - theta2) * exp(-theta3 * t)
    #   + theta4 * DRG + eta
    logit_acrpedi30 <- logite_inf + (logite0 - logite_inf) * exp(-kplacebo * time) +
      cov_dose_logit * DOSE_CELECOXIB_MG + etalogit

    prob_acrpedi30 <- expit(logit_acrpedi30)
    prob_acrpedi30 ~ add(addSd_prob_acrpedi30)
  })
}
