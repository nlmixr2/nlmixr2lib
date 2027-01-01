FDA_2006_celecoxib_er_auc <- function() {
  description <- paste(
    "Longitudinal mixed-effects logistic exposure-response model for the",
    "probability of a JRA-30 Definition of Improvement response (ACR Pedi 30)",
    "in children with juvenile rheumatoid arthritis treated with celecoxib",
    "oral suspension 3 or 6 mg/kg BID, fitted by the sponsor (Pfizer) and",
    "reviewed in the FDA Clinical Pharmacology Review for NDA 20-998 SE5-021",
    "(2006); E-R Model 7. The logit is an exponential time effect running from",
    "an intercept at week 0 to an asymptote, plus a linear slope in the",
    "typical-individual steady-state AUC(0-12) predicted by the final PK model",
    "(FDA_2006_celecoxib_pk), plus a subject-level random effect on the logit.",
    "Time is the nominal visit week. The review describes the analysis as",
    "exploratory (no placebo arm; dose and age correlated).",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Clinical Pharmacology Review (with appended Pharmacometrics",
    "Review) for Celebrex (celecoxib) capsules, NDA 20-998 SUPPL-21 (SE5-021),",
    "pediatric exclusivity submission for juvenile rheumatoid arthritis;",
    "reviewers S. C. Nallani and A. Bhattaram, signed 2006-11-22; action date",
    "2006-12-15. E-R model equations PDF p. 52 (document p. 81); estimates",
    "'Summary of Base E-R Model Building Steps for % Responders', Model 7,",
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
    AUC_CELECOXIB = list(
      description = "Typical-individual steady-state celecoxib AUC over the 12 h BID dosing interval",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Typical-individual AUC(0-12) = dose / (typical CL/F for the subject's",
        "weight and sex) from the final PK model (FDA_2006_celecoxib_pk),",
        "assumed constant from Week 2 to Week 12 (PDF p. 53). Units of the",
        "slope are per ug*h/mL (table footnote, PDF p. 59), so ng*h/mL values",
        "divide by 1000. The review simulated the range 0.894-7.458 ug*h/mL."
      ),
      source_name = "Typical AUC(0-12)"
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
    # Model 7 (Exponential time effect + typical AUC(0-12)).
    logite0 <- -3.17; label("Logit of response at week 0 without drug effect (unitless)") # PDF p. 59: Model 7 theta1 -3.17 (RSE 47.3%)
    logite_inf <- 1.3; label("Asymptotic logit of response at late times without drug effect (unitless)") # PDF p. 59: Model 7 theta2 1.3 (RSE 60.5%)
    lkplacebo <- log(0.253); label("First-order rate constant of the time effect (1/week)") # PDF p. 59: Model 7 theta3 0.253 (RSE 68.4%)
    cov_auc_logit <- 0.253; label("Change in logit per ug*h/mL of typical AUC(0-12) (unitless)") # PDF p. 59: Model 7 theta4 0.253 (RSE 53.4%), per ug*h/mL typical AUC(0-12)

    etalogit ~ 3.14 # PDF p. 59: Model 7 omega^2 3.14 (variance of the subject random effect on the logit)

    # Placeholder residual: the source likelihood is Bernoulli.
    addSd_prob_acrpedi30 <- fixed(0.001); label("Placeholder additive residual SD on prob_acrpedi30; not from source (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    kplacebo <- exp(lkplacebo)
    # PDF p. 52: lambda = theta2 + (theta1 - theta2) * exp(-theta3 * t)
    #   + theta4 * DRG + eta
    logit_acrpedi30 <- logite_inf + (logite0 - logite_inf) * exp(-kplacebo * time) +
      cov_auc_logit * AUC_CELECOXIB + etalogit

    prob_acrpedi30 <- expit(logit_acrpedi30)
    prob_acrpedi30 ~ add(addSd_prob_acrpedi30)
  })
}
