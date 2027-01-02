FDA_2019_ustekinumab_w8_clinresp <- function() {
  description <- paste(
    "Logistic Emax exposure-response model for clinical response at",
    "induction Week 8 versus the Week-8 ustekinumab concentration in adults",
    "with moderately to severely active ulcerative colitis (UNIFI induction,",
    "N = 958), fitted by the Applicant (Janssen Biotech, Inc.) and reported",
    "in the FDA Multidisciplinary Review for BLA 761044 Supplement 3",
    "(2019-10-18), Table 36. No covariates were retained. Typical-value",
    "model with no random effects; exposure enters as the CTROUGH covariate."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "NDA/BLA Multidisciplinary Review and Evaluation: BLA 761044 Supplement 3",
    "(SUPPL-3), STELARA (ustekinumab), moderately to severely active ulcerative",
    "colitis. Reference ID 4507725; decision date October 18, 2019.",
    "Section 15.3.1.1.2, Table 36 (p. 148), citing the Applicant's Population PK-PD Report, Table 10.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2021/761044Orig1s003.pdf",
    "The Applicant's exposure-response analysis is published as Xu Y, Hu C,",
    "Chen Y, Miao X, Adedokun OJ, Xu Z, Sharma A, Zhou H. J Clin Pharmacol.",
    "2020;60(7):889-902. doi:10.1002/jcph.1582.",
    sep = " "
  )
  vignette <- "FDA_2019_ustekinumab"
  units <- list(
    time = "n/a (static landmark logistic regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "prob_clinresp (probability of clinical response at induction Week 8, 0-1; not a drug concentration)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Serum ustekinumab concentration at induction Week 8",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Trough concentration at induction Week 8 after the single IV induction",
        "dose at Week 0, predicted for each patient by the Applicant's population",
        "PK model (modellib('FDA_2019_ustekinumab')); 0 for placebo. Medians",
        "2.44 ug/mL (130 mg IV) and 7.52 ug/mL (~6 mg/kg IV) (FDA review Table 32).",
        "Enters the logit through an Emax function, uncentred."
      ),
      source_name = "C8"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 958L,
    n_studies = 1L,
    disease_state = "Moderately to severely active ulcerative colitis (UNIFI induction study CNTO1275UCO3001); about half with prior biologic failure",
    dose_range = "Placebo, 130 mg IV or weight-tiered ~6 mg/kg IV (260/390/520 mg) single induction dose at Week 0",
    notes = paste(
      "Induction Week 8 analysis set of 958 patients (placebo 319, 130 mg",
      "320, ~6 mg/kg 319; FDA review Table 32). Placebo patients enter with",
      "zero concentration.",
      "Outcome: clinical response (decrease from induction baseline in the Mayo score by >= 30% and >= 3 points, with a decrease in the rectal-bleeding subscore >= 1 or a rectal-bleeding subscore of 0 or 1)."
    )
  )

  ini({
    # FDA review Table 36 (p. 148): logit(P) = Intercept + Emax * C / (EC50 + C).
    logite0 <- -0.838
    label("Logit of clinical response at Week 8 at zero concentration (unitless)") # Table 36 'Intercept' = -0.838 (RSE 14%)
    emax_clinresp <- 2.63
    label("Maximum ustekinumab effect on the clinical response logit (unitless)") # Table 36 'Emax' = 2.63 (RSE 19%)
    lec50_clinresp <- log(5.02)
    label("Log of the Week-8 concentration giving half the maximum effect (ug/mL)") # Table 36 'EC50' = 5.02 (RSE 43%)

    # The source maximises a Bernoulli likelihood on a 0/1 outcome; this
    # placeholder residual only lets nlmixr2 accept the model for simulation.
    addSd_prob_clinresp <- fixed(0.001)
    label("Placeholder additive residual SD on prob_clinresp; not from the source (unitless)")
  })

  model({
    drug <- emax_clinresp * CTROUGH / (exp(lec50_clinresp) + CTROUGH)
    logit_clinresp <- logite0 +
      drug
    prob_clinresp <- expit(logit_clinresp)
    prob_clinresp ~ add(addSd_prob_clinresp)
  })
}
