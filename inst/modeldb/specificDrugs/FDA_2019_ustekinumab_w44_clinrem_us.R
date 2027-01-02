FDA_2019_ustekinumab_w44_clinrem_us <- function() {
  description <- paste(
    "Logistic Emax exposure-response model for clinical remission (U.S. definition)",
    "at maintenance Week 44 versus the steady-state ustekinumab trough",
    "concentration in induction responders with ulcerative colitis (UNIFI",
    "maintenance, N = 521), fitted by the Applicant (Janssen Biotech, Inc.) and reported in the FDA",
    "Multidisciplinary Review for BLA 761044 Supplement 3 (2019-10-18), Table 38.",
    "Remission at maintenance randomization shifts the intercept.",
    "Typical-value model with no random effects; exposure enters as the",
    "CTROUGH covariate."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "NDA/BLA Multidisciplinary Review and Evaluation: BLA 761044 Supplement 3",
    "(SUPPL-3), STELARA (ustekinumab), moderately to severely active ulcerative",
    "colitis. Reference ID 4507725; decision date October 18, 2019.",
    "Section 15.3.1.1.2, Table 38 (p. 151), U.S. definition row, citing the Applicant's Population PK-PD Report, Table 19.",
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
    concentration = "prob_clinrem (probability of clinical remission (U.S. definition) at maintenance Week 44, 0-1; not a drug concentration)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Steady-state serum ustekinumab trough concentration in maintenance",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Steady-state trough concentration before maintenance Week 44, predicted",
        "for each patient by the Applicant's population PK model",
        "(modellib('FDA_2019_ustekinumab')); 0 for placebo. Medians 0.906 ug/mL",
        "(90 mg SC q12w) and 2.82 ug/mL (90 mg SC q8w) (FDA review Table 33).",
        "Enters the logit through an Emax function, uncentred."
      ),
      source_name = "CSS"
    ),
    CLINICAL_REMISSION_BL = list(
      description = "Clinical remission at maintenance randomization (maintenance Week 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not in remission at randomization)",
      notes = paste(
        "Remission status at randomization into the maintenance study, which",
        "the protocol stratified on using the global definition of clinical",
        "remission (FDA review, protocol amendment of July 14, 2015)."
      ),
      source_name = "RMRAN"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 521L,
    n_studies = 1L,
    disease_state = "Ustekinumab induction responders with ulcerative colitis randomized into the UNIFI maintenance study (CNTO1275UCO3001)",
    dose_range = "Placebo, 90 mg SC every 12 weeks or 90 mg SC every 8 weeks after IV induction",
    notes = paste(
      "Maintenance Week 44 analysis set of 521 randomized responders",
      "(placebo 175, 90 mg q12w 171, 90 mg q8w 175; FDA review Table 33).",
      "Placebo patients enter with zero concentration.",
      "Outcome: clinical remission (U.S. definition: absolute stool number <= 3, Mayo rectal-bleeding subscore 0 and Mayo endoscopy subscore 0 or 1, a score of 1 including friability)."
    )
  )

  ini({
    # FDA review Table 38 (p. 151), U.S. definition row: logit(P) = Intercept + RMRAN + Emax * C / (EC50 + C).
    # The subgroup not in remission at randomization is the reference.
    logite0 <- -1.63
    label("Logit of clinical remission at Week 44 at zero concentration, not in remission at randomization (unitless)") # Table 38 US 'Intercept' = -1.63 (RSE 12%)
    cov_clinical_remission_bl_clinrem <- 1.21
    label("Log-odds shift for patients in clinical remission at maintenance randomization (unitless)") # Table 38 US 'RMRAN* on Intercept' = 1.21 (RSE 17%)
    emax_clinrem <- 1.37
    label("Maximum ustekinumab effect on the clinical remission logit (unitless)") # Table 38 US 'Emax' = 1.37 (RSE 22%)
    lec50_clinrem <- log(0.589)
    label("Log of the steady-state trough concentration giving half the maximum effect (ug/mL)") # Table 38 US 'EC50' = 0.589 (RSE 61%)

    # The source maximises a Bernoulli likelihood on a 0/1 outcome; this
    # placeholder residual only lets nlmixr2 accept the model for simulation.
    addSd_prob_clinrem <- fixed(0.001)
    label("Placeholder additive residual SD on prob_clinrem; not from the source (unitless)")
  })

  model({
    drug <- emax_clinrem * CTROUGH / (exp(lec50_clinrem) + CTROUGH)
    logit_clinrem <- logite0 +
      cov_clinical_remission_bl_clinrem * CLINICAL_REMISSION_BL +
      drug
    prob_clinrem <- expit(logit_clinrem)
    prob_clinrem ~ add(addSd_prob_clinrem)
  })
}
