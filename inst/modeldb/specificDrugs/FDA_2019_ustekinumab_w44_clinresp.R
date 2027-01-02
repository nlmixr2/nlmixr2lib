FDA_2019_ustekinumab_w44_clinresp <- function() {
  description <- paste(
    "Logistic Emax exposure-response model for clinical response at",
    "maintenance Week 44 versus the steady-state ustekinumab trough",
    "concentration in induction responders with ulcerative colitis (UNIFI",
    "maintenance, N = 521), fitted by the Applicant (Janssen Biotech, Inc.)",
    "and reported in the FDA Multidisciplinary Review for BLA 761044",
    "Supplement 3 (2019-10-18), Table 39. Prior biologic failure shifts the",
    "intercept. Typical-value model with no random effects; exposure enters",
    "as the CTROUGH covariate."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "NDA/BLA Multidisciplinary Review and Evaluation: BLA 761044 Supplement 3",
    "(SUPPL-3), STELARA (ustekinumab), moderately to severely active ulcerative",
    "colitis. Reference ID 4507725; decision date October 18, 2019.",
    "Section 15.3.1.1.2, Table 39 (p. 151), citing the Applicant's Population PK-PD Report, Table 24.",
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
    concentration = "prob_clinresp (probability of clinical response at maintenance Week 44, 0-1; not a drug concentration)"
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
    BIOLOGIC_IR = list(
      description = "Prior biologic failure (inadequate response to or intolerance of TNF antagonists or vedolizumab)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (biologic non-failure)",
      notes = paste(
        "The source takes the biologic NON-failure subgroup as the reference,",
        "so the printed FBIO coefficient applies to BIOLOGIC_IR = 1 directly."
      ),
      source_name = "FBIO"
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
      "Outcome: maintenance of clinical response (decrease from induction baseline in the Mayo score by >= 30% and >= 3 points, with a decrease in the rectal-bleeding subscore >= 1 or a rectal-bleeding subscore of 0 or 1)."
    )
  )

  ini({
    # FDA review Table 39 (p. 151): logit(P) = Intercept + FBIO + Emax * C / (EC50 + C).
    # Footnote: 'The subgroup of biologic non-failure subjects was treated as the reference group.'
    logite0 <- 0.248
    label("Logit of clinical response at Week 44 at zero concentration, biologic non-failure patient (unitless)") # Table 39 'Intercept' = 0.248 (RSE 72%)
    cov_biologic_ir_clinresp <- -0.706
    label("Log-odds shift for biologic-failure patients (unitless)") # Table 39 'FBIO on Intercept' = -0.706 (RSE 28%)
    emax_clinresp <- 1.6
    label("Maximum ustekinumab effect on the clinical response logit (unitless)") # Table 39 'Emax' = 1.6 (RSE 19%)
    lec50_clinresp <- log(0.374)
    label("Log of the steady-state trough concentration giving half the maximum effect (ug/mL)") # Table 39 'EC50' = 0.374 (RSE 58%)

    # The source maximises a Bernoulli likelihood on a 0/1 outcome; this
    # placeholder residual only lets nlmixr2 accept the model for simulation.
    addSd_prob_clinresp <- fixed(0.001)
    label("Placeholder additive residual SD on prob_clinresp; not from the source (unitless)")
  })

  model({
    drug <- emax_clinresp * CTROUGH / (exp(lec50_clinresp) + CTROUGH)
    logit_clinresp <- logite0 +
      cov_biologic_ir_clinresp * BIOLOGIC_IR +
      drug
    prob_clinresp <- expit(logit_clinresp)
    prob_clinresp ~ add(addSd_prob_clinresp)
  })
}
