FDA_2019_ustekinumab_w44_endoimp <- function() {
  description <- paste(
    "Logistic Emax exposure-response model for endoscopic healing (Mayo",
    "endoscopy subscore 0 or 1) at maintenance Week 44 versus the",
    "steady-state ustekinumab trough concentration in induction responders",
    "with ulcerative colitis (UNIFI maintenance, N = 521), fitted by the",
    "Applicant (Janssen Biotech, Inc.) and reported in the FDA",
    "Multidisciplinary Review for BLA 761044 Supplement 3 (2019-10-18),",
    "Table 40. Prior biologic failure and remission at maintenance",
    "randomization shift the intercept. Typical-value model with no random",
    "effects; exposure enters as the CTROUGH covariate."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "NDA/BLA Multidisciplinary Review and Evaluation: BLA 761044 Supplement 3",
    "(SUPPL-3), STELARA (ustekinumab), moderately to severely active ulcerative",
    "colitis. Reference ID 4507725; decision date October 18, 2019.",
    "Section 15.3.1.1.2, Table 40 and Figure 19 (p. 153), citing the Applicant's Population PK-PD Report, Table 22 and Figure 6.",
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
    concentration = "prob_endoimp (probability of endoscopic healing (Mayo endoscopy subscore 0 or 1) at maintenance Week 44, 0-1; not a drug concentration)"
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
      "Outcome: endoscopic healing (Mayo endoscopy subscore 0 or 1)."
    )
  )

  ini({
    # FDA review Table 40 (p. 153): logit(P) = Intercept + FBIO + RMRAN + Emax * C / (EC50 + C).
    # Footnote: biologic non-failure and not-in-remission-at-randomization are the reference groups.
    logite0 <- -0.998
    label("Logit of endoscopic healing at Week 44 at zero concentration, biologic non-failure patient not in remission at randomization (unitless)") # Table 40 'Intercept' = -0.998 (RSE 20%)
    cov_biologic_ir_endoimp <- -0.645
    label("Log-odds shift for biologic-failure patients (unitless)") # Table 40 'FBIO* on Intercept' = -0.645 (RSE 30%)
    cov_clinical_remission_bl_endoimp <- 0.88
    label("Log-odds shift for patients in clinical remission at maintenance randomization (unitless)") # Table 40 'RMRAN* on Intercept' printed as -0.88 (RSE 24%); sign taken as + from the model curves of Figure 19, see vignette
    emax_endoimp <- 1.61
    label("Maximum ustekinumab effect on the endoscopic healing logit (unitless)") # Table 40 'Emax' = 1.61 (RSE 22%)
    lec50_endoimp <- log(0.875)
    label("Log of the steady-state trough concentration giving half the maximum effect (ug/mL)") # Table 40 'EC50' = 0.875 (RSE 58%)

    # The source maximises a Bernoulli likelihood on a 0/1 outcome; this
    # placeholder residual only lets nlmixr2 accept the model for simulation.
    addSd_prob_endoimp <- fixed(0.001)
    label("Placeholder additive residual SD on prob_endoimp; not from the source (unitless)")
  })

  model({
    drug <- emax_endoimp * CTROUGH / (exp(lec50_endoimp) + CTROUGH)
    logit_endoimp <- logite0 +
      cov_biologic_ir_endoimp * BIOLOGIC_IR +
      cov_clinical_remission_bl_endoimp * CLINICAL_REMISSION_BL +
      drug
    prob_endoimp <- expit(logit_endoimp)
    prob_endoimp ~ add(addSd_prob_endoimp)
  })
}
