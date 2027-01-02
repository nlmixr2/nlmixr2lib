FDA_2019_ustekinumab_w8_endoimp <- function() {
  description <- paste(
    "Logistic Emax exposure-response model for endoscopic healing (Mayo",
    "endoscopy subscore 0 or 1) at induction Week 8 versus the Week-8",
    "ustekinumab concentration in adults with moderately to severely active",
    "ulcerative colitis (UNIFI induction, N = 958), fitted by the Applicant",
    "(Janssen Biotech, Inc.) and reported in the FDA Multidisciplinary Review",
    "for BLA 761044 Supplement 3 (2019-10-18), Table 37. Baseline Mayo score",
    "and prior biologic failure shift the intercept. Typical-value model with",
    "no random effects; exposure enters as the CTROUGH covariate."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "NDA/BLA Multidisciplinary Review and Evaluation: BLA 761044 Supplement 3",
    "(SUPPL-3), STELARA (ustekinumab), moderately to severely active ulcerative",
    "colitis. Reference ID 4507725; decision date October 18, 2019.",
    "Section 15.3.1.1.2, Table 37 (p. 150), citing the Applicant's Population PK-PD Report, Table 15.",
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
    concentration = "prob_endoimp (probability of endoscopic healing (Mayo endoscopy subscore 0 or 1) at induction Week 8, 0-1; not a drug concentration)"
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
    ),
    SCORE_MAYO = list(
      description = "Baseline (induction Week 0) total Mayo score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the logit as cov * log(SCORE_MAYO / 9). The review prints the",
        "coefficient but not the functional form or the centring value; the log",
        "form centred on 9 (the trial's median baseline Mayo score) is the form",
        "that reproduces the review's stratified model curves (Figures 1 and 17,",
        "drawn at Mayo scores of about 8 and 10). See the vignette."
      ),
      source_name = "IBMAY"
    ),
    BIOLOGIC_IR = list(
      description = "Prior biologic failure (inadequate response to or intolerance of TNF antagonists or vedolizumab)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (biologic non-failure)",
      notes = paste(
        "In this model the source takes the biologic-FAILURE subgroup as the",
        "reference ('The biologic-failure subgroup was treated as the reference",
        "group'), so the printed FBIO coefficient applies to non-failure",
        "patients. The model applies it to (1 - BIOLOGIC_IR) with its printed",
        "sign, and the intercept is the value for a biologic-failure patient."
      ),
      source_name = "FBIO"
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
      "Outcome: endoscopic healing (Mayo endoscopy subscore 0 or 1); the Applicant calls it endoscopic healing and the trial endpoint list endoscopic improvement."
    )
  )

  ini({
    # FDA review Table 37 (p. 150): logit(P) = Intercept + IBMAY + FBIO + Emax * C / (EC50 + C).
    # Footnote: 'The biologic-failure subgroup was treated as the reference group.'
    logite0 <- -2.53
    label("Logit of endoscopic healing at Week 8 at zero concentration, biologic-failure patient with baseline Mayo score 9 (unitless)") # Table 37 'Intercept' = -2.53 (RSE 8%)
    cov_score_mayo_endoimp <- -3.11
    label("Log-odds shift per unit of log(baseline Mayo score / 9) (unitless)") # Table 37 'IBMAY on Intercept' = -3.11 (RSE 14%); log form and centring 9 not printed, see vignette
    cov_biologic_nonir_endoimp <- 0.756
    label("Log-odds shift for biologic non-failure patients, applied to (1 - BIOLOGIC_IR) (unitless)") # Table 37 'FBIO* on Intercept' = 0.756 (RSE 22%)
    emax_endoimp <- 1.75
    label("Maximum ustekinumab effect on the endoscopic healing logit (unitless)") # Table 37 'Emax' = 1.75 (RSE 27%)
    lec50_endoimp <- log(3.19)
    label("Log of the Week-8 concentration giving half the maximum effect (ug/mL)") # Table 37 'EC50' = 3.19 (RSE 84%)

    # The source maximises a Bernoulli likelihood on a 0/1 outcome; this
    # placeholder residual only lets nlmixr2 accept the model for simulation.
    addSd_prob_endoimp <- fixed(0.001)
    label("Placeholder additive residual SD on prob_endoimp; not from the source (unitless)")
  })

  model({
    drug <- emax_endoimp * CTROUGH / (exp(lec50_endoimp) + CTROUGH)
    logit_endoimp <- logite0 +
      cov_score_mayo_endoimp * log(SCORE_MAYO / 9) +
      cov_biologic_nonir_endoimp * (1 - BIOLOGIC_IR) +
      drug
    prob_endoimp <- expit(logit_endoimp)
    prob_endoimp ~ add(addSd_prob_endoimp)
  })
}
