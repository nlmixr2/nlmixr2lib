FDA_2010_olmesartan_sbp <- function() {
  description <- paste(
    "Linear exposure-response model for the change from baseline in trough",
    "systolic blood pressure after 3 weeks of once-daily olmesartan",
    "(end of period II) against steady-state olmesartan AUC, in hypertensive",
    "children 1 to < 17 years of age in study CS0866-A-U301 (sponsor Daiichi",
    "Sankyo linear regression, printed in Figure 8 of the FDA pediatric clinical",
    "pharmacology review of sNDA 21-286 S-018). No ODE states and no dosing",
    "events: exposure enters as the AUC_OLM covariate, which the companion",
    "population PK model modellib('FDA_2010_olmesartan') supplies as",
    "Dose / (CL/F). The residual SD is not reported and is fixed to 0."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clinical Pharmacology Review (Pediatric, Best Pharmaceuticals for Children",
    "Act), NDA 21-286 (NDA021286) pediatric supplement S-018 (SUPPL-18), Benicar",
    "(olmesartan medoxomil) tablets, Daiichi Sankyo; submission dates",
    "2009-08-05, 2009-09-22 and 2009-12-14; reviewers Divya Menon-Andersen, Ph.D.",
    "and Rajanikanth Madabushi, Ph.D., signed 2010-01-21 (indexed on Drugs@FDA",
    "under the NDA 021286 ORIG-1 approval date 2002-04-25). Sponsor",
    "exposure-response regression: Figure 8 (p. 20) header 'dSBP[mmHg] = -7.65 +",
    "-0.00092 * AUC[ng/mL*h] p-value = 0.025' (Ref: Pharmacokinetic and",
    "exposure-response analysis for CS0866-A-U102 and CS0866-A-U301).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021286_Olmesartan_Clinpharm_BPCA.pdf.",
    sep = " "
  )
  vignette <- "FDA_2010_olmesartan"
  units <- list(
    time = "h",
    dosing = "n/a (no dosing events; exposure enters as the covariate AUC_OLM)",
    concentration = "change from baseline in trough systolic blood pressure, in mmHg (not a drug concentration)"
  )

  covariateData <- list(
    AUC_OLM = list(
      description = "Steady-state area under the olmesartan plasma concentration-time curve over the 24 h dosing interval.",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Figure 8 x-axis 'AUC (ng/mL*h)', range about 400-10,200 ng*h/mL across",
        "the 0.3 mg/kg, 2.5, 5, 20 and 40 mg once-daily arms. The review does not",
        "say how the sponsor derived each child's AUC; the reviewer's own",
        "exposure-response analysis (p. 23) predicted steady-state AUC as",
        "Dose / (CL/F) with the population CL/F = 5.11 * (WT / median WT)^0.75.",
        "modellib('FDA_2010_olmesartan') gives the same quantity:",
        "AUC_OLM = 1000 * Dose[mg] / (5.11 * (WT / 50)^0.75)."
      ),
      source_name = "AUC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 89L,
    n_studies = 1L,
    age_range = "1 to < 17 years",
    disease_state = "Primary or secondary hypertension",
    dose_range = paste(
      "Once-daily olmesartan suspension for 3 weeks (period II): 0.3 mg/kg (< 6 y);",
      "low dose 2.5 / 5 mg or high dose 20 / 40 mg (6 to < 17 y, < 35 / >= 35 kg)."
    ),
    regions = "Not stated (multi-center studies)",
    notes = paste(
      "The 89 U301 children with at least one PK sample and a trough blood",
      "pressure measurement (review p. 18). Cohorts A (about 18% Black),",
      "B (all Black) and C (< 6 y). Sponsor-fitted linear regression."
    )
  )

  ini({
    e0 <- -7.65
    label("Change from baseline in trough SBP at zero olmesartan exposure (mmHg)") # Figure 8 header 'dSBP[mmHg] = -7.65 + ...'
    cov_auc_dsbp <- -0.00092
    label("Slope of SBP change on steady-state olmesartan AUC (mmHg/(ng*h/mL))") # Figure 8 header '... + -0.00092 * AUC[ng/mL*h] p-value = 0.025'
    addSd <- fixed(0)
    label("Additive residual SD on SBP change; not reported in the review (mmHg)") # Figure 8 prints the regression line and p-value only
  })

  model({
    dsbp <- e0 + cov_auc_dsbp * AUC_OLM
    dsbp ~ add(addSd)
  })
}
