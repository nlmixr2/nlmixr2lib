FDA_2016_reslizumab_acq7 <- function() {
  description <- paste(
    "Typical-value inhibitory sigmoid Emax time-course exposure-response model",
    "for the 7-item Asthma Control Questionnaire (ACQ-7) score with",
    "intravenous reslizumab in patients with asthma (3 studies, n = 875):",
    "score = 2.61 + Emax * week^1.35 / (2.9^1.35 + week^1.35), with Emax",
    "falling linearly with the steady-state average reslizumab concentration",
    "(Cav,ss). The review prints the equations but its parameter table for",
    "this model is a copy of the FEV1 table, so the inter-individual and",
    "residual variability are not available and are set to zero. No PK layer:",
    "Cav,ss is supplied as the CAV covariate. Sponsor (Teva) Report",
    "CP-15-001, as printed in FDA BLA 761033 Clinical Pharmacology Review",
    "p. 93."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology Review",
    "(Pediatric Clinical Pharmacology Review, PREA): BLA 761033 ORIG-1",
    "(Cinqair / reslizumab; applicant Teva). Reference ID 3861614; approval",
    "2016-03-23. Section 4.2 Appendix - Pharmacometrics Review, Section 1.1.5",
    "(equations, p. 93) and Section 2.2.3 (sponsor Report CP-15-001). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/761033%20reslizumab%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2016_reslizumab"
  units <- list(
    time = "week",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "asthma_control_questionnaire_7 (ACQ-7 score, 0-6)"
  )

  covariateData <- list(
    CAV = list(
      description = "Steady-state average serum reslizumab concentration Cav,ss for the patient's regimen; 0 for placebo",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Individual Cav,ss predicted by the sponsor population PK model",
        "(modellib('FDA_2016_reslizumab')); constant within a patient. Median",
        "Cav,ss 0, 4.8 and 44.2 ug/mL for placebo, 0.3 and 3 mg/kg every 4 weeks",
        "(Review p. 93). Enters Emax linearly and uncentred."
      ),
      source_name = "Cav,ss"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested and not retained (Review Section 2.2.3), with body weight, sex, race and concomitant leukotriene antagonists, anticholinergics or theophylline."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 875L,
    n_studies = 3L,
    n_observations = "8016 ACQ score observations",
    disease_state = "Asthma (Studies 10, 3081 and 3082)",
    dose_range = "Intravenous reslizumab 0.3 or 3 mg/kg every 4 weeks and placebo",
    notes = "Fitted by the sponsor (Teva) in NONMEM (Report CP-15-001)."
  )

  paper_specific_compartments <- c("asthma_control_questionnaire_7")

  ini({
    # Review p. 93 (PDF p. 90), the two printed equations:
    #   ACQ Score_ij = 2.61 + (Emax_i * Week_ij^1.35) / (2.9^1.35 + Week_ij^1.35)
    #   Emax_i = -0.869 - 0.00517 * Cav,ss_i
    rbase <- 2.61; label("Baseline ACQ-7 score; ACQ-7 points (unitless)") # p. 93 equation, constant 2.61
    emax <- -0.869; label("Cav,ss-independent maximum change in ACQ-7 score; ACQ-7 points (unitless)") # p. 93 equation, Emax_i intercept -0.869
    cov_cav_emax <- -0.00517; label("Slope of Emax on Cav,ss; ACQ-7 points per ug/mL (1/(ug/mL))") # p. 93 equation, Emax_i slope -0.00517
    let50 <- log(2.9); label("Time to half-maximal response T50 (week)") # p. 93 equation, 2.9
    lhill <- log(1.35); label("Hill coefficient of the time course (unitless)") # p. 93 equation, exponent 1.35

    # Table 13 (p. 102), titled for FEV1, reprints Table 12; the ACQ-7
    # inter-individual and residual variability are not in the review.
    addSd_asthma_control_questionnaire_7 <- fixed(0); label("Additive residual SD on the ACQ-7 score, not reported; ACQ-7 points (unitless)") # not in source: Table 13 duplicates Table 12; see vignette
  })
  model({
    et50 <- exp(let50)
    hill <- exp(lhill)
    emax_i <- emax + cov_cav_emax * CAV

    # time is weeks since the first dose (Review p. 93: Week_ij).
    asthma_control_questionnaire_7 <- rbase +
      emax_i * time^hill / (et50^hill + time^hill)
    asthma_control_questionnaire_7 ~ add(addSd_asthma_control_questionnaire_7)
  })
}
