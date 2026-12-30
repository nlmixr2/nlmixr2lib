Xie_2002_irinotecan_diarrhea_irinotecan <- function() {
  description <- paste(
    "Proportional-odds logistic exposure-safety model for the worst NCI-CTC",
    "diarrhea grade (0-4) over a 3-week irinotecan course in adults with",
    "solid tumours (Xie 2002; 104 patients). The cumulative logit of",
    "P(grade >= m) is a threshold-specific intercept plus a linear effect",
    "of the course-specific irinotecan plasma AUC(0-60) (AUC_IRINOTECAN).",
    "No random effect. Outputs the ordinal grade diarrhea and the",
    "cumulative probabilities prob_diarrhea (grade >= 1) and",
    "prob_diarrhea_grade2, prob_diarrhea_grade3 and prob_diarrhea_grade4",
    "(grade >= 2, 3, 4). There is no PK layer; AUC_IRINOTECAN is supplied",
    "as data (the source derived it from the individual parameters of",
    "Xie_2002_irinotecan). Alternative univariable fit of the same",
    "endpoint: Xie_2002_irinotecan_diarrhea_sn38g."
  )
  reference <- paste(
    "Xie R, Mathijssen RHJ, Sparreboom A, Verweij J, Karlsson MO. Clinical",
    "pharmacokinetics of irinotecan and its metabolites in relation with",
    "diarrhea. Clin Pharmacol Ther. 2002;72(3):265-275.",
    "doi:10.1067/mcp.2002.126741."
  )
  vignette <- "Xie_2002_irinotecan"
  units <- list(
    time = "n/a (one record per treatment course; the model is algebraic and has no time dependence)",
    dosing = "n/a (no dose events; irinotecan exposure enters through the AUC_IRINOTECAN covariate)",
    concentration = "(ordinal worst NCI-CTC diarrhea grade 0-4 in diarrhea; the prob_diarrhea* outputs are probabilities, 0-1)"
  )

  covariateData <- list(
    AUC_IRINOTECAN = list(
      description = "Course-specific irinotecan plasma AUC from 0 to 60 h after the start of the infusion, AUC(0-60).",
      units = "ng*h/mL",
      type = "continuous",
      no_reference = paste(
        "Enters a logit or log-hazard linear predictor directly, without being normalised to a",
        "reference value, so the effect is never one at any value of the covariate."
      ),
      reference_category = NULL,
      notes = paste(
        "Window 0-60 h after a single 3-weekly dose. Total (lactone +",
        "carboxylate) irinotecan, estimated from each patient's",
        "concentrations and individual parameters of the final PK model",
        "(reproduce with modellib('Xie_2002_irinotecan')). Enters",
        "uncentred and on the linear scale. Mean 17,226 (SD 8016) ng*h/mL,",
        "range 4043-46,164 (Results). For a patient with two courses, each",
        "course uses its own AUC."
      ),
      source_name = "AUC(0-60) of irinotecan"
    )
  )

  covariatesDataExcluded <- list(
    CONMED_CISPLATIN = list(
      description = "Concomitant cisplatin",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Screened on the diarrhea model; 'Coadministration with cisplatin or R115777 did not show any influence in the effect of irinotecan or SN-38G on diarrhea.' Tumour type and tumour number were also screened and showed no correlation.",
      source_name = "Cisplatin"
    ),
    CONMED_TIPIFARNIB = list(
      description = "Concomitant tipifarnib (R115777)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Screened on the diarrhea model; no influence on the exposure effect.",
      source_name = "R115777"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 104L,
    n_observations = "One worst-grade record per treatment course (up to 2 courses per patient).",
    disease_state = "Adults with malignant solid tumours (mostly colorectal) on irinotecan-based chemotherapy.",
    dose_range = "Irinotecan 100-350 mg/m^2 (median 300) as a 1.5 h IV infusion every 21 days, alone or with cisplatin or tipifarnib.",
    regions = "Netherlands (Rotterdam).",
    notes = paste(
      "104 of the 109 PK patients had diarrhea scores. Observed grade",
      "frequencies: 46% grade 0, 28% grade 1, 20% grade 2, 4% grade 3, 2%",
      "grade 4. Delayed diarrhea was treated with loperamide (and",
      "ciprofloxacin if persisting > 24 h) by the same protocol for all",
      "patients. Neither an inter-individual random effect on the",
      "exposure-response relation nor a course-2 difference was",
      "significant. Fitted in NONMEM."
    )
  )

  ini({
    # Xie 2002 Methods: logit P(Y >= m) = Int_m + Slop * AUC(0-60), with
    # Int_m the running sum of the Table V 'Intercept, m' rows. The library
    # convention is logit P(Y <= m-1) = -logit P(Y >= m), so every printed
    # intercept is sign-flipped and the drug term enters negatively.
    logite0 <- 0.55; label("Logit of P(grade 0) at zero exposure, minus the m = 1 intercept (unitless)") # Table V irinotecan 'Intercept, m = 1' = -0.55 (SE 0.42), sign-flipped
    logitstep1 <- 1.23; label("Increment from logit P(grade <= 0) to logit P(grade <= 1) (unitless)") # Table V irinotecan 'Intercept, m = 2' = -1.23 (SE 0.19), sign-flipped
    logitstep2 <- 1.69; label("Increment from logit P(grade <= 1) to logit P(grade <= 2) (unitless)") # Table V irinotecan 'Intercept, m = 3' = -1.69 (SE 0.31), sign-flipped
    logitstep3 <- 1.16; label("Increment from logit P(grade <= 2) to logit P(grade <= 3) (unitless)") # Table V irinotecan 'Intercept, m = 4' = -1.16 (SE 0.49), sign-flipped
    cov_auc_logit <- 4.26e-5; label("Increase in every cumulative logit of P(grade >= m) per ng*h/mL of irinotecan AUC(0-60) (mL/(ng*h))") # Table V irinotecan 'Slope' = 4.26E-05 (SE 2.0E-05); Table IV dOFV -4.29, P = .04
  })
  model({
    eff <- cov_auc_logit * AUC_IRINOTECAN

    # Cumulative logits of P(grade >= m), m = 1..4
    logit_ge1 <- -logite0 + eff
    logit_ge2 <- logit_ge1 - logitstep1
    logit_ge3 <- logit_ge2 - logitstep2
    logit_ge4 <- logit_ge3 - logitstep3

    prob_diarrhea <- expit(logit_ge1)
    prob_diarrhea_grade2 <- expit(logit_ge2)
    prob_diarrhea_grade3 <- expit(logit_ge3)
    prob_diarrhea_grade4 <- expit(logit_ge4)

    p0 <- 1 - prob_diarrhea
    p1 <- prob_diarrhea - prob_diarrhea_grade2
    p2 <- prob_diarrhea_grade2 - prob_diarrhea_grade3
    p3 <- prob_diarrhea_grade3 - prob_diarrhea_grade4

    # rxode2 ordinal endpoint: simulated category k is grade k - 1
    # (category 5, probability 1 - p0 - p1 - p2 - p3, is grade 4).
    diarrhea ~ c(p0, p1, p2, p3)
  })
}
