Xie_2002_irinotecan_diarrhea_sn38g <- function() {
  description <- paste(
    "Proportional-odds logistic exposure-safety model for the worst NCI-CTC",
    "diarrhea grade (0-4) over a 3-week irinotecan course in adults with",
    "solid tumours (Xie 2002; 51 patients with SN-38G data). The cumulative logit of",
    "P(grade >= m) is a threshold-specific intercept plus a linear effect",
    "of the course-specific SN-38 glucuronide (SN-38G) plasma AUC(0-60)",
    "(AUC_SN38G), the stronger of the two significant exposure predictors.",
    "No random effect. Outputs the ordinal grade diarrhea and the",
    "cumulative probabilities prob_diarrhea (grade >= 1) and",
    "prob_diarrhea_grade2, prob_diarrhea_grade3 and prob_diarrhea_grade4",
    "(grade >= 2, 3, 4). There is no PK layer; AUC_SN38G is supplied",
    "as data (the source derived it from the individual parameters of",
    "Xie_2002_irinotecan). Alternative univariable fit of the same",
    "endpoint: Xie_2002_irinotecan_diarrhea_irinotecan."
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
    dosing = "n/a (no dose events; SN-38G exposure enters through the AUC_SN38G covariate)",
    concentration = "(ordinal worst NCI-CTC diarrhea grade 0-4 in diarrhea; the prob_diarrhea* outputs are probabilities, 0-1)"
  )

  covariateData <- list(
    AUC_SN38G = list(
      description = "Course-specific SN-38 glucuronide (SN-38G) plasma AUC from 0 to 60 h after the start of the infusion, AUC(0-60).",
      units = "ng*h/mL",
      type = "continuous",
      no_reference = paste(
        "Enters a logit or log-hazard linear predictor directly, without being normalised to a",
        "reference value, so the effect is never one at any value of the covariate."
      ),
      reference_category = NULL,
      notes = paste(
        "Window 0-60 h after the start of a single 3-weekly irinotecan",
        "infusion. Total (lactone + carboxylate) SN-38G, estimated from each patient's",
        "concentrations and individual parameters of the final PK model",
        "(reproduce with modellib('Xie_2002_irinotecan')). Enters",
        "uncentred and on the linear scale. Mean 4416 (SD 3816) ng*h/mL,",
        "range 197-22,734 (Results, all 57 SN-38G patients). For a patient with two courses, each",
        "course uses its own AUC."
      ),
      source_name = "AUC(0-60) of SN-38G"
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
    n_subjects = 51L,
    n_observations = "One worst-grade record per treatment course (up to 2 courses per patient).",
    disease_state = "Adults with malignant solid tumours (mostly colorectal) on irinotecan-based chemotherapy.",
    dose_range = "Irinotecan 100-350 mg/m^2 (median 300) as a 1.5 h IV infusion every 21 days, alone or with cisplatin or tipifarnib.",
    regions = "Netherlands (Rotterdam).",
    notes = paste(
      "51 of the 57 patients with SN-38G concentrations had diarrhea",
      "scores. Observed grade frequencies in this data set: 46% grade 0,",
      "24% grade 1, 20% grade 2, 5% grade 3, 5% grade 4. In the same",
      "reduced data set neither irinotecan (dOFV -3.514) nor SN-38 (dOFV",
      "-1.672) AUC(0-60) was significant. Delayed diarrhea was treated with loperamide (and",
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
    logite0 <- 0.62; label("Logit of P(grade 0) at zero exposure, minus the m = 1 intercept (unitless)") # Table V SN-38G 'Intercept, m = 1' = -0.62 (SE 0.37), sign-flipped
    logitstep1 <- 1.10; label("Increment from logit P(grade <= 0) to logit P(grade <= 1) (unitless)") # Table V SN-38G 'Intercept, m = 2' = -1.10 (SE 0.26), sign-flipped
    logitstep2 <- 1.58; label("Increment from logit P(grade <= 1) to logit P(grade <= 2) (unitless)") # Table V SN-38G 'Intercept, m = 3' = -1.58 (SE 0.39), sign-flipped
    logitstep3 <- 0.90; label("Increment from logit P(grade <= 2) to logit P(grade <= 3) (unitless)") # Table V SN-38G 'Intercept, m = 4' = -0.90 (SE 0.53), sign-flipped
    cov_auc_logit <- 1.87e-4; label("Increase in every cumulative logit of P(grade >= m) per ng*h/mL of SN-38G AUC(0-60) (mL/(ng*h))") # Table V SN-38G 'Slope' = 1.87E-04 (SE 6.0E-05); Table IV dOFV -8.43, P = .0038
  })
  model({
    eff <- cov_auc_logit * AUC_SN38G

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
