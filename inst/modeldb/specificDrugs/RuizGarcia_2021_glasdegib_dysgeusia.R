RuizGarcia_2021_glasdegib_dysgeusia <- function() {
  description <- paste0(
    "Proportional-odds (cumulative-logit) ordinal logistic exposure-safety ",
    "model for the worst CTCAE grade (0, 1 or 2) of the DYSGEUSIA cluster ",
    "term (dysgeusia, hypogeusia, ageusia) in adults with refractory solid ",
    "tumours or haematologic malignancies (mostly AML / high-risk MDS) ",
    "receiving the smoothened inhibitor glasdegib 5-640 mg orally once daily ",
    "alone or with low-dose cytarabine, decitabine or daunorubicin + ",
    "cytarabine (Ruiz-Garcia 2021, n = 272, studies B1371001, B1371002 and ",
    "B1371003). The only predictor is the natural log of the individual ",
    "cycle-1 glasdegib AUC (cumulative AUC up to cycle 2 day 1, mg*h/L; ",
    "AUC_GLASDEGIB), odds ratio 1.47 per e-fold. Two cumulative ",
    "probabilities are returned: prob_dysgeusia (grade >= 1) and ",
    "prob_dysgeusia_grade2 (grade 2; no grade 3 or 4 dysgeusia was observed). ",
    "No PK layer, no ODE, no random effects; exposure derives from the ",
    "companion population PK model Lin_2020_glasdegib. One of four ",
    "RuizGarcia_2021_glasdegib_* exposure-safety models."
  )
  reference <- paste(
    "Ruiz-Garcia A, Shaik N, Lin S, Jamieson C, Heuser M, Chan G.",
    "Evaluation of the Relationship of Glasdegib Exposure and Safety End",
    "Points in Patients With Refractory Solid Tumors and Hematologic",
    "Malignancies. J Clin Pharmacol. 2021;61(3):349-359.",
    "doi:10.1002/jcph.1742. PMCID PMC7891441.",
    "Estimates from Supplementary Table S3. Exposure from the population PK",
    "model of Lin et al. J Clin Pharmacol. 2020;60(5):605-616,",
    "doi:10.1002/jcph.1556; see modellib('Lin_2020_glasdegib').",
    sep = " "
  )
  vignette <- "RuizGarcia_2021_glasdegib_exposure_safety"
  units <- list(
    time = "n/a (static landmark exposure-safety model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_GLASDEGIB covariate column)",
    concentration = "prob_dysgeusia and prob_dysgeusia_grade2 (cumulative probabilities of a worst dysgeusia grade of at least 1 and of grade 2, 0-1)"
  )

  covariateData <- list(
    AUC_GLASDEGIB = list(
      description = "Individual cycle-1 cumulative glasdegib plasma AUC, from the first dose to cycle 2 day 1 (28-day cycle). Supplied as data: this model has no PK layer.",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters on the NATURAL LOG scale, uncentred: the linear predictor is",
        "0.3867 * log(AUC_GLASDEGIB) with AUC_GLASDEGIB in mg*h/L, so the",
        "unit is part of the model and must not be changed. Ruiz-Garcia",
        "2021 derived it from the individual post hoc estimates of the Lin",
        "2020 population PK model (NONMEM 7.3) and the subject's dosing",
        "history ('AUC before dosing on cycle 2 day 1', Methods). Reference",
        "value (Figure 1 caption): geometric mean 403.139 mg*h/L at 100 mg",
        "once daily, geometric mean +/- CV 229.789-576.488 mg*h/L. Must be",
        "strictly positive."
      ),
      source_name = "lAUC_C1 (log of AUC on cycle 1, mg*hr/L)"
    )
  )

  covariatesDataExcluded <- list(
    TRTGRP = list(
      description = "Treatment group (glasdegib monotherapy, + low-dose cytarabine, + decitabine, + daunorubicin/cytarabine)",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened in the full covariate model (Ruiz-Garcia 2021 Table 2) and removed by stepwise backward elimination (alpha = 0.01). The same holds for sex, age, body weight, baseline albumin, ALT, total bilirubin, creatinine clearance, haemoglobin and white-cell count (the last six on the log scale) and ECOG performance status. Race was not tested (> 75% White). No point estimate is reported for any of them."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 272L,
    n_studies = 3L,
    n_observations = "272 worst-grade records, one per patient (Supplementary Table S3, n/N = 272/272)",
    age_range = "median 69 years, range 25-92; mean 67.3 (SD 12.4) (Table 3)",
    weight_range = "median 78.6 kg, range 43.5-145.6; mean 80.2 (SD 17.1) (Table 3)",
    sex_female_pct = 33.5,
    race_ethnicity = c(White = 86.4, Black = 5.9, Asian = 3.3, Other = 4.4),
    disease_state = "Refractory, resistant or intolerant advanced haematologic malignancies (B1371001, n = 47), advanced or metastatic solid tumours (B1371002, n = 23) and AML or high-risk MDS (B1371003 phase 1b/2, n = 202): AML 66.5%, MDS 7.7%, not recorded (phase 1 studies) 25.7%. ECOG PS 0 / 1 / 2: 27.9% / 48.2% / 23.9%.",
    dose_range = "Glasdegib 5-600 mg (B1371001) and 80-640 mg (B1371002) orally once daily as monotherapy; 100 or 200 mg once daily with low-dose cytarabine, decitabine or 7+3 daunorubicin/cytarabine (B1371003)",
    regions = "Multinational Pfizer studies B1371001 (NCT00953758), B1371002 (NCT01286467) and B1371003 (NCT01546038)",
    renal_function = "baseline creatinine clearance median 81.0 mL/min, range 31.4-238.4 (Table 3)",
    notes = "Baseline characteristics from Ruiz-Garcia 2021 Table 3. Observed worst dysgeusia grade 0 / 1 / 2 in 181 / 60 / 31 patients (Table 4); no grade 3 or 4 event was reported, so the endpoint has three categories."
  )

  ini({
    # Ruiz-Garcia 2021 Supplementary Table S3, Dysgeusia block. Fitted with
    # ordinal::clm() (Methods), whose cumulative-logit parameterisation is
    #   logit P(grade <= j) = theta_j - beta * x
    # so a positive beta moves probability towards the higher grades. The
    # thresholds theta_j are the printed 'Grade 0 to 1' / 'Grade 1 to 2'
    # rows; stored here as the library's logite0 (= theta_1) plus the
    # increment logitstep1 (= theta_2 - theta_1).
    logite0 <- 2.9916; label("Cumulative logit of worst dysgeusia grade 0 at log(AUC_GLASDEGIB) = 0 (unitless)") # Table S3 Dysgeusia 'Grade 0 to 1' = 2.9916 (1.087-4.8962)
    logitstep1 <- 1.3842; label("Increment of the cumulative logit from grade <= 0 to grade <= 1 (unitless)") # Table S3 Dysgeusia 'Grade 1 to 2' = 4.3758 (2.432-6.3196) minus 'Grade 0 to 1' = 2.9916
    cov_auc_glasdegib_dysgeusia <- 0.3867; label("Log-odds of a higher dysgeusia grade per e-fold increase in cycle-1 glasdegib AUC (unitless)") # Table S3 Dysgeusia 'Log of AUC on Cycle 1 (mg*hr/L)' = 0.3867 (0.0728-0.7006); odds ratio 1.4721

    addSd_prob_dysgeusia <- fixed(0.001); label("Placeholder additive residual SD on prob_dysgeusia; the source likelihood is multinomial (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_dysgeusia_grade2 <- fixed(0.001); label("Placeholder additive residual SD on prob_dysgeusia_grade2; the source likelihood is multinomial (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor of the proportional-odds model (clm sign convention)
    lp_dysgeusia <- cov_auc_glasdegib_dysgeusia * log(AUC_GLASDEGIB)

    # P(grade >= k) = 1 - P(grade <= k - 1) = expit(lp - theta_k)
    logit_dysgeusia <- lp_dysgeusia - logite0
    logit_dysgeusia_grade2 <- lp_dysgeusia - (logite0 + logitstep1)

    prob_dysgeusia <- expit(logit_dysgeusia)
    prob_dysgeusia_grade2 <- expit(logit_dysgeusia_grade2)

    prob_dysgeusia ~ add(addSd_prob_dysgeusia)
    prob_dysgeusia_grade2 ~ add(addSd_prob_dysgeusia_grade2)
  })
}
