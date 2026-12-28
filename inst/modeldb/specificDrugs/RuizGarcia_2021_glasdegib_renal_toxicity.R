RuizGarcia_2021_glasdegib_renal_toxicity <- function() {
  description <- paste0(
    "Proportional-odds (cumulative-logit) ordinal logistic exposure-safety ",
    "model for the worst CTCAE grade (0, 1, 2 or >= 3) of the RENAL ",
    "TOXICITY cluster term (acute kidney injury, renal failure / impairment, ",
    "creatinine and urea abnormalities, proteinuria, dialysis and related ",
    "preferred terms) in adults with refractory solid tumours or ",
    "haematologic malignancies (mostly AML / high-risk MDS) receiving the ",
    "smoothened inhibitor glasdegib 5-640 mg orally once daily alone or ",
    "with chemotherapy (Ruiz-Garcia 2021, n = 272). Predictors are the ",
    "natural log of the individual cycle-1 glasdegib trough concentration ",
    "(ug/L; CTROUGH), odds ratio 1.24 per e-fold, baseline body weight ",
    "(WT), odds ratio 1.035 per kg, and the natural log of baseline ",
    "creatinine clearance (CRCL, mL/min), odds ratio 0.348 per e-fold ",
    "(poorer renal function, more renal events). Three cumulative ",
    "probabilities are returned: prob_renal_disorder (grade >= 1), ",
    "prob_renal_disorder_grade2 (>= 2) and prob_renal_disorder_grade3 ",
    "(>= 3). No PK layer, no ODE, no random effects; exposure derives from ",
    "the companion population PK model Lin_2020_glasdegib. One of four ",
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
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "prob_renal_disorder, prob_renal_disorder_grade2 and prob_renal_disorder_grade3 (cumulative probabilities of a worst renal-toxicity grade of at least 1, 2 and 3, 0-1)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Individual cycle-1 glasdegib minimum (trough) plasma concentration, before dosing on cycle 2 day 1. Supplied as data: this model has no PK layer.",
      units = "ng/mL",
      type = "continuous",
      no_reference = "Enters the logit as log(CTROUGH), uncentred; the model has no reference concentration.",
      reference_category = NULL,
      notes = paste(
        "TOTAL glasdegib concentration in ug/L (= ng/mL), the trough at the",
        "end of cycle 1 (28-day cycle), derived from the individual post hoc",
        "estimates of the Lin 2020 population PK model and the subject's",
        "dosing history (Ruiz-Garcia 2021 Methods). Enters on the NATURAL",
        "LOG scale, uncentred, as 0.2182 * log(CTROUGH). Reference value",
        "(Figure 3 caption): geometric mean 384.370 ug/L at 100 mg once",
        "daily, geometric mean +/- CV 172.966-595.774 ug/L. Must be",
        "strictly positive."
      ),
      source_name = "lCMIN_C1 (log of Cmin on cycle 1, ug/L)"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      no_reference = "Enters the logit linearly as WT, uncentred; the model has no reference weight.",
      reference_category = NULL,
      notes = "Enters linearly and uncentred as 0.0348 * WT. Cohort first and third quartiles 67.95 and 89 kg (Figure 3 caption); median 78.6 kg, range 43.5-145.6 (Table 3).",
      source_name = "Baseline body weight (kg)"
    ),
    CRCL = list(
      description = "Baseline creatinine clearance, raw mL/min (NOT BSA-normalised)",
      units = "mL/min",
      type = "continuous",
      no_reference = "Enters the logit as log(CRCL), uncentred; the model has no reference creatinine clearance.",
      reference_category = NULL,
      notes = paste(
        "Enters on the NATURAL LOG scale, uncentred, as -1.0562 * log(CRCL)",
        "(Ruiz-Garcia 2021 Results: 'the natural logarithmic values were",
        "included ... for ... creatinine clearance'). Supply the raw value in",
        "mL/min: the cohort summary (median 81.0, range 31.4-238.4 mL/min,",
        "Table 3) is identical to the raw Cockcroft-Gault BCCL column of the",
        "companion Lin 2020 population PK analysis of the same patients, and",
        "Ruiz-Garcia 2021 does not restate the estimating equation. Must be",
        "strictly positive."
      ),
      source_name = "BCCL (log of baseline creatinine clearance, mL/min)"
    )
  )

  covariatesDataExcluded <- list(
    TRTGRP = list(
      description = "Treatment group (glasdegib monotherapy, + low-dose cytarabine, + decitabine, + daunorubicin/cytarabine)",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened in the full covariate model (Ruiz-Garcia 2021 Table 2) and removed by stepwise backward elimination (alpha = 0.01). The same holds for sex, age, baseline albumin, ALT, total bilirubin, haemoglobin and white-cell count (the last five on the log scale) and ECOG performance status. Serum creatinine and AST were not tested because they were highly correlated with creatinine clearance and ALT. Race was not tested (> 75% White). No point estimate is reported for any of them."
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
    renal_function = "baseline creatinine clearance median 81.0 mL/min, range 31.4-238.4; mean 86.3 (SD 33.1) (Table 3)",
    notes = "Baseline characteristics from Ruiz-Garcia 2021 Table 3. Observed worst renal-toxicity grade 0 / 1 / 2 / 3 / 4 in 196 / 39 / 28 / 7 / 2 patients (Table 4); grades 3 and 4 were pooled into one category."
  )

  ini({
    # Ruiz-Garcia 2021 Supplementary Table S3, Renal Toxicity block. Fitted
    # with ordinal::clm(): logit P(grade <= j) = theta_j - beta' x, so a
    # positive coefficient moves probability towards the higher grades.
    # logite0 = theta_1; logitstep<m> = theta_<m+1> - theta_<m> (the printed
    # cumulative thresholds differenced into increments).
    logite0 <- 0.4311; label("Cumulative logit of worst renal-toxicity grade 0 at log(CTROUGH) = 0, WT = 0 and log(CRCL) = 0 (unitless)") # Table S3 Renal Toxicity 'Grade 0 to 1' = 0.4311 (-3.1055 to 3.9676)
    logitstep1 <- 0.9688; label("Increment of the cumulative logit from grade <= 0 to grade <= 1 (unitless)") # Table S3 Renal Toxicity 'Grade 1 to 2' = 1.3999 (-2.1458 to 4.9456) minus 'Grade 0 to 1' = 0.4311
    logitstep2 <- 1.5894; label("Increment of the cumulative logit from grade <= 1 to grade <= 2 (unitless)") # Table S3 Renal Toxicity 'Grade 2 to >=3' = 2.9893 (-0.5947 to 6.5732) minus 'Grade 1 to 2' = 1.3999
    cov_ctrough_renal_toxicity <- 0.2182; label("Log-odds of a higher renal-toxicity grade per e-fold increase in cycle-1 glasdegib trough concentration (unitless)") # Table S3 Renal Toxicity 'Log of Cmin on Cycle 1 (ug/L)' = 0.2182 (0.0371-0.3992); odds ratio 1.2438
    cov_wt_renal_toxicity <- 0.0348; label("Log-odds of a higher renal-toxicity grade per kg of baseline body weight (1/kg)") # Table S3 Renal Toxicity 'Baseline body weight (kg)' = 0.0348 (0.0174-0.0523); odds ratio 1.0354
    cov_crcl_renal_toxicity <- -1.0562; label("Log-odds of a higher renal-toxicity grade per e-fold increase in baseline creatinine clearance (unitless)") # Table S3 Renal Toxicity 'Log of BCCL (mL/min)' = -1.0562 (-1.9158 to -0.1965); odds ratio 0.3478

    addSd_prob_renal_disorder <- fixed(0.001); label("Placeholder additive residual SD on prob_renal_disorder; the source likelihood is multinomial (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_renal_disorder_grade2 <- fixed(0.001); label("Placeholder additive residual SD on prob_renal_disorder_grade2; the source likelihood is multinomial (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_renal_disorder_grade3 <- fixed(0.001); label("Placeholder additive residual SD on prob_renal_disorder_grade3; the source likelihood is multinomial (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor of the proportional-odds model (clm sign convention)
    lp_renal_disorder <- cov_ctrough_renal_toxicity * log(CTROUGH) +
      cov_wt_renal_toxicity * WT +
      cov_crcl_renal_toxicity * log(CRCL)

    # P(grade >= k) = 1 - P(grade <= k - 1) = expit(lp - theta_k)
    logit_renal_disorder <- lp_renal_disorder - logite0
    logit_renal_disorder_grade2 <- lp_renal_disorder - (logite0 + logitstep1)
    logit_renal_disorder_grade3 <- lp_renal_disorder - (logite0 + logitstep1 + logitstep2)

    prob_renal_disorder <- expit(logit_renal_disorder)
    prob_renal_disorder_grade2 <- expit(logit_renal_disorder_grade2)
    prob_renal_disorder_grade3 <- expit(logit_renal_disorder_grade3)

    prob_renal_disorder ~ add(addSd_prob_renal_disorder)
    prob_renal_disorder_grade2 ~ add(addSd_prob_renal_disorder_grade2)
    prob_renal_disorder_grade3 ~ add(addSd_prob_renal_disorder_grade3)
  })
}
