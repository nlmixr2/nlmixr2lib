RuizGarcia_2021_glasdegib_muscle_spasms <- function() {
  description <- paste0(
    "Proportional-odds (cumulative-logit) ordinal logistic exposure-safety ",
    "model for the worst CTCAE grade (0, 1, 2 or >= 3) of the MUSCLE SPASMS ",
    "cluster term (muscle spasms, myalgia, muscle twitching, spasticity, ",
    "contraction, weakness, musculoskeletal pain, pain in extremity, muscle ",
    "tightness) in adults with refractory solid tumours or haematologic ",
    "malignancies (mostly AML / high-risk MDS) receiving the smoothened ",
    "inhibitor glasdegib 5-640 mg orally once daily alone or with ",
    "chemotherapy (Ruiz-Garcia 2021, n = 271 evaluable of 272). Predictors ",
    "are the natural log of the individual cycle-1 glasdegib trough ",
    "concentration (ug/L; CTROUGH), odds ratio 1.29 per e-fold, and ",
    "baseline age (AGE), odds ratio 0.973 per year (older patients have ",
    "fewer and milder events). Three cumulative probabilities are returned: ",
    "prob_muscle_spasms (grade >= 1), prob_muscle_spasms_grade2 (>= 2) and ",
    "prob_muscle_spasms_grade3 (>= 3). No PK layer, no ODE, no random ",
    "effects; exposure derives from the companion population PK model ",
    "Lin_2020_glasdegib. One of four RuizGarcia_2021_glasdegib_* ",
    "exposure-safety models."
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
    concentration = "prob_muscle_spasms, prob_muscle_spasms_grade2 and prob_muscle_spasms_grade3 (cumulative probabilities of a worst muscle-spasms grade of at least 1, 2 and 3, 0-1)"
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
        "dosing history (Ruiz-Garcia 2021 Methods, 'Cmin ... before dosing",
        "on cycle 2 day 1'). Enters on the NATURAL LOG scale, uncentred, as",
        "0.2577 * log(CTROUGH), so the unit is part of the model. Reference",
        "value (Figure 2 caption): geometric mean 384.370 ug/L at 100 mg",
        "once daily, geometric mean +/- CV 172.966-595.774 ug/L. Must be",
        "strictly positive."
      ),
      source_name = "lCMIN_C1 (log of Cmin on cycle 1, ug/L)"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      no_reference = "Enters the logit linearly as AGE, uncentred; the model has no reference age.",
      reference_category = NULL,
      notes = "Enters linearly and uncentred as -0.0271 * AGE. Cohort quartiles 62, 69 (median) and 76 years (Figure 2 caption); range 25-92 years (Table 3).",
      source_name = "Age (years)"
    )
  )

  covariatesDataExcluded <- list(
    TRTGRP = list(
      description = "Treatment group (glasdegib monotherapy, + low-dose cytarabine, + decitabine, + daunorubicin/cytarabine)",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened in the full covariate model (Ruiz-Garcia 2021 Table 2) and removed by stepwise backward elimination (alpha = 0.01). The same holds for sex, body weight, baseline albumin, ALT, total bilirubin, creatinine clearance, haemoglobin and white-cell count (the last six on the log scale) and ECOG performance status. Race was not tested (> 75% White). No point estimate is reported for any of them."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 271L,
    n_studies = 3L,
    n_observations = "271 worst-grade records, one per patient (Supplementary Table S3, n/N = 271/272; one patient's grade was missing, Table 4)",
    age_range = "median 69 years, range 25-92; mean 67.3 (SD 12.4) (Table 3, 272 patients)",
    weight_range = "median 78.6 kg, range 43.5-145.6; mean 80.2 (SD 17.1) (Table 3)",
    sex_female_pct = 33.5,
    race_ethnicity = c(White = 86.4, Black = 5.9, Asian = 3.3, Other = 4.4),
    disease_state = "Refractory, resistant or intolerant advanced haematologic malignancies (B1371001, n = 47), advanced or metastatic solid tumours (B1371002, n = 23) and AML or high-risk MDS (B1371003 phase 1b/2, n = 202): AML 66.5%, MDS 7.7%, not recorded (phase 1 studies) 25.7%. ECOG PS 0 / 1 / 2: 27.9% / 48.2% / 23.9%.",
    dose_range = "Glasdegib 5-600 mg (B1371001) and 80-640 mg (B1371002) orally once daily as monotherapy; 100 or 200 mg once daily with low-dose cytarabine, decitabine or 7+3 daunorubicin/cytarabine (B1371003)",
    regions = "Multinational Pfizer studies B1371001 (NCT00953758), B1371002 (NCT01286467) and B1371003 (NCT01546038)",
    renal_function = "baseline creatinine clearance median 81.0 mL/min, range 31.4-238.4 (Table 3)",
    notes = "Baseline characteristics from Ruiz-Garcia 2021 Table 3. Observed worst muscle-spasms grade 0 / 1 / 2 / 3 / 4 / missing in 149 / 60 / 46 / 15 / 1 / 1 patients (Table 4); grades 3 and 4 were pooled into one category."
  )

  ini({
    # Ruiz-Garcia 2021 Supplementary Table S3, Muscle Spasms block. Fitted
    # with ordinal::clm(): logit P(grade <= j) = theta_j - beta' x, so a
    # positive coefficient moves probability towards the higher grades.
    # logite0 = theta_1; logitstep<m> = theta_<m+1> - theta_<m> (the printed
    # cumulative thresholds differenced into increments).
    logite0 <- -0.1486; label("Cumulative logit of worst muscle-spasms grade 0 at log(CTROUGH) = 0 and AGE = 0 (unitless)") # Table S3 Muscle Spasms 'Grade 0 to 1' = -0.1486 (-1.4877 to 1.1905)
    logitstep1 <- 1.0661; label("Increment of the cumulative logit from grade <= 0 to grade <= 1 (unitless)") # Table S3 Muscle Spasms 'Grade 1 to 2' = 0.9175 (-0.4257 to 2.2607) minus 'Grade 0 to 1' = -0.1486
    logitstep2 <- 1.5779; label("Increment of the cumulative logit from grade <= 1 to grade <= 2 (unitless)") # Table S3 Muscle Spasms 'Grade 2 to >=3' = 2.4954 (1.0948-3.8959) minus 'Grade 1 to 2' = 0.9175
    cov_ctrough_muscle_spasms <- 0.2577; label("Log-odds of a higher muscle-spasms grade per e-fold increase in cycle-1 glasdegib trough concentration (unitless)") # Table S3 Muscle Spasms 'Log of Cmin (ug/L) on Cycle 1' = 0.2577 (0.1126-0.4029); odds ratio 1.2940
    cov_age_muscle_spasms <- -0.0271; label("Log-odds of a higher muscle-spasms grade per year of baseline age (1/year)") # Table S3 Muscle Spasms 'Age (years)' = -0.0271 (-0.0457 to -0.0085); odds ratio 0.9733

    addSd_prob_muscle_spasms <- fixed(0.001); label("Placeholder additive residual SD on prob_muscle_spasms; the source likelihood is multinomial (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_muscle_spasms_grade2 <- fixed(0.001); label("Placeholder additive residual SD on prob_muscle_spasms_grade2; the source likelihood is multinomial (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_muscle_spasms_grade3 <- fixed(0.001); label("Placeholder additive residual SD on prob_muscle_spasms_grade3; the source likelihood is multinomial (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor of the proportional-odds model (clm sign convention)
    lp_muscle_spasms <- cov_ctrough_muscle_spasms * log(CTROUGH) + cov_age_muscle_spasms * AGE

    # P(grade >= k) = 1 - P(grade <= k - 1) = expit(lp - theta_k)
    logit_muscle_spasms <- lp_muscle_spasms - logite0
    logit_muscle_spasms_grade2 <- lp_muscle_spasms - (logite0 + logitstep1)
    logit_muscle_spasms_grade3 <- lp_muscle_spasms - (logite0 + logitstep1 + logitstep2)

    prob_muscle_spasms <- expit(logit_muscle_spasms)
    prob_muscle_spasms_grade2 <- expit(logit_muscle_spasms_grade2)
    prob_muscle_spasms_grade3 <- expit(logit_muscle_spasms_grade3)

    prob_muscle_spasms ~ add(addSd_prob_muscle_spasms)
    prob_muscle_spasms_grade2 ~ add(addSd_prob_muscle_spasms_grade2)
    prob_muscle_spasms_grade3 ~ add(addSd_prob_muscle_spasms_grade3)
  })
}
