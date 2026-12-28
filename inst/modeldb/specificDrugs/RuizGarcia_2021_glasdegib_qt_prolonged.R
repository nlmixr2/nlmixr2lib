RuizGarcia_2021_glasdegib_qt_prolonged <- function() {
  description <- paste0(
    "Proportional-odds (cumulative-logit) ordinal logistic exposure-safety ",
    "model for the worst CTCAE grade (0, 1, 2 or >= 3) of the QT INTERVAL ",
    "PROLONGED cluster term (electrocardiogram QT prolonged or abnormal, ",
    "long QT syndrome, torsade de pointes, ventricular tachycardia) in ",
    "adults with refractory solid tumours or haematologic malignancies ",
    "(mostly AML / high-risk MDS) receiving the smoothened inhibitor ",
    "glasdegib 5-640 mg orally once daily alone or with chemotherapy ",
    "(Ruiz-Garcia 2021, n = 272). The only predictor is the individual ",
    "cycle-1 average glasdegib concentration (cumulative cycle-1 AUC / ",
    "cycle duration, mg/L; CAV) entering LINEARLY, odds ratio 2.18 per ",
    "mg/L. Three cumulative probabilities are returned: prob_qt_prolonged ",
    "(grade >= 1), prob_qt_prolonged_grade2 (>= 2) and ",
    "prob_qt_prolonged_grade3 (>= 3). No PK layer, no ODE, no random ",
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
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_qt_prolonged, prob_qt_prolonged_grade2 and prob_qt_prolonged_grade3 (cumulative probabilities of a worst QT-interval-prolonged grade of at least 1, 2 and 3, 0-1)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual cycle-1 average glasdegib plasma concentration, the cumulative AUC up to cycle 2 day 1 divided by the elapsed time. Supplied as data: this model has no PK layer.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL glasdegib concentration in mg/L (= ug/mL). Derived from the",
        "individual post hoc estimates of the Lin 2020 population PK model",
        "and the subject's dosing history (Ruiz-Garcia 2021 Methods: 'Cavg",
        "calculated using cumulative AUC up to the day of the event over the",
        "period of time', cycle-1 variant). Enters LINEARLY and uncentred",
        "as 0.7802 * CAV (the log-transformed variant had a higher deviance,",
        "Supplementary Table S2). Reference value (Figure 4 caption):",
        "geometric mean 0.600 mg/L at 100 mg once daily, geometric mean +/-",
        "CV 0.342-0.858 mg/L; 0.600 mg/L is the cycle-1 AUC geometric mean",
        "403.139 mg*h/L divided by 672 h (28 days)."
      ),
      source_name = "CAVG_C1 (Cavg on cycle 1, mg/L)"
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
    notes = "Baseline characteristics from Ruiz-Garcia 2021 Table 3. Observed worst QT-interval-prolonged grade 0 / 1 / 2 / 3 / 4 in 245 / 5 / 13 / 8 / 1 patients (Table 4); grades 3 and 4 were pooled into one category."
  )

  ini({
    # Ruiz-Garcia 2021 Supplementary Table S3, QT Interval Prolonged block.
    # Fitted with ordinal::clm(): logit P(grade <= j) = theta_j - beta * x,
    # so a positive coefficient moves probability towards the higher
    # grades. logite0 = theta_1; logitstep<m> = theta_<m+1> - theta_<m>
    # (the printed cumulative thresholds differenced into increments).
    logite0 <- 2.9190; label("Cumulative logit of worst QT-interval-prolonged grade 0 at CAV = 0 (unitless)") # Table S3 QT Interval Prolonged 'Grade 0 to 1' = 2.9190 (2.2871-3.5509)
    logitstep1 <- 0.2409; label("Increment of the cumulative logit from grade <= 0 to grade <= 1 (unitless)") # Table S3 QT Interval Prolonged 'Grade 1 to 2' = 3.1599 (2.4924-3.8273) minus 'Grade 0 to 1' = 2.9190
    logitstep2 <- 0.9739; label("Increment of the cumulative logit from grade <= 1 to grade <= 2 (unitless)") # Table S3 QT Interval Prolonged 'Grade 2 to >=3' = 4.1338 (3.2808-4.9868) minus 'Grade 1 to 2' = 3.1599
    cov_cav_qt_prolonged <- 0.7802; label("Log-odds of a higher QT-interval-prolonged grade per 1 mg/L increase in cycle-1 average glasdegib concentration (L/mg)") # Table S3 QT Interval Prolonged 'Cavg on Cycle 1 (mg/L)' = 0.7802 (0.3337-1.2266); odds ratio 2.1818

    addSd_prob_qt_prolonged <- fixed(0.001); label("Placeholder additive residual SD on prob_qt_prolonged; the source likelihood is multinomial (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_qt_prolonged_grade2 <- fixed(0.001); label("Placeholder additive residual SD on prob_qt_prolonged_grade2; the source likelihood is multinomial (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_qt_prolonged_grade3 <- fixed(0.001); label("Placeholder additive residual SD on prob_qt_prolonged_grade3; the source likelihood is multinomial (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor of the proportional-odds model (clm sign convention)
    lp_qt_prolonged <- cov_cav_qt_prolonged * CAV

    # P(grade >= k) = 1 - P(grade <= k - 1) = expit(lp - theta_k)
    logit_qt_prolonged <- lp_qt_prolonged - logite0
    logit_qt_prolonged_grade2 <- lp_qt_prolonged - (logite0 + logitstep1)
    logit_qt_prolonged_grade3 <- lp_qt_prolonged - (logite0 + logitstep1 + logitstep2)

    prob_qt_prolonged <- expit(logit_qt_prolonged)
    prob_qt_prolonged_grade2 <- expit(logit_qt_prolonged_grade2)
    prob_qt_prolonged_grade3 <- expit(logit_qt_prolonged_grade3)

    prob_qt_prolonged ~ add(addSd_prob_qt_prolonged)
    prob_qt_prolonged_grade2 ~ add(addSd_prob_qt_prolonged_grade2)
    prob_qt_prolonged_grade3 ~ add(addSd_prob_qt_prolonged_grade3)
  })
}
