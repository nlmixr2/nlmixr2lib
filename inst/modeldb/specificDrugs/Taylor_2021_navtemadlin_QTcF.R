Taylor_2021_navtemadlin_QTcF <- function() {
  description <- paste(
    "Linear mixed-effects concentration-QTc model for the MDM2 antagonist",
    "navtemadlin (KRT-232, formerly AMG 232) in 130 adults with advanced",
    "TP53 wild-type solid tumors or multiple myeloma (phase 1 study",
    "20120106) or relapsed/refractory acute myeloid leukemia (phase 1b",
    "study 20120234) receiving 15-480 mg once daily. The endpoint is the",
    "change from baseline in the Fridericia-corrected QT interval",
    "(DeltaQTcF, ms): DeltaQTcF = (e0 + etae0) + slope *",
    "CP_NAVTEMADLIN_NGML + cov_qtc_bl_e0 * (QTC_BL - 413.2) + eps, with",
    "intercept -2.14 ms, slope 0.00214 ms/(ng/mL) and baseline-QTcF",
    "coefficient -0.140 ms/ms. Additive random effect on the intercept",
    "only (SD 7.76 ms). Additive residual SD 10.7 ms in study 20120106,",
    "multiplied by 1.54 in the AML study 20120234 (STUDY_20120234). No",
    "placebo arm and no nominal-time term, so the typical prediction at",
    "the cohort-mean baseline is e0 + slope * C (2.04 ms at the 1951 ng/mL",
    "day-7 mean Cmax of 480 mg once daily in solid tumors). PD-only model:",
    "the navtemadlin plasma concentration is supplied as the time-varying",
    "covariate CP_NAVTEMADLIN_NGML (ng/mL).",
    sep = " "
  )

  reference <- paste(
    "Taylor A, Lee D, Allard M, Poland B, Greg Slatter J.",
    "Phase 1 Concentration-QTc and Cardiac Safety Analysis of the MDM2",
    "Antagonist KRT-232 in Patients With Advanced Solid Tumors, Multiple",
    "Myeloma, or Acute Myeloid Leukemia. Clin Pharmacol Drug Dev.",
    "2021;10(8):918-926. doi:10.1002/cpdd.903.",
    sep = " "
  )

  vignette <- "Taylor_2021_navtemadlin_QTcF"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external navtemadlin plasma-concentration covariate)",
    concentration = "(observation QTcF is the CHANGE FROM BASELINE in the Fridericia-corrected QT interval, DeltaQTcF, in ms; driving covariate CP_NAVTEMADLIN_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_NAVTEMADLIN_NGML = list(
      description = "Instantaneous total navtemadlin (KRT-232, parent) plasma concentration at the time of each ECG observation, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the linear term slope * CP_NAVTEMADLIN_NGML; Taylor 2021 Table 2 reports the slope in ms per ng/mL ('Conc is KRT-232 concentration in ng/mL', Results), so no in-model unit rescaling is required.",
        "In the source analysis this was the observed concentration of a PK sample time-matched to the ECG (pairs more than 30 min apart were excluded); lower limit of quantitation 0.5 ng/mL (study 20120106) and 1 ng/mL (study 20120234).",
        "Observed range roughly 0-8000 ng/mL (Figure 4). Population-PK-simulated day-7 mean Cmax at 480 mg once daily: 1951 ng/mL in solid tumors and 3108 ng/mL in AML (Results 'Concentration-QTc Predictions').",
        "The acyl glucuronide metabolite M1 was not modelled."
      ),
      source_name = "C_ij / Conc (KRT-232 plasma concentration)"
    ),
    QTC_BL = list(
      description = "Patient's pre-dose baseline Fridericia-corrected QT interval (QTc_i,j=0). Time-fixed per patient. Enters the intercept as the centered term cov_qtc_bl_e0 * (QTC_BL - 413.2); set QTC_BL = 413.2 ms for the typical patient.",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Fridericia correction QTcF = QT / RR^(1/3), QT in ms and RR in s, from triplicate 12-lead ECGs read centrally (Methods 'Electrocardiographic Measurements').",
        "Centering reference: the equation centers on 'mean baseline QTcF (the overall mean in the data set)' (Results), which is not printed. The Results report the mean (SD) baseline QTcF as 411.5 (20.9) ms for the 104 study-20120106 patients and 420.2 (13.5) ms for the 26 study-20120234 patients; their patient-weighted mean (104 * 411.5 + 26 * 420.2) / 130 = 413.24 ms is used, rounded to 413.2 ms."
      ),
      source_name = "QTc_i,j=0 / baseline QTcF"
    ),
    STUDY_20120234 = list(
      description = "Study indicator: 1 = record from study 20120234 (Study B; relapsed/refractory AML), 0 = record from study 20120106 (Study A; advanced solid tumors or multiple myeloma).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (study 20120106)",
      notes = paste(
        "Selects the residual SD only: addSd (10.7 ms) in study 20120106 and addSd * cov_study_20120234_addSd (10.7 * 1.54 = 16.5 ms) in study 20120234 (Table 2; 'Residual error SD for Study B was estimated to be 54% higher than that for Study A', Results).",
        "Study, gender and tumor type were tested on the intercept and slope and none was retained.",
        "Does not change the typical prediction."
      ),
      source_name = "Study B (study effect on residual error)"
    )
  )

  covariatesDataExcluded <- list(
    DIS_AML = list(
      description = "Acute myeloid leukemia (tumor type tested as AML, solid tumor, or multiple myeloma).",
      units = "(binary)",
      type = "binary",
      notes = "Tested on the intercept and slope and not retained ('No significant effects of study, gender, or tumor type were identified on the intercept or slope', Results); no estimate reported. The study (and therefore the AML population) does enter the residual SD, as STUDY_20120234."
    ),
    SEXF = list(
      description = "Sex (1 = female).",
      units = "(binary)",
      type = "binary",
      notes = "Gender tested on the intercept and slope and not retained; no estimate reported."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 130L,
    n_studies = 2L,
    n_observations = 1427L,
    age_range = "not reported",
    weight_range = "not reported",
    sex_female_pct = 47,
    race_ethnicity = "not reported",
    disease_state = paste(
      "Advanced TP53 wild-type solid tumors or multiple myeloma (study",
      "20120106 / NCT01723020, n = 104 in the analysis) or relapsed/refractory",
      "acute myeloid leukemia (study 20120234 / NCT02016729, monotherapy arm,",
      "n = 26)."
    ),
    dose_range = paste(
      "Oral navtemadlin once daily, 7 days on per cycle: 15-480 mg in",
      "21-day cycles (study 20120106; 240 mg in the expansion part) and 60,",
      "90, 180, 240 or 360 mg in 14-day cycles (study 20120234)."
    ),
    regions = "United States",
    notes = paste(
      "1427 post-baseline time-matched concentration-QTcF pairs (PK sample within 30 min of the ECG).",
      "50% female in study 20120106 and 35% in study 20120234 (47% overall, derived).",
      "Mean (SD) baseline QTcF 411.5 (20.9) ms in study 20120106 and 420.2 (13.5) ms in study 20120234.",
      "No placebo control. Fitted in R 3.5.2. Marginal R-squared 0.0634, conditional R-squared 0.385."
    )
  )

  ini({
    # Taylor 2021 Methods 'Concentration-QTc Methodology' equation:
    #   DeltaQTc_ij = (theta0 + eta0_i) + (theta1 + eta1_i) * C_ij
    #               + theta2 * (QTc_i,j=0 - QTc0,mean) + eps_ij
    # The final model dropped the slope random effect (Results). All values
    # from Table 2; every parameter is on the linear ms scale.

    e0 <- -2.14
    label("Intercept on DeltaQTcF at zero concentration and mean baseline QTcF (ms)")
    # Table 2 'Intercept (ms)' = -2.14 (SE 0.811), RSE 37.9%

    slope <- 0.00214
    label("Concentration-DeltaQTcF slope (ms/(ng/mL))")
    # Table 2 'Concentration slope (ms/[ng/mL])' = 0.00214 (SE 0.000445), RSE 20.8%

    cov_qtc_bl_e0 <- -0.140
    label("Effect of centered baseline QTcF on the intercept (ms/ms)")
    # Table 2 'Baseline QTcF coefficient' = -0.140 (SE 0.0378), RSE 27.0%

    # Table 2 'Intercept BSV SD (ms)' = 7.76 (SE 0.593); variance 7.76^2 = 60.2176
    etae0 ~ 60.2176

    addSd <- 10.7
    label("Additive residual error SD on DeltaQTcF in study 20120106 (ms)")
    # Table 2 'Residual error SD, Study A (ms)' = 10.7 (SE 0.237)

    cov_study_20120234_addSd <- 1.54
    label("Multiplier on the residual SD for study 20120234 (unitless)")
    # Table 2 'Ratio of residual error SD, Study A:B' = 1.54 (SE 0.0744); Results: Study B SD is 54% higher than Study A
  })

  model({
    # Baseline QTcF centered on the patient-weighted mean of the two study
    # means reported in the Results (413.2 ms).
    qtc_bl_ref <- 413.2
    qtc_bl_centered <- QTC_BL - qtc_bl_ref

    e0_i <- e0 + etae0 + cov_qtc_bl_e0 * qtc_bl_centered

    # Study-specific residual SD
    addSd_i <- addSd * (1 + (cov_study_20120234_addSd - 1) * STUDY_20120234)

    # Change from baseline in QTcF (ms)
    QTcF <- e0_i + slope * CP_NAVTEMADLIN_NGML
    QTcF ~ add(addSd_i)
  })
}
