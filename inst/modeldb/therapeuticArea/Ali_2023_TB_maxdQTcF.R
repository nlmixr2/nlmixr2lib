Ali_2023_TB_maxdQTcF <- function() {
  description <- paste(
    "Multivariate linear regression (ordinary least squares, no random",
    "effects) of the maximum change in the Fridericia-corrected QT interval",
    "from pre-dose (maximum DeltaQTcF, ms), one value per child taken over",
    "all of the child's visits, in children treated for rifampicin-resistant",
    "tuberculosis with one or more QT-prolonging drugs (MDRPK1 and MDRPK2",
    "studies, Cape Town). An intercept at 2.83 years and a pre-dose QTcF of",
    "363 ms, plus an additive increase when clofazimine and moxifloxacin are",
    "given together, a linear age effect and a linear effect of the pre-dose",
    "QTcF. The residual SD is not reported, so the file is a typical-value",
    "model. Companion files Ali_2023_TB_dQTcF.R and Ali_2023_TB_QTcFmax.R",
    "(the paper's mixed-effects models).",
    sep = " "
  )
  reference <- paste(
    "Ali AM, Radtke KK, Hesseling AC, Winckler J, Schaaf HS, Draper HR,",
    "Solans BP, van der Laan L, Hughes J, Fourie B, Nielsen J,",
    "Garcia-Prats AJ, Savic RM. QT Interval Prolongation with One or More",
    "QT-Prolonging Agents Used as Part of a Multidrug Regimen for",
    "Rifampicin-Resistant Tuberculosis Treatment: Findings from Two",
    "Pediatric Studies. Antimicrob Agents Chemother. 2023;67(7):e01448-22.",
    "doi:10.1128/aac.01448-22",
    sep = " "
  )
  vignette <- "Ali_2023_TB_QTcF"
  units <- list(
    time = "h",
    dosing = "(none; regression driven by regimen indicators, age and the pre-dose QTcF)",
    concentration = "(observation QTcF is the maximum DeltaQTcF of a child over all visits, ms)"
  )

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as cov_age_e0 * (AGE - 2.83) (supplemental Table S2 equation).",
      source_name = "Age"
    ),
    QTC_BL = list(
      description = "Pre-dose Fridericia-corrected QT interval (QTcF0), mean of a triplicate ECG",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = "Fridericia correction. 'QTcF at pre-dose (or time after dose = 0)' (supplemental Table S2 footnote); not a pre-treatment baseline. The paper does not say which visit's pre-dose value is used when a child had several visits. Enters as cov_qtc_bl_e0 * (QTC_BL - 363) / 10.",
      source_name = "QTcF0"
    ),
    CONMED_CLOFAZIMINE = list(
      description = "1 = received clofazimine, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Only its product with CONMED_MOXIFLOXACIN enters the regression ('CFZ+MFX (1: yes, 0: no)', supplemental Table S2).",
      source_name = "CFZ"
    ),
    CONMED_MOXIFLOXACIN = list(
      description = "1 = received moxifloxacin, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Only its product with CONMED_CLOFAZIMINE enters the regression.",
      source_name = "MFX"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Univariate 'Gender' +0.4 ms (95% CI -6.4 to 7.2), not retained (supplemental Table S2)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Univariate +0.2 ms/kg (95% CI -0.1 to 0.6), not retained (supplemental Table S2)."
    ),
    CONMED_LEVOFLOXACIN = list(
      description = "1 = received levofloxacin, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Univariate LFX -1.4 ms, CFZ+LFX -4.1 ms and CFZ+LFX+BDQ -3.8 ms, none retained (supplemental Table S2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 88L,
    n_studies = 2L,
    n_observations = "one maximum DeltaQTcF per child over all patient-visits",
    age_range = "0.5-15.7 years (2.5th-97.5th percentile)",
    age_median = "3.9 years",
    weight_range = "6.6-51.6 kg (2.5th-97.5th percentile)",
    sex_female_pct = 53.4,
    race_ethnicity = "Not reported; Western Cape, South Africa",
    disease_state = "Probable or confirmed rifampicin-resistant tuberculosis on routine second-line treatment; 8 of 88 (9.1%) living with HIV.",
    dose_range = "Routine national-guideline doses; see Ali_2023_TB_dQTcF for the dose summary.",
    regions = "South Africa (Cape Town)",
    notes = "Same cohort as Ali_2023_TB_dQTcF. Fitted by linear regression (Methods 'Linear models'); the software for this step is not stated (STATA, R and NONMEM were used in the paper)."
  )

  ini({
    # Ali 2023 supplemental Table S2, 'Multivariate analysis' column.
    e0 <- 14.5
    label("Maximum DeltaQTcF at 2.83 years and pre-dose QTcF 363 ms, without clofazimine+moxifloxacin (ms)") # Table S2 'Intercept (ms)' = 14.5 (95% CI 10.1, 18.9)
    cov_clofazimine_moxifloxacin_e0 <- 13.4
    label("Additive increase in maximum DeltaQTcF with clofazimine and moxifloxacin together (ms)") # Table S2 'theta, CFZ+MFX' = 13.4 (95% CI 6.1, 20.7); Results 'The maximum DeltaQTcF was 13.4 ms greater in CFZ+MFX recipients'
    cov_age_e0 <- 1.1
    label("Additive effect of age on maximum DeltaQTcF, per year from 2.83 years (ms/year)") # Table S2 'theta, Age (ms per year)' = 1.1 (95% CI 0.3, 1.9)
    cov_qtc_bl_e0 <- -2.1
    label("Additive effect of pre-dose QTcF on maximum DeltaQTcF, per 10 ms from 363 ms (ms/(10 ms))") # Table S2 'theta, QTcF0 (ms/10 ms)' = -2.1 (95% CI -3.3, -0.9)

    addSd <- fixed(0)
    label("Residual error SD of the regression; not reported in source (ms)")
  })

  model({
    # Centring values printed in the supplemental Table S2 equation.
    age_ref <- 2.83
    qtc_bl_ref <- 363

    cfz_mfx <- CONMED_CLOFAZIMINE * CONMED_MOXIFLOXACIN

    QTcF <- e0 + cov_clofazimine_moxifloxacin_e0 * cfz_mfx +
      cov_age_e0 * (AGE - age_ref) +
      cov_qtc_bl_e0 * (QTC_BL - qtc_bl_ref) / 10
    QTcF ~ add(addSd)
  })
}
