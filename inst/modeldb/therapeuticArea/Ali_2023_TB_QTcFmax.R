Ali_2023_TB_QTcFmax <- function() {
  description <- paste(
    "Linear mixed-effects model of the maximum absolute Fridericia-corrected",
    "QT interval after drug administration in a visit (QTcFmax, ms) in",
    "children treated for rifampicin-resistant tuberculosis with one or more",
    "QT-prolonging drugs (clofazimine, levofloxacin, moxifloxacin, bedaquiline,",
    "delamanid; MDRPK1 and MDRPK2 studies, Cape Town). A typical value at",
    "2.83 years, plus an additive increase when clofazimine and moxifloxacin",
    "are given together and a linear age effect. Additive between-subject",
    "variability on the intercept and additive residual error; one",
    "observation per patient-visit. No PK: drug use enters as regimen",
    "indicators. Companion file Ali_2023_TB_dQTcF.R (change in QTcF from",
    "pre-dose).",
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
    dosing = "(none; PD-only model driven by regimen indicators and age)",
    concentration = "(observation QTcF is QTcFmax, the maximum absolute Fridericia-corrected QT interval after drug administration in a visit, ms)"
  )

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the intercept linearly as cov_age_e0 * (AGE - 2.83), centred at 2.83 years (Ali 2023 Table 4 footnote equations). The cohort median at enrolment was 3.9 years (Table 1).",
      source_name = "age"
    ),
    CONMED_CLOFAZIMINE = list(
      description = "1 = receiving clofazimine at the time of the ECG visit, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Clofazimine is a regimen drug here, not a co-medication of a victim drug. Only its product with CONMED_MOXIFLOXACIN enters the final model.",
      source_name = "CFZ"
    ),
    CONMED_MOXIFLOXACIN = list(
      description = "1 = receiving moxifloxacin at the time of the ECG visit, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Only its product with CONMED_CLOFAZIMINE enters the final model (the 'CFZ+MFX' indicator of Ali 2023 Table 4). Moxifloxacin and levofloxacin were never given together.",
      source_name = "MFX"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Screened (female sex +8.8 ms, RSE 68.3%, not significant, supplemental Table S4); not retained."
    ),
    CONMED_LEVOFLOXACIN = list(
      description = "1 = receiving levofloxacin at the time of the ECG visit, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Univariate intercepts were 390 ms (levofloxacin-based) and 397 ms (other regimens) (supplemental Table S4); the final model (Table 4) has a single typical value. The clofazimine+levofloxacin indicator (-9.8 ms) was significant in univariate analysis only."
    ),
    CONMED_BEDAQUILINE = list(
      description = "1 = receiving bedaquiline at the time of the ECG visit, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Bedaquiline use was associated with a 23.1-ms increase in univariate analysis (delta-OFV -9.14) but was not significant after controlling for age (Results; supplemental Table S4)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 88L,
    n_studies = 2L,
    n_observations = "159 patient-visits (one QTcFmax per visit)",
    age_range = "0.5-15.7 years (2.5th-97.5th percentile); 55 of 88 (62.5%) under 5 years",
    age_median = "3.9 years",
    weight_range = "6.6-51.6 kg (2.5th-97.5th percentile)",
    weight_median = "13.8 kg",
    sex_female_pct = 53.4,
    race_ethnicity = "Not reported; Western Cape, South Africa",
    disease_state = "Probable or confirmed rifampicin-resistant tuberculosis, on routine second-line treatment for 2 to 16 weeks at enrolment; 8 of 88 (9.1%) living with HIV.",
    dose_range = "Routine national-guideline doses; see Ali_2023_TB_dQTcF for the dose summary.",
    regions = "South Africa (Cape Town)",
    notes = "Same cohort as Ali_2023_TB_dQTcF. QTcFmax is the largest individual post-dose QTcF of a visit (Table 2 footnote: 'The maximum QTcF was calculated using individual QTcF measures'). Fitted in NONMEM 7.4."
  )

  ini({
    # Ali 2023 Table 4 (final model of the maximum absolute QTcF).
    e0 <- 380
    label("Typical QTcFmax at 2.83 years without clofazimine+moxifloxacin (ms)") # Table 4 'Typical QTcFmax, thetaTYP (ms)' = 380 (RSE 0.7%)
    cov_clofazimine_moxifloxacin_e0 <- 13.0
    label("Additive increase in QTcFmax with clofazimine and moxifloxacin together (ms)") # Table 4 'Effect of taking both clofazimine and moxifloxacin on QTcFmax, thetaCFZ+MFX (ms)' = 13.0 (RSE 26.9%)
    cov_age_e0 <- 3.8
    label("Additive effect of age on QTcFmax, per year from 2.83 years (ms/year)") # Table 4 'Effect of age on QTcFmax, thetaage (ms/yr)' = 3.8 (RSE 12.8%)

    # Variability is additive on the ms scale (Methods); Table 4 reports SDs.
    etae0 ~ 342.25 # Table 4 'Between-subject variability, etaBSV (ms)' = 18.5 (RSE 11.1%), squared

    addSd <- 14.2
    label("Additive residual error SD on QTcFmax (ms)") # Table 4 'Residual additive error, epsilon (ms)' = 14.2 (RSE 8.7%)
  })

  model({
    # Age centring value printed in the Table 4 footnote equations.
    age_ref <- 2.83

    cfz_mfx <- CONMED_CLOFAZIMINE * CONMED_MOXIFLOXACIN

    # The Table 4 footnote prints the non-levofloxacin branch as
    # thetaTYP * (1 + thetaCFZ/MFX) without the indicator, which read
    # literally would give 380 * 14 ms. The Results text ('CFZ+MFX was
    # significantly associated with a 13.0-ms increase in QTcFmax') makes
    # it an additive 13.0 ms increase gated by the indicator.
    QTcF <- e0 + etae0 + cov_clofazimine_moxifloxacin_e0 * cfz_mfx +
      cov_age_e0 * (AGE - age_ref)
    QTcF ~ add(addSd)
  })
}
