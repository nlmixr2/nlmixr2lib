Ali_2023_TB_dQTcF <- function() {
  description <- paste(
    "Linear mixed-effects model of the change in the Fridericia-corrected QT",
    "interval from the pre-dose value of the same visit (DeltaQTcF, ms) in",
    "children treated for rifampicin-resistant tuberculosis with one or more",
    "QT-prolonging drugs (clofazimine, levofloxacin, moxifloxacin, bedaquiline,",
    "delamanid; MDRPK1 and MDRPK2 studies, Cape Town). DeltaQTcF is a constant",
    "within a visit (time after dose was not retained): a typical value at",
    "2.83 years and a pre-dose QTcF of 363 ms, plus an additive increase when",
    "clofazimine and moxifloxacin are given together, a linear age effect and",
    "a linear effect of the pre-dose QTcF. Additive between-subject and",
    "between-occasion (visit) variability on the intercept and additive",
    "residual error. No PK: drug use enters as regimen indicators.",
    "Companion file Ali_2023_TB_QTcFmax.R (maximum absolute QTcF per visit).",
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
    dosing = "(none; PD-only model driven by regimen indicators, age and the pre-dose QTcF of the visit)",
    concentration = "(observation QTcF is DeltaQTcF, the change from the pre-dose QTcF of the same visit in the Fridericia-corrected QT interval, ms)"
  )

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the intercept linearly as cov_age_e0 * (AGE - 2.83), centred at 2.83 years (Ali 2023 Table 3 footnote equations). The cohort median at enrolment was 3.9 years (Table 1); the paper does not say what 2.83 years is the median of.",
      source_name = "age"
    ),
    QTC_BL = list(
      description = "Pre-dose Fridericia-corrected QT interval of the same visit (QTcF0), mean of a triplicate ECG",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = "Fridericia correction (QT / RR^(1/3)). The pre-dose QTcF of the ECG visit, not a pre-treatment baseline: children had been on treatment for 2 to 16 weeks at enrolment and no pre-treatment ECG was taken (Ali 2023 Discussion). It is therefore visit-specific; supply the value of each visit on its rows. Enters as cov_qtc_bl_e0 * (QTC_BL - 363) / 10, i.e. the coefficient is per 10 ms (Table 3 footnote equations).",
      source_name = "QTcF0"
    ),
    CONMED_CLOFAZIMINE = list(
      description = "1 = receiving clofazimine at the time of the ECG visit, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Clofazimine is a regimen drug here, not a co-medication of a victim drug. Only its product with CONMED_MOXIFLOXACIN enters the final model. Children on clofazimine had received it for a mean of 46.5 (alone), 71 (with moxifloxacin) and 68.5 (with bedaquiline) days before the ECG (Ali 2023 Results; Table S1).",
      source_name = "CFZ"
    ),
    CONMED_MOXIFLOXACIN = list(
      description = "1 = receiving moxifloxacin at the time of the ECG visit, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Only its product with CONMED_CLOFAZIMINE enters the final model (the 'CFZ+MFX' indicator of Ali 2023 Table 3 and supplemental Table S2). Moxifloxacin and levofloxacin were never given together; local guidelines used moxifloxacin from 8 years of age and levofloxacin below 8 years.",
      source_name = "MFX"
    ),
    OCC = list(
      description = "ECG visit (occasion) number, selecting the between-occasion eta on the intercept: 1, 2 or 3. Any other value (for example 0) drops the between-occasion term.",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- decomposed in model() into oc1 = (OCC == 1), oc2 = (OCC == 2), oc3 = (OCC == 3)",
      notes = "Ali 2023 estimates one between-occasion variance with the visit as the occasion (supplemental Table S3A footnote: 'between subjects and occasion (visit) variabilities'). 63 children had an ECG at visit 1, 50 at visit 2 and one at visit 3 (Results), so three occasion slots are encoded, sharing one variance. Every post-dose ECG of a visit shares that visit's OCC value.",
      source_name = "visit"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Screened (female sex +4.5 ms, not significant, supplemental Table S3B); not retained."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Significant in univariate analysis (+0.4 ms/kg, supplemental Table S3B) but not in the multivariate model (Results)."
    ),
    CONMED_LEVOFLOXACIN = list(
      description = "1 = receiving levofloxacin at the time of the ECG visit, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Separate intercepts for levofloxacin-based and other regimens were estimated a priori and merged in the final model (no significant difference, delta-OFV -3.39, P = 0.0654, Results). The clofazimine+levofloxacin indicator and the daily levofloxacin dose (-0.4 ms per mg/kg) were significant in univariate analysis only (supplemental Tables S3A, S3B)."
    ),
    CONMED_BEDAQUILINE = list(
      description = "1 = receiving bedaquiline at the time of the ECG visit, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "The clofazimine+bedaquiline indicator was significant in univariate analysis only (Results; supplemental Table S3A)."
    ),
    CONMED_DELAMANID = list(
      description = "1 = receiving delamanid at the time of the ECG visit, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Not tested: only 7 children received delamanid (Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 88L,
    n_studies = 2L,
    n_observations = "442 post-dose ECG measurements (mean of triplicates) in 159 patient-visits",
    age_range = "0.5-15.7 years (2.5th-97.5th percentile); 55 of 88 (62.5%) under 5 years",
    age_median = "3.9 years",
    weight_range = "6.6-51.6 kg (2.5th-97.5th percentile)",
    weight_median = "13.8 kg",
    height_median = "96.2 cm (64.7-164.3)",
    sex_female_pct = 53.4,
    race_ethnicity = "Not reported; Western Cape, South Africa",
    disease_state = "Probable or confirmed rifampicin-resistant tuberculosis, on routine second-line treatment for 2 to 16 weeks at enrolment; 8 of 88 (9.1%) living with HIV.",
    dose_range = "Routine national-guideline doses; median (2.5th-97.5th) at ECG sampling: moxifloxacin 11.8 (8.9-16.9) mg/kg daily, clofazimine 31 (13-47) mg/kg weekly, bedaquiline 12.1 (5.9-75.3) mg/kg weekly. Any use at the ECG: levofloxacin 71.6%, clofazimine 70.5%, moxifloxacin 67.0%; clofazimine + moxifloxacin 36.4%.",
    regions = "South Africa (Cape Town)",
    notes = "MDRPK1 (2011-2015; ECG pre-dose and 2 h post-dose) and MDRPK2 (2016-2020; ECG pre-dose and 1, 4 and 10 h post-dose) prospective observational studies (Ali 2023 Methods, Table 1). Triplicate 12-lead ECGs, QTcF = QT / RR^(1/3). Fitted in NONMEM 7.4."
  )

  ini({
    # Ali 2023 Table 3 (final model of the change in QTcF after dose).
    e0 <- 3.7
    label("Typical DeltaQTcF at 2.83 years and pre-dose QTcF 363 ms, without clofazimine+moxifloxacin (ms)") # Table 3 'Typical DeltaQTcF in all participants, thetaTYP (ms)' = 3.7 (RSE 44.6%)
    cov_clofazimine_moxifloxacin_e0 <- 13.0
    label("Additive increase in DeltaQTcF with clofazimine and moxifloxacin together (ms)") # Table 3 'Effect of taking both clofazimine and moxifloxacin on DeltaQTcF, thetaCFZ+MFX (ms)' = 13.0 (RSE 55.4%)
    cov_age_e0 <- 1.3
    label("Additive effect of age on DeltaQTcF, per year from 2.83 years (ms/year)") # Table 3 'Effect of age on DeltaQTcF, thetaage (ms/yr)' = 1.3 (RSE 24.6%)
    cov_qtc_bl_e0 <- -3.4
    label("Additive effect of pre-dose QTcF on DeltaQTcF, per 10 ms from 363 ms (ms/(10 ms))") # Table 3 'Effect of predose QTcF on DeltaQTcF, thetaQTcF0 (ms/10 ms)' = -3.4 (RSE 14.0%)

    # Variability is additive on the ms scale (Methods). Table 3 reports the
    # random effects in ms, i.e. as SDs; the variances are their squares.
    etae0 ~ 51.84 # Table 3 'Between-subject variability, etaBSV (ms)' = 7.2 (RSE 20.8%), squared

    # One between-occasion variance shared by the visits (NONMEM BLOCK(1) SAME).
    etaiov_e0_1 ~ 84.64 # Table 3 'Between-occasion variability, etaBOV (ms)' = 9.2 (RSE 12.8%), squared
    etaiov_e0_2 ~ fixed(84.64) # same variance as etaiov_e0_1 (Table 3 single 'etaBOV' row)
    etaiov_e0_3 ~ fixed(84.64) # same variance as etaiov_e0_1 (Table 3 single 'etaBOV' row)

    addSd <- 11.1
    label("Additive residual error SD on DeltaQTcF (ms)") # Table 3 'Residual additive error, epsilon (ms)' = 11.1 (RSE 4.2%)
  })

  model({
    # Covariate centring values printed in the Table 3 footnote equations.
    age_ref <- 2.83
    qtc_bl_ref <- 363

    # Clofazimine and moxifloxacin given together (the 'CFZ+MFX' indicator).
    cfz_mfx <- CONMED_CLOFAZIMINE * CONMED_MOXIFLOXACIN

    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_e0 <- oc1 * etaiov_e0_1 + oc2 * etaiov_e0_2 + oc3 * etaiov_e0_3

    # The Table 3 footnote prints the non-levofloxacin branch as
    # thetaTYP * (1 + thetaCFZ+MFX) without the indicator, which read
    # literally would give 3.7 * 14 = 51.8 ms. The Results text ('a 13.0-ms
    # (3.5-fold) increase in DeltaQTcF') and the supplemental Table S2
    # equation 'thetaCFZ+MFX x CFZ+MFX' make it an additive 13.0 ms increase
    # gated by the indicator; 13.0 / 3.7 = 3.5 is the fold change.
    QTcF <- e0 + etae0 + iov_e0 +
      cov_clofazimine_moxifloxacin_e0 * cfz_mfx +
      cov_age_e0 * (AGE - age_ref) +
      cov_qtc_bl_e0 * (QTC_BL - qtc_bl_ref) / 10
    QTcF ~ add(addSd)
  })
}
