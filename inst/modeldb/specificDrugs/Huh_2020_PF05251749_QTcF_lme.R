Huh_2020_PF05251749_QTcF_lme <- function() {
  description <- paste(
    "Linear mixed-effects concentration-QTc model of the absolute",
    "Fridericia-corrected QT interval (QTcF, ms) for the casein kinase 1",
    "delta/epsilon inhibitor PF-05251749 in healthy adults of the",
    "single- and multiple-ascending-dose phase I studies B8001001 and",
    "B8001002 (Huh 2020, final LME model of Table 1, Eq. 1). QTcF =",
    "QTcF0 + eta + NMTM(nominal time since first dose) + SEXF + P1002 +",
    "(slope + eta) * C + eps: one free fixed effect for each of 25 nominal",
    "times relative to the day-1 pre-dose reference, additive sex and",
    "study shifts, additive IIV on the intercept and the slope and an",
    "additive residual error. Slope 0.00136 ms per ng/mL. PD-only: the",
    "PF-05251749 plasma concentration is the time-varying covariate",
    "CP_PF05251749_NGML (0 on placebo records). The companion file",
    "Huh_2020_PF05251749_QTcF_nlme is the paper's final nonlinear model,",
    "which replaces the nominal-time effects by a two-harmonic cosine",
    "circadian rhythm.",
    sep = " "
  )
  reference <- paste(
    "Huh Y, Chen D, Riley S, Chang C, Nicholas T. (2020). Evaluation of QT",
    "liability for PF-05251749 in the presence of potential circadian",
    "rhythm modification. CPT Pharmacometrics Syst Pharmacol 9(1):60-69.",
    "doi:10.1002/psp4.12483.",
    "Parameter estimates from Table 1; model equation from Eq. 1.",
    sep = " "
  )
  vignette <- "Huh_2020_PF05251749_QTc"
  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external PF-05251749 plasma-concentration covariate)",
    concentration = "(observation QTcF is the absolute Fridericia-corrected QT interval, ms; the driving covariate CP_PF05251749_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_PF05251749_NGML = list(
      description = "PF-05251749 plasma concentration at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as (slope + etaslope) * CP_PF05251749_NGML; the slope is",
        "reported in ms/ng/mL, so no in-model rescaling. Huh 2020 Eq. 1 uses",
        "the observed concentration around the time of each ECG; placebo",
        "records carry 0. The supratherapeutic 750 mg once-daily",
        "steady-state mean Cmax is 4292 ng/mL (Supplementary R simulation",
        "scripts, 'SS750Cmax')."
      ),
      source_name = "conc (Eq. 1); CON1 in the Supplementary data sets"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Table 1 'SEXF' is the mean baseline QTcF difference for females relative to males (+16.5 ms). Source column SEX (1 = male, 2 = female).",
      source_name = "SEX"
    ),
    STUDY_B8001002 = list(
      description = "Indicator that a record belongs to the multiple-ascending-dose study B8001002 (1) rather than the single-ascending-dose study B8001001 (0).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (study B8001001)",
      notes = "Table 1 'P1002' is the mean baseline QTcF difference for study B8001002 relative to study B8001001 (-19.9 ms). Source column PROT (1001 or 1002).",
      source_name = "PROT"
    ),
    NTIME_FIRSTDOSE = list(
      description = "Protocol-scheduled (nominal) time of the ECG in hours since the first dose of the study period.",
      units = "h",
      type = "categorical",
      reference_category = "0 (day-1 pre-dose)",
      notes = paste(
        "The index m of Eq. 1 ('m indexes the nominal time since first",
        "dose'). Equals 24 * (day - 1) + nominal hour after that day's dose,",
        "so day-7 pre-dose is 144 h and day-14 pre-dose 312 h; each",
        "single-dose crossover period of B8001001 is a day 1. The 25",
        "non-reference levels are 0.5, 1.5, 2.5, 3, 4, 5, 8, 12, 24, 48, 73.5,",
        "144, 144.5, 145.5, 147, 149, 168, 217.5, 312, 312.5, 313.5, 315, 317,",
        "336 and 360 h. model() matches the supplied value exactly; any other",
        "value carries no time effect (the reference). Distinct from the",
        "registered NTIME, which is whole hours after the MOST RECENT dose:",
        "day-7 pre-dose (144 h) and day-1 24 h (24 h) are both 24 h after the",
        "most recent dose but carry different effects here. A single-paper",
        "column, not in the canonical register."
      ),
      source_name = "nominal time since first dose (NMTM index m); DAYP and NTPD in the Supplementary data sets"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 128L,
    n_studies = 2L,
    sex_female_pct = 11.6,
    disease_state = "Healthy adults.",
    dose_range = paste(
      "Study B8001001: single oral doses of 3, 10, 30, 100, 250, 500 and",
      "1000 mg or placebo (crossover; one fed group; a 500 mg",
      "cerebrospinal-fluid cohort and a 500 mg milled/unmilled",
      "bioavailability cohort). Study B8001002: 50, 100, 200, 400, 500 and",
      "750 mg once daily for 14 days or placebo, dosed in the morning (Part",
      "A) or the evening (Part B)."
    ),
    regions = "Not reported (Pfizer phase I studies).",
    notes = paste(
      "Pooled concentration-QTc data of the phase I studies B8001001 (N = 32)",
      "and B8001002 (N = 96) (Table S1). Age, weight and race are not",
      "reported. The female percentage is that of the Supplementary data",
      "set 1, which carries the analysis design (15 of 129 subjects female,",
      "all in B8001002)."
    )
  )

  ini({
    # Table 1, final LME model (Eq. 1).
    e0 <- 410
    label("Intercept QTcF0: mean QTcF without drug or covariate effects at day-1 pre-dose (ms)") # Table 1 'QTcF0 (millisecond)' = 410 (RSE 0.671%)

    # Nominal-time effects NMTM_m relative to nominal time 0 (Table 1).
    cov_ntime_firstdose0p5_e0 <- -2.60
    label("Nominal-time effect at 0.5 h since first dose (ms)") # Table 1 'NMTM0.5' = -2.60 (RSE 29.7%)
    cov_ntime_firstdose1p5_e0 <- -0.601
    label("Nominal-time effect at 1.5 h since first dose (ms)") # Table 1 'NMTM1.5' = -0.601 (RSE 129%)
    cov_ntime_firstdose2p5_e0 <- -1.73
    label("Nominal-time effect at 2.5 h since first dose (ms)") # Table 1 'NMTM2.5' = -1.73 (RSE 56.4%)
    cov_ntime_firstdose3_e0 <- 2.91
    label("Nominal-time effect at 3 h since first dose (ms)") # Table 1 'NMTM3' = 2.91 (RSE 32.3%)
    cov_ntime_firstdose4_e0 <- 1.05
    label("Nominal-time effect at 4 h since first dose (ms)") # Table 1 'NMTM4' = 1.05 (RSE 91.6%)
    cov_ntime_firstdose5_e0 <- 7.16
    label("Nominal-time effect at 5 h since first dose (ms)") # Table 1 'NMTM5' = 7.16 (RSE 13.0%)
    cov_ntime_firstdose8_e0 <- -3.53
    label("Nominal-time effect at 8 h since first dose (ms)") # Table 1 'NMTM8' = -3.53 (RSE 26.8%)
    cov_ntime_firstdose12_e0 <- -1.68
    label("Nominal-time effect at 12 h since first dose (ms)") # Table 1 'NMTM12' = -1.68 (RSE 57.7%)
    cov_ntime_firstdose24_e0 <- -0.643
    label("Nominal-time effect at 24 h since first dose (ms)") # Table 1 'NMTM24' = -0.643 (RSE 115%)
    cov_ntime_firstdose48_e0 <- -6.28
    label("Nominal-time effect at 48 h since first dose (ms)") # Table 1 'NMTM48' = -6.28 (RSE 17.7%)
    cov_ntime_firstdose73p5_e0 <- 0.263
    label("Nominal-time effect at 73.5 h since first dose, day 4 1.5 h post-dose (ms)") # Table 1 'NMTM73.5' = 0.263 (RSE 379%)
    cov_ntime_firstdose144_e0 <- -0.497
    label("Nominal-time effect at 144 h since first dose, day-7 pre-dose (ms)") # Table 1 'NMTM144' = -0.497 (RSE 192%)
    cov_ntime_firstdose144p5_e0 <- -2.24
    label("Nominal-time effect at 144.5 h since first dose (ms)") # Table 1 'NMTM144.5' = -2.24 (RSE 44.0%)
    cov_ntime_firstdose145p5_e0 <- 1.41
    label("Nominal-time effect at 145.5 h since first dose (ms)") # Table 1 'NMTM145.5' = 1.41 (RSE 70.6%)
    cov_ntime_firstdose147_e0 <- 4.32
    label("Nominal-time effect at 147 h since first dose (ms)") # Table 1 'NMTM147' = 4.32 (RSE 22.6%)
    cov_ntime_firstdose149_e0 <- 5.30
    label("Nominal-time effect at 149 h since first dose (ms)") # Table 1 'NMTM149' = 5.30 (RSE 18.2%)
    cov_ntime_firstdose168_e0 <- -0.581
    label("Nominal-time effect at 168 h since first dose, day-8 pre-dose (ms)") # Table 1 'NMTM168' = -0.581 (RSE 165%)
    cov_ntime_firstdose217p5_e0 <- 3.14
    label("Nominal-time effect at 217.5 h since first dose, day 10 1.5 h post-dose (ms)") # Table 1 'NMTM217.5' = 3.14 (RSE 31.8%)
    cov_ntime_firstdose312_e0 <- -1.37
    label("Nominal-time effect at 312 h since first dose, day-14 pre-dose (ms)") # Table 1 'NMTM312' = -1.37 (RSE 70.5%)
    cov_ntime_firstdose312p5_e0 <- -1.44
    label("Nominal-time effect at 312.5 h since first dose (ms)") # Table 1 'NMTM312.5' = -1.44 (RSE 69.4%)
    cov_ntime_firstdose313p5_e0 <- 1.39
    label("Nominal-time effect at 313.5 h since first dose (ms)") # Table 1 'NMTM313.5' = 1.39 (RSE 72.7%)
    cov_ntime_firstdose315_e0 <- 4.10
    label("Nominal-time effect at 315 h since first dose (ms)") # Table 1 'NMTM315' = 4.10 (RSE 24.2%)
    cov_ntime_firstdose317_e0 <- 5.44
    label("Nominal-time effect at 317 h since first dose (ms)") # Table 1 'NMTM317' = 5.44 (RSE 17.9%)
    cov_ntime_firstdose336_e0 <- -0.877
    label("Nominal-time effect at 336 h since first dose, 24 h after the day-14 dose (ms)") # Table 1 'NMTM336' = -0.877 (RSE 110%)
    cov_ntime_firstdose360_e0 <- -0.149
    label("Nominal-time effect at 360 h since first dose, 48 h after the day-14 dose (ms)") # Table 1 'NMTM369' = -0.149 (RSE 648%); 369 read as 360 (Table S1 day-14 48 h slot; Supplementary data sets DAYP 14, NTPD 48)

    cov_sexf_e0 <- 16.5
    label("Additive shift of the intercept in females, SEXF (ms)") # Table 1 'SEXF (millisecond)' = 16.5 (RSE 26.1%)
    cov_study_b8001002_e0 <- -19.9
    label("Additive shift of the intercept in study B8001002, P1002 (ms)") # Table 1 'P1002 (millisecond)' = -19.9 (RSE 16.2%)

    slope <- 0.00136
    label("Linear PF-05251749 concentration-QTcF slope (ms/(ng/mL))") # Table 1 'Slope (millisecond/ng/mL)' = 0.00136 (RSE 26.0%)

    # Table 1 prints the IIV as SDs (RSEs footnoted as computed on the
    # variance). The Methods state an unstructured covariance, but no
    # covariance is reported, so the two random effects are independent here.
    etae0 ~ 225 # Table 1 'omega int (millisecond)' = 15.0 ms SD -> 15.0^2
    etaslope ~ 2.8561e-06 # Table 1 'omega slope' = 0.00169 ms/(ng/mL) SD -> 0.00169^2

    addSd <- 6.61
    label("Additive residual error SD on QTcF (ms)") # Table 1 'sigma (millisecond)' = 6.61 (RSE 1.53%)
  })

  model({
    # Nominal time since first dose: one indicator per Table 1 level; any
    # other value (including the day-1 pre-dose reference 0) has no effect.
    nt <- NTIME_FIRSTDOSE
    ntime_effect <-
      cov_ntime_firstdose0p5_e0 * (nt == 0.5) +
      cov_ntime_firstdose1p5_e0 * (nt == 1.5) +
      cov_ntime_firstdose2p5_e0 * (nt == 2.5) +
      cov_ntime_firstdose3_e0 * (nt == 3) +
      cov_ntime_firstdose4_e0 * (nt == 4) +
      cov_ntime_firstdose5_e0 * (nt == 5) +
      cov_ntime_firstdose8_e0 * (nt == 8) +
      cov_ntime_firstdose12_e0 * (nt == 12) +
      cov_ntime_firstdose24_e0 * (nt == 24) +
      cov_ntime_firstdose48_e0 * (nt == 48) +
      cov_ntime_firstdose73p5_e0 * (nt == 73.5) +
      cov_ntime_firstdose144_e0 * (nt == 144) +
      cov_ntime_firstdose144p5_e0 * (nt == 144.5) +
      cov_ntime_firstdose145p5_e0 * (nt == 145.5) +
      cov_ntime_firstdose147_e0 * (nt == 147) +
      cov_ntime_firstdose149_e0 * (nt == 149) +
      cov_ntime_firstdose168_e0 * (nt == 168) +
      cov_ntime_firstdose217p5_e0 * (nt == 217.5) +
      cov_ntime_firstdose312_e0 * (nt == 312) +
      cov_ntime_firstdose312p5_e0 * (nt == 312.5) +
      cov_ntime_firstdose313p5_e0 * (nt == 313.5) +
      cov_ntime_firstdose315_e0 * (nt == 315) +
      cov_ntime_firstdose317_e0 * (nt == 317) +
      cov_ntime_firstdose336_e0 * (nt == 336) +
      cov_ntime_firstdose360_e0 * (nt == 360)

    # Huh 2020 Eq. 1: QTcF_ij = QTcF0 + eta_i1 + NMTM_m + COV + (slope + eta_i2) * conc_ij + eps_ij
    e0_i <- e0 + etae0 + ntime_effect + cov_sexf_e0 * SEXF + cov_study_b8001002_e0 * STUDY_B8001002
    slope_i <- slope + etaslope

    QTcF <- e0_i + slope_i * CP_PF05251749_NGML
    QTcF ~ add(addSd)
  })
}
