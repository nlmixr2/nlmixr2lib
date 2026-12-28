Krishnatry_2022_molibresib_QTcF <- function() {
  description <- "Concentration-QTc model for oral molibresib (GSK525762, a BET bromodomain inhibitor) in adults with advanced solid tumours: change from baseline in Fridericia-corrected QT (dQTcF, ms) as a power function of the plasma concentration of the active metabolite composite GSK3529246 (nM), with occasion-specific exponents. dQTcF = INT + DM * (baseline QTcF - population mean) + C^P, where P = P145 on occasions 1, 4 and 5 (week 1 day 1 to day 3 predose, week 3 onward), P2 on occasion 2 (week 1 day 3 to week 2 day 1 predose) and P3 on occasion 3 (week 2 day 1 to week 3 day 1 predose). Additive IIV and inter-occasion variability on the intercept and additive residual error. Neither molibresib nor total active moiety concentration entered the final model. Fitted as a linear mixed-effects model in R on individual GSK3529246 concentrations predicted by the Krishnatry 2021 popPK model, which this file consumes as data."
  reference <- paste(
    "Krishnatry AS, Hanze E, Bergsma T, Dhar A, Prohn M, Ferron-Brady G",
    "(2022). Exposure-response analysis of adverse events associated with",
    "molibresib and its active metabolites in patients with solid tumors.",
    "CPT Pharmacometrics Syst Pharmacol 11(5):556-568.",
    "doi:10.1002/psp4.12724. Model formula from Figure S1b; parameter",
    "values from Table 4a. GSK3529246 concentrations come from the",
    "Krishnatry 2021 popPK model (doi:10.1002/psp4.12639), packaged as",
    "Krishnatry_2021_molibresib.",
    sep = " "
  )
  vignette <- "Krishnatry_2022_molibresib_adverse_events"
  units <- list(
    time = "h",
    dosing = "n/a (no dose events; the GSK3529246 concentration enters as the CONC_GSK3529246_NM covariate column)",
    concentration = "QTcF (change from baseline in QTcF, ms)"
  )

  covariateData <- list(
    CONC_GSK3529246_NM = list(
      description = "Plasma concentration of GSK3529246 (active metabolite composite of molibresib) at the ECG time",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = "Individual predicted (not observed) concentrations from the Krishnatry 2021 popPK model, because PK was not sampled at every ECG time (Methods, dQTcF data assembly). The unit is not printed beside Table 4a; nM is inferred from the paper's other exposure axes (Figure S8 in nM) and from Table 4b, which the model reproduces only when the printed Cmax in ng/mL is converted at 396 g/mol (see vignette). From Krishnatry_2021_molibresib, CONC_GSK3529246_NM = Cc_gsk3529246 (umol/L) * 1000.",
      source_name = "GSK3529246"
    ),
    QTC_BL = list(
      description = "Baseline QTcF (Fridericia), single pre-dose observation on week 1 day 1",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as DMQTCF = QTC_BL - population mean baseline QTcF (Figure S1). The population mean is not printed; 400 ms is assumed (a rounded standard, as in other packaged C-QTc models that do not print it). With DM = -0.22 ms/ms, a 10 ms error in that constant shifts predictions by 2.2 ms.",
      source_name = "DMQTCF"
    ),
    OCC = list(
      description = "Dosing occasion",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "1 = week 1 day 1 to week 1 day 3 predose; 2 = week 1 day 3 to week 2 day 1 predose; 3 = week 2 day 1 to week 3 day 1 predose; 4 = week 3 day 1 to week 4 day 1 predose; 5 = week 4 onward (Table 4b; Results). Selects the concentration exponent and indexes the inter-occasion random effect on the intercept.",
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Considered from random-effect plots; not in the final model.",
      source_name = "WT"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Considered from random-effect plots; not in the final model.",
      source_name = "SEX"
    )
  )

  paper_specific_parameters <- c(
    "pow_gsk3529246_occ145",
    "pow_gsk3529246_occ2",
    "pow_gsk3529246_occ3"
  )

  population <- list(
    species = "human",
    n_subjects = 94L,
    n_studies = 1L,
    age_range = "17-86 years (Part 1 cohorts, Table S1)",
    weight_range = "38.5-118 kg (Part 1 cohorts, Table S1)",
    sex_female_pct = 46,
    disease_state = "Advanced solid tumours (Part 1 dose escalation of study BET115521): mainly colorectal cancer and NUT carcinoma, also prostate, lung and breast cancer (Table S1).",
    dose_range = "2-100 mg once daily or 20-40 mg twice daily (amorphous free base); 80 mg once daily besylate substudy (Table 1).",
    regions = "Not reported.",
    notes = "2706 dQTcF observations (971 rich, 1735 sparse) from 94 Part 1 patients (65 once daily, 19 twice daily, 10 besylate substudy; Table 1). Triplicate 12-lead ECGs read centrally; baseline = week 1 day 1 predose. No placebo arm, so no treatment-specific intercept."
  )

  ini({
    # Table 4a (final dQTcF model). The estimates are printed to 2 decimals;
    # each 95% CI is a symmetric Wald interval (estimate +/- 1.96 SE), so its
    # midpoint recovers a third digit. The midpoints are used: with exponents
    # rounded to 0.25 / 0.39 the model misses Table 4b by 0.3-0.6 ms, with the
    # midpoints by about 0.15 ms (see vignette).
    e0 <- -4.00
    label("Population intercept INT of dQTcF (ms)") # Table 4a 'INT' -4.00 (SE 1.03, 95% CI -6.02 to -1.98; midpoint -4.00)
    cov_qtc_bl_e0 <- -0.221
    label("Effect of baseline QTcF difference from the population mean, DM (ms/ms)") # Table 4a 'DM' -0.22 (SE 0.05, 95% CI -0.318 to -0.124; midpoint -0.221)
    pow_gsk3529246_occ145 <- 0.2545
    label("Power exponent of GSK3529246 concentration (nM) on occasions 1, 4 and 5 (unitless)") # Table 4a 'P145' 0.25 (SE 0.02, 95% CI 0.207-0.302; midpoint 0.2545)
    pow_gsk3529246_occ2 <- 0.3945
    label("Power exponent of GSK3529246 concentration (nM) on occasion 2 (unitless)") # Table 4a 'P2' 0.39 (SE 0.01, 95% CI 0.37-0.419; midpoint 0.3945)
    pow_gsk3529246_occ3 <- 0.3335
    label("Power exponent of GSK3529246 concentration (nM) on occasion 3 (unitless)") # Table 4a 'P3' 0.33 (SE 0.02, 95% CI 0.295-0.372; midpoint 0.3335)

    # Random effects: Table 4a footnote 'Random effects are expressed as
    # standard deviations'; variances = SD^2. Both are additive on the
    # intercept (Results: 'IIV and IOV on the intercept parameter').
    etae0 ~ 61.4656 # Table 4a 'IIV' SD 7.84 ms (95% CI 6.54-9.42); 7.84^2
    etaiov_e0 ~ 50.6944 | OCC # Table 4a 'IOV' SD 7.12 ms (95% CI 6.39-7.93); 7.12^2

    addSd <- 9.18
    label("Additive residual error SD on dQTcF (ms)") # Table 4a 'RUV' SD 9.18 ms (95% CI 8.92-9.45)
  })

  model({
    # Figure S1b:
    #   DQTCF ~ INT + DM*DMQTCF
    #           + GSK3529246^(P145*(OCC==1,4,5) + P2*(OCC==2) + P3*(OCC==3))
    occ2 <- (OCC == 2)
    occ3 <- (OCC == 3)
    occ145 <- 1 - occ2 - occ3
    pow_occ <- pow_gsk3529246_occ145 * occ145 + pow_gsk3529246_occ2 * occ2 + pow_gsk3529246_occ3 * occ3

    # DMQTCF: baseline QTcF minus the (unprinted) population mean, taken as 400 ms
    qtc_bl_ref <- 400
    dmqtcf <- QTC_BL - qtc_bl_ref

    QTcF <- e0 + etae0 + etaiov_e0 + cov_qtc_bl_e0 * dmqtcf + CONC_GSK3529246_NM^pow_occ

    QTcF ~ add(addSd)
  })
}
