Hartmann_2026_nintedanib_adult_fvcpp <- function() {
  description <- paste0(
    "Adult exposure-response meta-model for FVC percent predicted under ",
    "nintedanib in chronic fibrosing interstitial lung disease (Hartmann ",
    "2026; pooled TOMORROW, INPULSIS-1, INPULSIS-2, SENSCIS and INBUILD). ",
    "FVC percent predicted starts at an individual baseline (age with ",
    "SENSCIS-specific coefficient and centre, a SENSCIS study effect, and ",
    "Chinese, Indian and Japanese ethnicity) and changes at a constant ",
    "annual rate: a linear placebo disease-progression slope (SENSCIS and ",
    "Japanese effects) plus an additive Emax disease-modifying drug effect ",
    "driven by the individual steady-state nintedanib trough concentration. ",
    "IIV on baseline (exponential), slope (additive) and the residual-error ",
    "magnitude; combined proportional and additive residual error. This is ",
    "the adult model that served as the prior of the pediatric ",
    "modellib('Hartmann_2026_nintedanib_fvcpp'). The exposure enters as the ",
    "CTROUGH column, the individual prediction of ",
    "modellib('Hartmann_2026_nintedanib_adult')."
  )
  reference <- paste(
    "Hartmann S, Janssen J, Ribbing J, Stowasser S, Korell J.",
    "Exposure-Efficacy Meta-Model of Nintedanib in Adult Patients With",
    "Chronic Fibrosing Interstitial Lung Diseases.",
    "CPT Pharmacometrics Syst Pharmacol. 2026;15(1):e70132.",
    "doi:10.1002/psp4.70132. PMCID PMC12823292.",
    "Parameter values are the final estimates in Table 4; the model",
    "equations are the FVC %predicted NONMEM control stream in Data S2,",
    "whose $THETA, $OMEGA and $SIGMA blocks are initial estimates.",
    sep = " "
  )
  vignette <- "Hartmann_2026_nintedanib_adult"
  paper_specific_etas <- "etaRUV"

  units <- list(
    time = "year",
    dosing = "(no dose events; nintedanib exposure enters through the CTROUGH covariate column, in nM)",
    concentration = "% predicted (FVC percent predicted; the modelled state is a spirometric endpoint, not a drug concentration, so the dosing string is parenthesised to skip the dimensional check)"
  )

  compartmentData <- list(
    fvcpp = list(
      analyte = "forced vital capacity, percent of predicted",
      units = "% predicted",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Individual model-predicted steady-state nintedanib plasma trough concentration, the exposure driver of the Emax disease-modifying effect.",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma concentration at STEADY STATE, an empirical-Bayes",
        "prediction from modellib('Hartmann_2026_nintedanib_adult'). The",
        "column is TIME-VARYING: the dose-normalised value is scaled by the",
        "single dose actually taken and is 0 before treatment, during",
        "interruptions, after discontinuation and for placebo patients",
        "(Data S1). Units nM. Control stream (Data S2):",
        "DREFF = EMAX*CPREPRED/(EC50+CPREPRED)."
      ),
      source_name = "CPREPRED"
    ),
    AGE = list(
      description = "Baseline age. Exponential effect on baseline, with separate coefficients and centres for SENSCIS (55.3 years) and the other trials (67.3 years).",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Control stream (Data S2): IF(STUDYN214.EQ.0) BASEAGE = EXP(THETA(10)*(AGEYBL-67.3)); IF(STUDYN214.EQ.1) BASEAGE = EXP(THETA(11)*(AGEYBL-55.3)), the centres being the study medians.",
      source_name = "AGEYBL"
    ),
    STUDY_SENSCIS = list(
      description = "SENSCIS trial indicator (1 = enrolled in SENSCIS). Study effects on baseline, on the age effect on baseline and on the placebo slope.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (TOMORROW, INPULSIS-1/2 or INBUILD).",
      notes = "Control stream (Data S2) keys PLSLSENS = (1+THETA(3)), BASESENS = (1+THETA(12)) and the SENSCIS age branch on STUDYN214. Study membership, not diagnosis.",
      source_name = "STUDYN214"
    ),
    RACE_CHINESE = list(
      description = "Chinese ethnicity indicator (1 = Chinese). Fractional effect on baseline.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Chinese).",
      notes = "Control stream (Data S2): BASERACEREG2 = (1 + THETA(6)) when RACEREG2 = 1 (Chinese). Ethnicity derived from race and study-site location.",
      source_name = "RACEREG2"
    ),
    RACE_INDIAN = list(
      description = "Indian ethnicity indicator (1 = Indian). Fractional effect on baseline.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Indian).",
      notes = "Control stream (Data S2): BASERACEREG5 = (1 + THETA(7)) when RACEREG5 = 1 (Indian).",
      source_name = "RACEREG5"
    ),
    RACE_JAPANESE = list(
      description = "Japanese ethnicity indicator (1 = Japanese). Fractional effects on baseline and on the placebo slope.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Japanese).",
      notes = "Control stream (Data S2): BASERACEREG6 = (1 + THETA(8)) and PLSLRACEREG6 = (1 + THETA(9)) when RACEREG6 = 1 (Japanese). A positive slope coefficient makes the decline steeper.",
      source_name = "RACEREG6"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2642L,
    n_studies = 5L,
    n_observations = "20,136 FVC %predicted measurements",
    age_range = "adults; cohort mean 64.0 years (SD 10.9)",
    weight_range = "cohort mean 76.2 kg (SD 16.7)",
    sex_female_pct = 40,
    race_ethnicity = c(
      Caucasian = 66,
      Japanese = 12,
      Chinese = 6.4,
      Korean = 4.7,
      Black = 1.8,
      Indian = 1.8,
      OtherAsian = 1.7,
      AmericanIndianAlaskaNative = 0.26,
      Taiwanese = 0.26,
      Missing = 5.1
    ),
    disease_state = "Chronic fibrosing ILD: idiopathic pulmonary fibrosis 53% (TOMORROW, INPULSIS-1/2), systemic-sclerosis-associated ILD (SENSCIS) and other progressive pulmonary fibrosis (INBUILD).",
    dose_range = "Placebo, or oral nintedanib 50, 100 or 150 mg twice daily (TOMORROW) or 150 mg twice daily (INPULSIS-1/2, SENSCIS, INBUILD), over 52 weeks.",
    regions = "Multinational",
    study_breakdown = c(TOMORROW = 342, INPULSIS_1 = 513, INPULSIS_2 = 548, SENSCIS = 576, INBUILD = 663),
    baseline_endpoint = "FVC %predicted 73.6 (SD 16.9) overall; 72.8 (SD 17.1) in SENSCIS (Table 2).",
    notes = "Baseline characteristics are Table 2. The control stream ignores records after a switch to once-daily dosing and records at or after 55 weeks."
  )

  # Implementation notes (see the vignette 'Assumptions and deviations'):
  # * Time is in YEARS (Table 4 units; DADT(1) = PLSL + DREFF).
  # * Data S1 prints the baseline equation truncated ('Baseline (%) =
  #   71.0 *'); the covariate model is taken from the control stream:
  #   TVBASE = THETA(1)*BASECOV*BASEAGE*BASESENS, BASE = TVBASE*EXP(ETA(2)).
  # * The control stream also carries ETA(4) and ETA(5) on Emax and EC50
  #   with $OMEGA 0 FIX; they are omitted (no IIV on Emax or EC50).
  # * Table 4 reports square roots of the variances; the control-stream
  #   initial $SIGMA 0.000333 and 4.53 square to 0.0183 and 2.13, the
  #   Table 4 values, confirming that reading.
  ini({
    lrbase <- log(71.0); label("Typical baseline FVC percent predicted, 67.3-year-old non-SENSCIS, not Chinese, Indian or Japanese (%)") # Table 4 'Baseline' = 71.0 % (RSE 0.546%)
    slope_placebo <- -4.78; label("Typical annual rate of change in FVC percent predicted under placebo, non-SENSCIS (%/year)") # Table 4 'Slope' = -4.78 %/year (RSE 4.41%)
    cov_study_senscis_slope_placebo <- -0.472; label("Fractional change in the placebo slope for SENSCIS (unitless)") # Table 4 'SENSCIS on slope' = -0.472 (RSE 11.8%); Data S2 PLSLSENS = (1+THETA(3))

    emax <- 4.34; label("Maximum improvement in the annual rate of change in FVC percent predicted (%/year)") # Table 4 '%predicted at maximum drug effect (Emax)' = 4.34 %/year (RSE 25.2%)
    ec50 <- 8.25; label("Steady-state trough concentration producing half of Emax (nM)") # Table 4 'EC50' = 8.25 nM (RSE 82.1%)

    cov_chinese_rbase <- 0.0919; label("Fractional change in baseline for Chinese ethnicity (unitless)") # Table 4 'Chinese on Baseline' = 0.0919 (RSE 21.1%); Data S2 BASERACEREG2 = (1 + THETA(6))
    cov_indian_rbase <- -0.0985; label("Fractional change in baseline for Indian ethnicity (unitless)") # Table 4 'Indian on Baseline' = -0.0985 (RSE 30.3%); Data S2 BASERACEREG5 = (1 + THETA(7))
    cov_japanese_rbase <- 0.0706; label("Fractional change in baseline for Japanese ethnicity (unitless)") # Table 4 'Japanese on Baseline' = 0.0706 (RSE 20.7%); Data S2 BASERACEREG6 = (1 + THETA(8))
    cov_japanese_slope_placebo <- 0.437; label("Fractional change in the placebo slope for Japanese ethnicity (unitless)") # Table 4 'Japanese on slope' = 0.437 (RSE 25.2%); Data S2 PLSLRACEREG6 = (1 + THETA(9))
    cov_age_rbase <- 0.00384; label("Exponential effect of (AGE - 67.3) on baseline, non-SENSCIS (1/year)") # Table 4 'Age on non-SENSCIS Baseline' = 0.00384 (RSE 14.7%); Data S2 EXP(THETA(10)*(AGEYBL-67.3))
    cov_age_study_senscis_rbase <- 0.00573; label("Exponential effect of (AGE - 55.3) on baseline, SENSCIS (1/year)") # Table 4 'Age on SENSCIS Baseline' = 0.00573 (RSE 13.4%); Data S2 EXP(THETA(11)*(AGEYBL-55.3))
    cov_study_senscis_rbase <- -0.00514; label("Fractional change in baseline for SENSCIS (unitless)") # Table 4 'SENSCIS on Baseline' = -0.00514 (RSE 237%); Data S2 BASESENS = (1+THETA(12))

    etaRUV ~ 0.156025 # Table 4 'IIV RUV' CV = 0.395 (RSE 2.33%, shrinkage 6.51%); 0.395^2
    etalrbase ~ 0.048841 # Table 4 'IIV Baseline' CV = 0.221 (RSE 1.39%, shrinkage 0.281%); 0.221^2
    etaslope_placebo ~ 31.1364 # Table 4 'IIV Slope' SD = 5.58 %/year (RSE 2.19%, shrinkage 8.68%); 5.58^2; additive

    propSd_fvcpp <- 0.0183; label("Proportional residual SD on FVC percent predicted (fraction)") # Table 4 'Prop. RUV' CV = 0.0183 (RSE 7.48%)
    addSd_fvcpp <- 2.13; label("Additive residual SD on FVC percent predicted (%)") # Table 4 'Add. RUV' = 2.13 % (RSE 3.03%)
  })
  model({
    # Data S2: BASECOV = BASERACEREG2*BASERACEREG5*BASERACEREG6
    base_race <- (1 + cov_chinese_rbase * RACE_CHINESE) *
      (1 + cov_indian_rbase * RACE_INDIAN) *
      (1 + cov_japanese_rbase * RACE_JAPANESE)
    # Data S2: BASEAGE (study-specific branch) and BASESENS
    base_age <- exp(cov_age_rbase * (AGE - 67.3)) * (1 - STUDY_SENSCIS) +
      exp(cov_age_study_senscis_rbase * (AGE - 55.3)) * STUDY_SENSCIS
    base_sens <- 1 + cov_study_senscis_rbase * STUDY_SENSCIS
    rbase <- exp(lrbase + etalrbase) * base_race * base_age * base_sens

    # Data S2: TVPLSL = THETA(2)*PLSLSENS*PLSLCOV; PLSL = TVPLSL + ETA(3)
    slope_i <- slope_placebo *
      (1 + cov_study_senscis_slope_placebo * STUDY_SENSCIS) *
      (1 + cov_japanese_slope_placebo * RACE_JAPANESE) + etaslope_placebo

    # Data S2: DREFF = EMAX*CPREPRED/(EC50+CPREPRED)
    dreff <- emax * CTROUGH / (ec50 + CTROUGH)

    fvcpp(0) <- rbase
    d/dt(fvcpp) <- slope_i + dreff

    # Data S2: Y = IPRED + (EPS(1)*IPRED + EPS(2))*EXP(ETA(1))
    propSd_fvcpp_i <- propSd_fvcpp * exp(etaRUV)
    addSd_fvcpp_i <- addSd_fvcpp * exp(etaRUV)
    fvcpp ~ add(addSd_fvcpp_i) + prop(propSd_fvcpp_i)
  })
}
