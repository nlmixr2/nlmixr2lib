Hartmann_2026_nintedanib_adult_fvc <- function() {
  description <- paste0(
    "Adult exposure-response meta-model for absolute forced vital capacity ",
    "(FVC, mL) under nintedanib in chronic fibrosing interstitial lung ",
    "disease (Hartmann 2026; pooled TOMORROW, INPULSIS-1, INPULSIS-2, ",
    "SENSCIS and INBUILD). FVC starts at an individual baseline (height, ",
    "age, sex, Indian and Black ethnicity and a SENSCIS study effect, with a ",
    "SENSCIS-specific age effect) and changes at a constant annual rate: a ",
    "linear placebo disease-progression slope (SENSCIS and female sex ",
    "effects) plus an additive Emax disease-modifying drug effect driven by ",
    "the individual steady-state nintedanib trough concentration. IIV on ",
    "baseline (exponential), slope (additive) and the residual-error ",
    "magnitude; combined proportional and additive residual error. There is ",
    "no PK layer: the exposure enters as the CTROUGH column, the individual ",
    "prediction of modellib('Hartmann_2026_nintedanib_adult'). Sibling ",
    "endpoints: modellib('Hartmann_2026_nintedanib_adult_fvcpp') and ",
    "modellib('Hartmann_2026_nintedanib_adult_fvcz')."
  )
  reference <- paste(
    "Hartmann S, Janssen J, Ribbing J, Stowasser S, Korell J.",
    "Exposure-Efficacy Meta-Model of Nintedanib in Adult Patients With",
    "Chronic Fibrosing Interstitial Lung Diseases.",
    "CPT Pharmacometrics Syst Pharmacol. 2026;15(1):e70132.",
    "doi:10.1002/psp4.70132. PMCID PMC12823292.",
    "Parameter values are the final estimates in Table 3; the covariate",
    "equations are the absolute FVC model equations of Data S1.",
    sep = " "
  )
  vignette <- "Hartmann_2026_nintedanib_adult"
  paper_specific_etas <- "etaRUV"

  units <- list(
    time = "year",
    dosing = "(no dose events; nintedanib exposure enters through the CTROUGH covariate column, in nM)",
    concentration = "mL (absolute forced vital capacity; the modelled state is a lung volume, not a drug concentration, so the dosing string is parenthesised to skip the dimensional check)"
  )

  compartmentData <- list(
    FVC = list(
      analyte = "forced vital capacity",
      units = "mL",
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
        "prediction from the adult popPK meta-model",
        "modellib('Hartmann_2026_nintedanib_adult') (Methods, Efficacy",
        "Endpoints and Exposure Metrics; Data S1, PK metric prediction).",
        "Patients without a valid post-dose concentration received the",
        "typical-value prediction for their covariates. The column is",
        "TIME-VARYING: the dose-normalised value is scaled by the single",
        "dose actually taken, and it is 0 before treatment start, during",
        "treatment interruptions, after discontinuation and throughout for",
        "placebo patients. Units are nM, not ng/mL (EC50 unit in Table 3).",
        "Enters through emax * CTROUGH / (ec50 + CTROUGH). Observed mean",
        "20.9 nM (SD 9.10) across the five trials (Table 2)."
      ),
      source_name = "CPREPRED"
    ),
    HT = list(
      description = "Baseline body height. Exponential effect on baseline FVC centred at 167 cm.",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Mechanistic covariate included a priori (Table S3). Data S1: Baseline = 2650 * exp(0.0136 * (HT - 167)) * ... Cohort mean 166 cm (SD 9.69) (Table 2).",
      source_name = "HTCMBL"
    ),
    AGE = list(
      description = "Baseline age. Exponential effect on baseline FVC, with separate coefficients and centres for SENSCIS (55.3 years) and the other trials (67.3 years).",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Data S1: exp(-0.00507 * (AGE - 67.3)) for non-SENSCIS and",
        "exp(-0.00175 * (AGE - 55.3)) * (1 + 0.119) for SENSCIS. The two",
        "centres are the study medians (FVC %predicted control stream,",
        "Data S2: 'Median AGE in non-SENSCIS is 67.3 years', 'Median AGE in",
        "SENSCIS is 55.3 years'). Cohort mean 64.0 years (SD 10.9) (Table 2)."
      ),
      source_name = "AGEYBL"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male). Fractional effects on baseline FVC and on the placebo slope.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male).",
      notes = "Data S1: Baseline * (1 - 0.194) and Slope * (1 - 0.255) if female. Source SEXN is 1 = male, 2 = female, so SEXF = SEXN - 1. 40% female (Table 2).",
      source_name = "SEXN (1 = male, 2 = female)"
    ),
    RACE_INDIAN = list(
      description = "Indian ethnicity indicator (1 = Indian). Fractional effect on baseline FVC.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Indian).",
      notes = "Data S1: Baseline * (1 - 0.169) if Indian. Ethnicity was derived from race and study-site location (RACEREG). 48 patients (1.8%) (Table 2).",
      source_name = "RACEREG (Indian level)"
    ),
    RACE_BLACK = list(
      description = "Black race indicator (1 = Black). Fractional effect on baseline FVC.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Black).",
      notes = "Data S1: Baseline * (1 - 0.127) if Black. 48 patients (1.8%) (Table 2).",
      source_name = "RACEREG (Black level)"
    ),
    STUDY_SENSCIS = list(
      description = "SENSCIS trial indicator (1 = SSc-ILD patient enrolled in SENSCIS). Study effects on baseline FVC, on the age effect on baseline, and on the placebo slope.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (TOMORROW, INPULSIS-1/2 or INBUILD).",
      notes = paste(
        "A study indicator, not a diagnosis: the FVC %predicted control",
        "stream (Data S2) keys the same effects on STUDYN214, the SENSCIS",
        "study (1199.214), so the 21 SSc-ILD patients of INBUILD take 0.",
        "Data S1: Slope * (1 - 0.314) and Baseline * (1 + 0.119) with its",
        "own age term for SENSCIS. The effect on slope was included a",
        "priori (Table S3)."
      ),
      source_name = "STUDYN214"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2642L,
    n_studies = 5L,
    n_observations = "20,144 absolute FVC measurements",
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
    baseline_endpoint = "Absolute FVC predicted-normal 3520 mL (SD 779); FVC %predicted 73.6 (SD 16.9); FVC Z-score -1.86 (SD 1.25) (Table 2).",
    notes = paste0(
      "Baseline characteristics are Table 2 (mean (SD)). FVC was measured at ",
      "baseline and weeks 2, 4, 6, 12, 24, 36 and 52; data beyond week 52 ",
      "and, in TOMORROW, the 50 mg once-daily arm were excluded."
    )
  )

  # Implementation notes (see the vignette 'Assumptions and deviations'):
  # * Time is in YEARS: slope and Emax are rates per year (Table 3).
  # * The drug effect is ADDITIVE on the slope, emax * C / (ec50 + C) in
  #   mL/year, as in the FVC %predicted control stream (Data S2:
  #   DADT(1) = PLSL + DREFF). Data S1 prints the absolute-FVC drug
  #   effect as Slope * (1 + Emax * C / (EC50 + C)); with Emax in mL/year
  #   that form is dimensionally inconsistent, and the additive form
  #   reproduces Figure 1A (-214 mL/year at C = 0 and about -81 mL/year
  #   at C = 100 nM, non-SENSCIS; -147 and about -14 for SENSCIS).
  # * IIV on baseline is exponential (Results text and Table 3 'CV');
  #   Data S1 writes '+ eta' as shorthand. IIV on slope is additive in
  #   mL/year. Table 3 reports square roots of the variances.
  # * Residual error: Y = IPRED + (EPS(1)*IPRED + EPS(2))*EXP(ETA) in the
  #   sibling control stream, i.e. a combined (variance-sum) error whose
  #   magnitude is scaled per subject by exp(etaRUV).
  ini({
    lrbase <- log(2650); label("Typical baseline FVC for a 167 cm, 67.3-year-old male, non-SENSCIS, not Indian or Black (mL)") # Table 3 'Baseline' = 2650 mL (RSE 0.603%)
    slope_placebo <- -214; label("Typical annual rate of change in FVC under placebo, non-SENSCIS male (mL/year)") # Table 3 'Slope' = -214 mL/year (RSE 3.61%)

    cov_ht_rbase <- 0.0136; label("Exponential effect of (HT - 167) on baseline FVC (1/cm)") # Table 3 'Height on Baseline' = 0.0136 Fraction/cm (RSE 4.35%)
    cov_age_rbase <- -0.00507; label("Exponential effect of (AGE - 67.3) on baseline FVC, non-SENSCIS (1/year)") # Table 3 'Age on Baseline' = -0.00507 Fraction/year (RSE 11.1%), footnote a: effect for non-SENSCIS subjects in the final model
    cov_age_study_senscis_rbase <- -0.00175; label("Exponential effect of (AGE - 55.3) on baseline FVC, SENSCIS (1/year)") # Table 3 'Age on SENSCIS Baseline' = -0.00175 Fraction/year (RSE 43.7%)
    cov_sexf_rbase <- -0.194; label("Fractional change in baseline FVC for female sex (unitless)") # Table 3 'Female on Baseline' = -0.194 (RSE 5.17%)
    cov_indian_rbase <- -0.169; label("Fractional change in baseline FVC for Indian ethnicity (unitless)") # Table 3 'Indian on Baseline' = -0.169 (RSE 16.3%)
    cov_black_rbase <- -0.127; label("Fractional change in baseline FVC for Black race (unitless)") # Table 3 'Black on Baseline' = -0.127 (RSE 22.7%)
    cov_study_senscis_rbase <- 0.119; label("Fractional change in baseline FVC for SENSCIS (unitless)") # Table 3 'SENSCIS on Baseline' = 0.119 (RSE 10.9%)

    cov_study_senscis_slope_placebo <- -0.314; label("Fractional change in the placebo slope for SENSCIS (unitless)") # Table 3 'SENSCIS on slope' = -0.314 (RSE 18.9%)
    cov_sexf_slope_placebo <- -0.255; label("Fractional change in the placebo slope for female sex (unitless)") # Table 3 'Female on slope' = -0.255 (RSE 17.0%)

    emax <- 141; label("Maximum improvement in the annual rate of change in FVC (mL/year)") # Table 3 'Rate of change in absolute FVC at maximum drug effect (Emax)' = 141 mL/year (RSE 12.0%)
    ec50 <- 6.21; label("Steady-state trough concentration producing half of Emax (nM)") # Table 3 'EC50' = 6.21 nM (RSE 33.7%)

    etalrbase ~ 0.047961 # Table 3 'IIV Baseline' CV = 0.219 (RSE 1.39%, shrinkage 0.278%); 0.219^2
    etaslope_placebo ~ 37249 # Table 3 'IIV slope' SD = 193 mL/year (RSE 2.24%, shrinkage 8.52%); 193^2; additive
    etaRUV ~ 0.151321 # Table 3 'IIV RUV' CV = 0.389 (RSE 2.36%, shrinkage 6.87%); 0.389^2

    propSd_FVC <- 0.0226; label("Proportional residual SD on FVC (fraction)") # Table 3 'Prop. RUV' CV = 0.0226 (RSE 3.99%)
    addSd_FVC <- 64.3; label("Additive residual SD on FVC (mL)") # Table 3 'Add. RUV' = 64.3 mL (RSE 3.05%)
  })
  model({
    # Data S1 absolute FVC baseline equation.
    age_rbase <- exp(cov_age_rbase * (AGE - 67.3)) * (1 - STUDY_SENSCIS) +
      exp(cov_age_study_senscis_rbase * (AGE - 55.3)) * (1 + cov_study_senscis_rbase) * STUDY_SENSCIS
    rbase <- exp(lrbase + cov_ht_rbase * (HT - 167) + etalrbase) *
      (1 + cov_sexf_rbase * SEXF) *
      (1 + cov_indian_rbase * RACE_INDIAN) *
      (1 + cov_black_rbase * RACE_BLACK) *
      age_rbase

    # Data S1 slope equation; additive eta in mL/year.
    slope_i <- slope_placebo *
      (1 + cov_study_senscis_slope_placebo * STUDY_SENSCIS) *
      (1 + cov_sexf_slope_placebo * SEXF) + etaslope_placebo

    # Additive Emax disease-modifying effect; 0 when CTROUGH = 0.
    dreff <- emax * CTROUGH / (ec50 + CTROUGH)

    FVC(0) <- rbase
    d/dt(FVC) <- slope_i + dreff

    propSd_FVC_i <- propSd_FVC * exp(etaRUV)
    addSd_FVC_i <- addSd_FVC * exp(etaRUV)
    FVC ~ add(addSd_FVC_i) + prop(propSd_FVC_i)
  })
}
