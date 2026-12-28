Tang_2020_nintedanib_fvc <- function() {
  description <- paste(
    "Linear disease-progression model for absolute forced vital capacity",
    "(FVC, litres) in idiopathic pulmonary fibrosis under placebo or",
    "nintedanib 50, 100 or 150 mg twice daily, fitted to the phase II",
    "TOMORROW and phase III INPULSIS trials (Tang 2020 Table S1, model 2;",
    "simplified from Schmid 2016). FVC starts at an individual baseline",
    "that scales exponentially with height, age and female sex, and",
    "changes at a constant annual rate specific to the dose level. Log-",
    "normal between-subject variability on baseline, additive",
    "between-subject variability on the annual rate, and combined",
    "proportional-plus-additive residual error. Tang 2020 used its",
    "individual predictions of the 52-week decline as the",
    "FVC_DECLINE_WEEK52 covariate of",
    "modellib('Tang_2020_nintedanib_exacerbation'). Sibling model for FVC",
    "percent predicted: modellib('Tang_2020_nintedanib_fvcpp')."
  )
  reference <- paste(
    "Tang F, Weber B, Stowasser S, Korell J.",
    "Parametric Time-to-Event Model for Acute Exacerbations in Idiopathic",
    "Pulmonary Fibrosis.",
    "CPT Pharmacometrics Syst Pharmacol. 2020;9(2):87-95.",
    "doi:10.1002/psp4.12485. PMCID PMC7020291.",
    "Parameter values are Supplementary Table S1, part 2 ('Model on forced",
    "vital capacity'). The model was simplified from Schmid U, et al.",
    "Eur Respir J. 2016;193:A5000 (abstract; volume and page as printed in Tang 2020 reference 23).",
    sep = " "
  )
  vignette <- "Tang_2020_nintedanib_acute_exacerbation"

  units <- list(
    time = "year",
    dosing = "(no dose events; the nintedanib dose level enters through the DOSE_NINTEDANIB_MG covariate)",
    concentration = "L (absolute forced vital capacity; a spirometric lung volume, not a drug concentration)"
  )

  compartmentData <- list(
    FVC = list(
      analyte = "forced vital capacity",
      units = "L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    DOSE_NINTEDANIB_MG = list(
      description = "Nintedanib dose per administration, given twice daily (0 = placebo)",
      units = "mg",
      type = "categorical",
      reference_category = "0 (placebo)",
      notes = paste(
        "Selects the annual rate of change: 0 -> slope_placebo,",
        "50 -> slope_dose50mg, 100 -> slope_dose100mg, 150 ->",
        "slope_dose150mg (Table S1 rows 'Slope for placebo' and 'Slope for",
        "nintedanib 50 / 100 / 150 mg bid'). ONLY these four values are",
        "valid: any other value matches none of the indicator terms and",
        "gives a slope of 0 plus the subject's eta. Table S1 does not say",
        "whether the analysis assigned the randomised or the current dose;",
        "the column may be time-varying (INPULSIS allowed a reduction from",
        "150 to 100 mg for adverse events) because the state is integrated",
        "as an ODE."
      ),
      source_name = "DOSE (dose-level arm)"
    ),
    HT = list(
      description = "Body height at baseline",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Exponential effect on baseline FVC, exp(cov_ht_rbase * (HT - 170))",
        "(Table S1 'Height on alpha' = 0.0135). Table S1 prints neither the",
        "covariate equation nor the centring value; the exponential form",
        "and the 170 cm centre are the maintainers' choice (see the vignette",
        "Assumptions and deviations). The cohort mean height was 168 cm",
        "(Table 1)."
      ),
      source_name = "HTSTD"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Exponential effect on baseline FVC, exp(cov_age_rbase * (AGE - 67))",
        "(Table S1 'Age on alpha' = -0.00474). Centring at 67 years, the",
        "INPULSIS median used by the exacerbation models, is the",
        "maintainers' choice; Table S1 prints none."
      ),
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Exponential effect on baseline FVC, exp(cov_sexf_rbase * SEXF), so a",
        "woman has a 17 % lower typical baseline FVC (Table S1 'Female sex",
        "on alpha' = -0.188; the label fixes male as the reference)."
      ),
      source_name = "SEX"
    )
  )

  population <- list(
    species = "human",
    n_subjects = "not reported in Tang 2020",
    n_studies = 3L,
    disease_state = "Idiopathic pulmonary fibrosis",
    dose_range = "Placebo or nintedanib 50, 100 or 150 mg twice daily (TOMORROW dose-finding arms; INPULSIS 150 mg twice daily with reduction to 100 mg allowed)",
    regions = "Multinational (TOMORROW, INPULSIS-1, INPULSIS-2)",
    notes = paste(
      "Tang 2020 Methods: two linear disease-progression models",
      "'simplified from Schmid et al.' and 'previously developed from",
      "spirometry data from a nintedanib phase II study (TOMORROW) and",
      "INPULSIS'. The number of subjects and observations is not reported.",
      "The INPULSIS part of the data is the 1061-patient treated set of",
      "modellib('Tang_2020_nintedanib_exacerbation') (baseline FVC 2.72 L,",
      "SD 0.78; height 168 cm, SD 9.24; 20.7 % women; Table 1).",
      "Spirometry at baseline and weeks 2, 4, 6, 12, 24, 36 and 52 in",
      "INPULSIS."
    )
  )

  # Implementation notes:
  # * Time is in YEARS (Table S1 slopes in L/year).
  # * The state is an ODE, d/dt(FVC) = slope, rather than the closed form
  #   FVC = alpha + beta * t, so that a dose level that changes during
  #   follow-up (a dose reduction) changes the slope from that time on.
  #   With a constant dose the two are identical.
  # * IIV on alpha is reported as a CV and enters exponentially; the
  #   variance is log(1 + CV^2). IIV on beta is reported as an SD in
  #   L/year and enters additively, so an individual slope can be
  #   positive.
  # * The covariate form and centring on alpha are not printed (see the
  #   HT / AGE / SEXF notes above).
  ini({
    lrbase <- log(2.77); label("Typical baseline FVC for a 170 cm, 67-year-old man (L)") # Table S1 part 2 'Baseline FVC (alpha, L)' = 2.77 (RSE 0.649%)

    slope_placebo <- -0.223; label("Annual rate of change in FVC under placebo (L/year)") # Table S1 part 2 'Slope for placebo (beta 0, L/year)' = -0.223 (RSE 5.87%)
    slope_dose50mg <- -0.191; label("Annual rate of change in FVC under nintedanib 50 mg twice daily (L/year)") # Table S1 part 2 'Slope for nintedanib 50mg bid (beta 50, L/year)' = -0.191 (RSE 15.8%)
    slope_dose100mg <- -0.114; label("Annual rate of change in FVC under nintedanib 100 mg twice daily (L/year)") # Table S1 part 2 'Slope for nintedanib 100 mg bid (beta 100, L/year)' = -0.114 (RSE 22.2%)
    slope_dose150mg <- -0.109; label("Annual rate of change in FVC under nintedanib 150 mg twice daily (L/year)") # Table S1 part 2 'Slope for nintedanib 150 mg bid (beta 150, L/year)' = -0.109 (RSE 10.7%)

    cov_ht_rbase <- 0.0135; label("Exponential effect of height on baseline FVC (1/cm)") # Table S1 part 2 'Height on alpha' = 0.0135 (RSE 5.32%)
    cov_age_rbase <- -0.00474; label("Exponential effect of age on baseline FVC (1/year)") # Table S1 part 2 'Age on alpha' = -0.00474 (RSE 14.4%)
    cov_sexf_rbase <- -0.188; label("Exponential effect of female sex on baseline FVC (unitless)") # Table S1 part 2 'Female sex on alpha' = -0.188 (RSE 7.92%)

    etalrbase ~ 0.04396 # Table S1 part 2 'IIV on alpha (CV%)' = 21.2 (RSE 1.68%); log(1 + 0.212^2) = 0.04396
    etaslope_placebo ~ 0.059049 # Table S1 part 2 'IIV on beta (SD, L/year)' = 0.243 (RSE 4.33%); 0.243^2 = 0.059049; additive, shared by all four dose-level slopes

    propSd <- 0.0335; label("Proportional residual error (fraction)") # Table S1 part 2 'Proportional error (CV%)' = 3.35 (RSE 10.3%)
    addSd <- 0.0817; label("Additive residual error (L)") # Table S1 part 2 'Additive error (SD, L)' = 0.0817 (RSE 9.6%)
  })
  model({
    # Individual baseline (alpha): exponential covariate effects, male
    # reference, centred at 170 cm and 67 years.
    rbase <- exp(
      lrbase +
        cov_ht_rbase * (HT - 170) +
        cov_age_rbase * (AGE - 67) +
        cov_sexf_rbase * SEXF +
        etalrbase
    )

    # Individual annual rate of change (beta): dose-level slope plus an
    # additive eta. The eta is named after slope_placebo but applies to
    # every arm (Table S1 reports a single 'IIV on beta').
    slope_arm <- slope_placebo * (DOSE_NINTEDANIB_MG == 0) +
      slope_dose50mg * (DOSE_NINTEDANIB_MG == 50) +
      slope_dose100mg * (DOSE_NINTEDANIB_MG == 100) +
      slope_dose150mg * (DOSE_NINTEDANIB_MG == 150)
    slope_i <- slope_arm + etaslope_placebo

    FVC(0) <- rbase
    d/dt(FVC) <- slope_i

    FVC ~ prop(propSd) + add(addSd)
  })
}
