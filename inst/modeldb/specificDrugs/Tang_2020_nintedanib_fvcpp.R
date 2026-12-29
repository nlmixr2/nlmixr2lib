Tang_2020_nintedanib_fvcpp <- function() {
  description <- paste(
    "Linear disease-progression model for FVC percent predicted in",
    "idiopathic pulmonary fibrosis under placebo or nintedanib 50, 100 or",
    "150 mg twice daily, fitted to the phase II TOMORROW and phase III",
    "INPULSIS trials (Tang 2020 Table S1, model 1; simplified from Schmid",
    "2016). FVC percent predicted starts at an individual baseline and",
    "changes at a constant annual rate specific to the dose level. No",
    "covariates. Log-normal between-subject variability on baseline,",
    "additive between-subject variability on the annual rate, and combined",
    "proportional-plus-additive residual error. Tang 2020 screened its",
    "predicted changes from baseline as candidate predictors of acute",
    "exacerbation. Sibling model for absolute FVC in litres:",
    "modellib('Tang_2020_nintedanib_fvc')."
  )
  reference <- paste(
    "Tang F, Weber B, Stowasser S, Korell J.",
    "Parametric Time-to-Event Model for Acute Exacerbations in Idiopathic",
    "Pulmonary Fibrosis.",
    "CPT Pharmacometrics Syst Pharmacol. 2020;9(2):87-95.",
    "doi:10.1002/psp4.12485. PMCID PMC7020291.",
    "Parameter values are Supplementary Table S1, part 1 ('Model on",
    "%pFVC'). The model was simplified from Schmid U, et al.",
    "Eur Respir J. 2016;193:A5000 (abstract; volume and page as printed in Tang 2020 reference 23).",
    sep = " "
  )
  vignette <- "Tang_2020_nintedanib_acute_exacerbation"

  units <- list(
    time = "year",
    dosing = "(no dose events; the nintedanib dose level enters through the DOSE_NINTEDANIB_MG covariate)",
    concentration = "% predicted (FVC percent predicted; a spirometric endpoint, not a drug concentration)"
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
    DOSE_NINTEDANIB_MG = list(
      description = "Nintedanib dose per administration, given twice daily (0 = placebo)",
      units = "mg",
      type = "categorical",
      reference_category = "0 (placebo)",
      notes = paste(
        "Selects the annual rate of change: 0 -> slope_placebo,",
        "50 -> slope_dose50mg, 100 -> slope_dose100mg, 150 ->",
        "slope_dose150mg (Table S1 part 1). ONLY these four values are",
        "valid: any other value matches none of the indicator terms and",
        "gives a slope of 0 plus the subject's eta. May be time-varying",
        "(the state is integrated as an ODE)."
      ),
      source_name = "DOSE (dose-level arm)"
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
      "INPULSIS baseline FVC was 79.6 % predicted (SD 17.8; Table 1)."
    )
  )

  # Implementation notes:
  # * Time is in YEARS (Table S1 slopes in %/year).
  # * The state is an ODE, d/dt(fvcpp) = slope, so that a dose level that
  #   changes during follow-up changes the slope from that time on.
  # * IIV on alpha is reported as a CV and enters exponentially
  #   (variance log(1 + CV^2)); IIV on beta is an SD in %/year and enters
  #   additively.
  ini({
    lrbase <- log(78.1); label("Typical baseline FVC percent predicted (%)") # Table S1 part 1 'Baseline %pFVC (alpha, %)' = 78.1 (RSE 0.584%)

    slope_placebo <- -6.68; label("Annual rate of change in FVC percent predicted under placebo; % predicted per year (%/year)") # Table S1 part 1 'Slope for placebo (beta 0, %/year)' = -6.68 (RSE 5.76%)
    slope_dose50mg <- -5.43; label("Annual rate of change in FVC percent predicted under nintedanib 50 mg twice daily; % predicted per year (%/year)") # Table S1 part 1 'Slope for nintedanib 50mg bid (beta 50, %/year)' = -5.43 (RSE 16.9%)
    slope_dose100mg <- -3.54; label("Annual rate of change in FVC percent predicted under nintedanib 100 mg twice daily; % predicted per year (%/year)") # Table S1 part 1 'Slope for nintedanib 100 mg bid (beta 100, %/year)' = -3.54 (RSE 21.8%)
    slope_dose150mg <- -3.19; label("Annual rate of change in FVC percent predicted under nintedanib 150 mg twice daily; % predicted per year (%/year)") # Table S1 part 1 'Slope for nintedanib 150 mg bid (beta 150, %/year)' = -3.19 (RSE 10.7%)

    etalrbase ~ 0.04643 # Table S1 part 1 'IIV on alpha (CV%)' = 21.8 (RSE 1.66%); log(1 + 0.218^2) = 0.04643
    etaslope_placebo ~ 50.9796 # Table S1 part 1 'IIV on beta (SD, %/year)' = 7.14 (RSE 4.17%); 7.14^2 = 50.9796; additive, shared by all four dose-level slopes

    propSd <- 0.0309; label("Proportional residual error (fraction)") # Table S1 part 1 'Proportional error (CV%)' = 3.09 (RSE 11.3%)
    addSd <- 2.68; label("Additive residual error, in percent predicted (%)") # Table S1 part 1 'Additive error (SD, %)' = 2.68 (RSE 8.46%)
  })
  model({
    rbase <- exp(lrbase + etalrbase)

    # Dose-level slope plus an additive eta. The eta is named after
    # slope_placebo but applies to every arm (Table S1 reports a single
    # 'IIV on beta').
    slope_arm <- slope_placebo * (DOSE_NINTEDANIB_MG == 0) +
      slope_dose50mg * (DOSE_NINTEDANIB_MG == 50) +
      slope_dose100mg * (DOSE_NINTEDANIB_MG == 100) +
      slope_dose150mg * (DOSE_NINTEDANIB_MG == 150)
    slope_i <- slope_arm + etaslope_placebo

    fvcpp(0) <- rbase
    d/dt(fvcpp) <- slope_i

    fvcpp ~ prop(propSd) + add(addSd)
  })
}
