Sun_2005_efalizumab <- function() {
  description <- "One-compartment population PK model with first-order SC absorption and linear elimination for efalizumab (humanized anti-CD11a IgG1 mAb) in adults with moderate-to-severe plaque psoriasis receiving weekly SC doses (Sun 2005); body weight, obesity, baseline PASI, lymphocyte count, age and dose level on CL/F"
  reference <- "Sun YN, Lu JF, Joshi A, Compton P, Kwon P, Bruno RA. Population pharmacokinetics of efalizumab (humanized monoclonal anti-CD11a antibody) following long-term subcutaneous weekly dosing in psoriasis subjects. J Clin Pharmacol. 2005;45(4):468-476. doi:10.1177/0091270004272731"
  vignette <- "Sun_2005_efalizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(analyte = "efalizumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "efalizumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F centred on the 91.0 kg median (Sun 2005 Results, final CL/F equation). Baseline value, time-fixed. Doses are also weight-based (mg/kg x WT).",
      source_name = "WT (BW in the final CL/F equation)"
    ),
    DIS_OBESE = list(
      description = "Obesity indicator, 1 = BMI >= 30 kg/m^2",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-obese, BMI < 30 kg/m^2)",
      notes = "Sun 2005 Results: BMI = WT/(HT/100)^2 and patients were classified as obese when BMI >= 30; 557/1088 patients were obese. Enters CL/F as (1 + 0.0997 * DIS_OBESE).",
      source_name = "OBS"
    ),
    PASI_BL = list(
      description = "Baseline Psoriasis Area and Severity Index score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F centred on the 17.1 median (Sun 2005 Results, final CL/F equation); observed range 5.6-70.8.",
      source_name = "PASI"
    ),
    LYMPH_ABS = list(
      description = "Baseline absolute peripheral-blood lymphocyte count",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F centred on 1.82 x 10^3 cells/uL = 1820 cells/uL (Sun 2005 Results, final CL/F equation 'LYM/1.82'). The paper prints the unit as 'K/cm2', which is not a concentration; the median of 1.8 (range 0.5-5.2) is the usual adult lymphocyte count in 10^3 cells/uL (K/uL), so the column is read as K/uL and converted to the canonical cells/uL (x 1000).",
      source_name = "LYM"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F centred on the 44-year median (Sun 2005 Results, final CL/F equation); observed range 18-74 years.",
      source_name = "AGE"
    ),
    DOSE_HIGH = list(
      description = "Maintenance dose level indicator, 1 = 2 mg/kg/wk, 0 = 1 mg/kg/wk",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (1 mg/kg/wk maintenance)",
      notes = "Sun 2005 Methods: 'DOSE = 0 when patients received 1 mg/kg and DOSE = 1 when patients received 2 mg/kg'. Per-subject dose-group flag (both groups received a 0.7 mg/kg conditioning dose first; the flag is the subject's assigned maintenance level for every record). Enters CL/F as (1 + (-0.240) * DOSE_HIGH): the 2 mg/kg group had 24.0% lower CL/F, an empirical stand-in for the receptor-mediated nonlinearity the linear model does not otherwise capture.",
      source_name = "DOSE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1088L,
    n_studies = 4L,
    n_observations = 1869L,
    age_range = "18-74 years",
    age_median = "44 years",
    weight_range = "43-192 kg",
    weight_median = "91 kg",
    sex_female_pct = 100 * (1088 - 720) / 1088,
    bmi_obese_pct = 100 * 557 / 1088,
    pasi_baseline = "median 17.1 (range 5.6-70.8)",
    lymphocyte_baseline = "median 1.8 x 10^3 cells/uL (range 0.5-5.2)",
    disease_state = "Adults with moderate-to-severe chronic plaque psoriasis (PASI >= 12 at screening, >= 10% BSA)",
    dose_range = "0.7 mg/kg SC conditioning dose, then 11 weekly SC doses of 1 mg/kg (367 subjects) or 2 mg/kg (721 subjects), 12 weeks",
    regions = "United States and Canada (85 sites)",
    notes = "Sun 2005 Methods and Results. One phase I study (66 subjects, rich sampling, median 10 samples), one phase IIIb (320 subjects, day 42 and 84 troughs) and two phase III studies (702 subjects, one day-84 trough each). 42 subjects positive for anti-efalizumab antibodies were excluded. Concentrations below the 0.039 ug/mL LOQ were excluded."
  )

  ini({
    # Sun 2005 Table I (final model, N = 1088). Typical values are for the
    # reference subject: 91 kg, non-obese, PASI 17.1, lymphocytes 1820 cells/uL,
    # 44 years, 1 mg/kg/wk dose group.
    lka <- log(0.191); label("First-order SC absorption rate constant (1/day)") # Table I 'Typical ka, day-1' 0.191
    lcl <- log(1.29); label("Apparent clearance CL/F at reference covariates (L/day)") # Table I 'Typical CL/F, L/d' 1.29
    lvc <- log(9.13); label("Apparent volume of distribution V/F (L)") # Table I 'Typical V/F, L' 9.13

    # Covariate effects on CL/F (Results, final CL/F equation):
    # CL/F = thetaCL (BW/91.0)^thetaBW (1 + thetaOBS OBS) (PASI/17.1)^thetaPASI
    #        (LYM/1.82)^thetaLYM (AGE/44)^thetaAGE (1 + thetaDOSE DOSE)
    cov_wt_cl <- 0.754; label("Power exponent of body weight on CL/F (unitless)") # Table I 'thetaWT' 0.754
    cov_obese_cl <- 0.0997; label("Fractional change in CL/F for obese subjects (fraction)") # Table I 'thetaOBS' 0.0997
    cov_pasi_cl <- 0.220; label("Power exponent of baseline PASI on CL/F (unitless)") # Table I 'thetaPASI' 0.220
    cov_lymph_cl <- 0.165; label("Power exponent of lymphocyte count on CL/F (unitless)") # Table I 'thetaLYM' 0.165
    cov_age_cl <- 0.218; label("Power exponent of age on CL/F (unitless)") # Table I 'thetaAGE' 0.218
    cov_dose_high_cl <- -0.240; label("Fractional change in CL/F for the 2 mg/kg/wk dose group (fraction)") # Table I 'thetaDOSE' -0.240

    # IIV, exponential model. Table I rows 'omega, %' are omega x 100 (the SD of
    # eta), the same square-root convention Methods states for the sigma rows,
    # so the variance is (omega%/100)^2.
    etalcl ~ 0.232324 # Table I 'omegaCL/F, %' 48.2 -> 0.482^2
    etalvc ~ 0.081796 # Table I 'omegaV/F, %' 28.6 -> 0.286^2
    etalka ~ fixed(0) # Table I 'omegaka, %' 0 (footnote b: very low when estimated)

    # Residual error: Cp = Cpred (1 + eps_prop) + eps_add; Methods state the
    # table reports sqrt(sigma^2_prop) x 100% and sqrt(sigma^2_add).
    propSd <- 0.263; label("Proportional residual error (fraction)") # Table I 'sigmaProp, %' 26.3
    addSd <- 1.58; label("Additive residual error (ug/mL)") # Table I 'sigmaAdd, ug/mL' 1.58
  })
  model({
    cl <- exp(lcl + etalcl) *
      (WT / 91)^cov_wt_cl *
      (1 + cov_obese_cl * DIS_OBESE) *
      (PASI_BL / 17.1)^cov_pasi_cl *
      (LYMPH_ABS / 1820)^cov_lymph_cl *
      (AGE / 44)^cov_age_cl *
      (1 + cov_dose_high_cl * DOSE_HIGH)
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
