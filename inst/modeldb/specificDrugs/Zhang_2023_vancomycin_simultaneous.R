Zhang_2023_vancomycin_simultaneous <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous vancomycin in",
    "overweight and obese adolescents (10-18 years) and adults (29-88 years)",
    "fitted jointly (Zhang 2023 'final simultaneous model'). Clearance scales",
    "with total body weight by an estimated power exponent (reference 60 kg)",
    "and declines linearly with age (reference 40 years); the central volume",
    "scales with total body weight by a second power exponent. Between-subject",
    "variability on clearance and peripheral volume; proportional residual",
    "error."
  )
  reference <- paste(
    "Zhang T, Smit C, Sherwin CMT, Knibbe CAJ, Krekels EHJ. Vancomycin",
    "Clearance in Obese Adults is not Predictive of Clearance in Obese",
    "Adolescents. Clin Pharmacokinet. 2023;62(5):749-759.",
    "doi:10.1007/s40262-023-01227-5."
  )
  vignette <- "Zhang_2023_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total body weight (TBW). Power covariate on CL, (TBW/60)^0.836, and",
        "on the central volume, (TBW/60)^0.775, both referenced to 60 kg",
        "(Table 2, simultaneous model). Study range 28.3-188 kg."
      ),
      source_name = "TBW"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear covariate on CL, 1 + theta2 * (AGE - 40), theta2 = -0.00570",
        "per year (Table 2, simultaneous model). Study range 10-88 years,",
        "with no subjects between 19 and 28 years."
      ),
      source_name = "AGE"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Screened on CL in the simultaneous model but not statistically",
        "significant at p < 0.001 (Results: 'sex did not have a statistically",
        "significant impact on vancomycin PK'); retained in the separate model",
        "(Zhang_2023_vancomycin_separate) for adolescents only."
      ),
      source_name = "SEX"
    ),
    CRCL = list(
      description = "Renal function estimates (bedside Schwartz, CKD-EPI, Cockcroft-Gault, MDRD) and serum creatinine",
      units = "mL/min or mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "All renal-function estimates and serum creatinine were statistically",
        "correlated with CL (dOFV -8.01 to -92.1) but were excluded from the",
        "covariate analysis because the correlation was attributed to the",
        "body-size, age and sex terms inside the eGFR formulas, and serum",
        "creatinine significance was driven by two individuals (Results)."
      ),
      source_name = "eGFR / Scr"
    )
  )

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 206,
    n_studies = 2,
    age_range = "10-88 years (adolescents 10-18, adults 29-88)",
    age_median = "40 years overall; adolescents 13, adults 68",
    weight_range = "28.3-188 kg",
    weight_median = "83.8 kg overall; adolescents 70.4, adults 90.3",
    sex_female_pct = 42.7,
    race_ethnicity = NULL,
    disease_state = paste(
      "Overweight and obese hospitalised patients receiving vancomycin with",
      "eGFR >= 60 mL/min/1.73 m^2: 125 adolescents with BMI-for-age above the",
      "CDC 85th percentile (BMI 20.2-60.0 kg/m^2) and 81 general-ward adults",
      "with BMI > 25 kg/m^2 (BMI 25.1-40.8 kg/m^2)."
    ),
    dose_range = paste(
      "Adolescents: 15-20 mg/kg two to four times daily as 60-min infusions",
      "(median dose 1000 mg, range 300-2500 mg). Adults: loading dose 1000",
      "or 1500 mg, then 500-1500 mg twice or three times daily, or continuous",
      "infusion of 1000-3500 mg/day (median dose 1250 mg, range 500-4000 mg)."
    ),
    regions = "USA (21 Utah hospitals, adolescents); the Netherlands (St. Antonius Hospital, Nieuwegein, adults)",
    notes = paste(
      "Demographics from Zhang 2023 Table 1. 757 therapeutic-drug-monitoring",
      "concentrations (364 adolescent, 393 adult). NONMEM 7.4, FOCE. The",
      "adolescent data are a subset of a previously published retrospective",
      "paediatric dataset (paper reference 16)."
    )
  )

  ini({
    # Structural parameters: Zhang 2023 Table 2, 'Simultaneous model' block.
    lcl <- log(3.39); label("Clearance at TBW 60 kg and age 40 years (L/h)") # Table 2: TVCL1 = 3.39 L/h (RSE 3%)
    lvc <- log(20.0); label("Central volume at TBW 60 kg (L)") # Table 2: TVVc1 = 20.0 L (RSE 4%)
    lq <- log(2.27); label("Intercompartmental clearance (L/h)") # Table 2: Q = 2.27 L/h (RSE 4%)
    lvp <- log(56.4); label("Peripheral volume (L)") # Table 2: Vp = 56.4 L (RSE 10%)

    # Covariate effects
    cov_wt_cl <- 0.836; label("Power exponent of (TBW/60) on CL (unitless)") # Table 2: theta1 = 0.836 (RSE 8%)
    cov_age_cl <- -0.00570; label("Linear slope of (AGE - 40) on CL (1/year)") # Table 2: theta2 = -0.00570 (RSE 13%)
    cov_wt_vc <- 0.775; label("Power exponent of (TBW/60) on Vc (unitless)") # Table 2: theta3 = 0.775 (RSE 16%)

    # Between-subject variability printed as CV%; omega^2 = log(1 + CV^2)
    # (the log-normal convention of the Leiden group's tables).
    etalcl ~ 0.0415 # Table 2: IIV CL 20.6% (RSE 9%); log(1 + 0.206^2) = 0.0415
    etalvp ~ 0.6412 # Table 2: IIV Vp 94.8% (RSE 14%); log(1 + 0.948^2) = 0.6412

    # Residual error: Table 2 prints the proportional error as 0.0383 with no
    # scale; read as the NONMEM SIGMA variance (SD = sqrt(0.0383) = 0.196).
    propSd <- 0.1957; label("Proportional residual error (fraction)") # Table 2: proportional error 0.0383 (RSE 3%) = sigma^2; sqrt(0.0383) = 0.1957
  })

  model({
    # Individual parameters (Table 2, simultaneous-model equations):
    #   CL = TVCL1 * (TBW/60)^theta1 * (1 + theta2 * (AGE - 40))
    #   Vc = TVVc1 * (TBW/60)^theta3
    cl <- exp(lcl + etalcl) * (WT / 60)^cov_wt_cl * (1 + cov_age_cl * (AGE - 40))
    vc <- exp(lvc) * (WT / 60)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
