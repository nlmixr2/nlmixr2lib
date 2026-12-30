Balan_2025_succinylatedGelatin <- function() {
  description <- paste(
    "Two-volume population volume-kinetic model for the colloid infusion fluid Gelofusine 4%",
    "(succinylated gelatin) in adults (ASA II-III) undergoing open vascular surgery under",
    "sevoflurane anaesthesia. The infused fluid volume enters the central fluid space (Vc, the",
    "plasma), distributes to an extravascular space (k12), returns by lymphatic flow (k21) and is",
    "eliminated (k10); each state is the volume EXPANSION of its fluid space above baseline (mL).",
    "The observation Cc is the hemoglobin-derived plasma dilution (vc - Vc) / Vc, which is",
    "dimensionless. The time-varying noradrenaline (norepinephrine) infusion rate modifies all four",
    "parameters through linear covariate models (median 0 ug/min), and body weight scales Vc by a",
    "power model (median 80 kg). Fitted in Phoenix NLME 8.3.4 (FOCE-ELS); between-subject and",
    "residual variances were not published, so this is a typical-value model.",
    sep = " "
  )
  reference <- paste(
    "Balan C, Boros C, Bubenek-Turconi SI, Hahn RG. Volume Kinetics of Gelofusine 4% During",
    "Vascular Surgery. Clin Pharmacokinet. 2025;64(4):599-610.",
    "doi:10.1007/s40262-025-01500-9. PMID: 40121598. PMCID: PMC12041138.",
    sep = " "
  )
  vignette <- "Balan_2025_succinylatedGelatin"
  units <- list(
    time = "min",
    dosing = "mL",
    concentration = "unitless (plasma dilution, (vc - Vc) / Vc)"
  )

  compartmentData <- list(
    central = list(
      analyte = "succinylated gelatin (Gelofusine 4%) infused fluid volume",
      units = "mL",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "succinylated gelatin (Gelofusine 4%) infused fluid volume",
      units = "mL",
      specimen = "tissue",
      verified = TRUE
    ),
    urine = list(
      analyte = "succinylated gelatin (Gelofusine 4%) infused fluid volume",
      units = "mL",
      specimen = "urine",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed; measured just before induction of anaesthesia. Power covariate model on Vc,",
        "Vc = tvVc * (WT / 80)^0.55, centred on the cohort median 80 kg (Balan 2025 Table 3 and",
        "footnote: 'The median body weight was 80 kg, and the power covariate model was used').",
        sep = " "
      ),
      source_name = "Body weight"
    ),
    DOSE_NOREPINEPHRINE_UGMIN = list(
      description = "Concomitant continuous intravenous noradrenaline (norepinephrine) infusion rate",
      units = "ug/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying (Balan 2025 Methods: tested as a 'time-varying covariate'; the supplementary",
        "dataset column NA_rate records the rate in force at each sample time). 0 when no",
        "noradrenaline is running. Enters k10, k12, k21 and Vc through the linear covariate model",
        "P = tvP * (1 + theta * (DOSE_NOREPINEPHRINE_UGMIN - 0)), centred on the cohort median",
        "0 ug/min (Table 3 footnote). Observed range 0-15 ug/min; 8 of 15 patients received",
        "noradrenaline at 3.8 +/- 2.7 ug/min. The Vc slope (-0.027 per ug/min) makes Vc reach",
        "zero at 37 ug/min, so do not extrapolate far above the observed range.",
        sep = " "
      ),
      source_name = "NA rate (NA_rate)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened but not statistically significant (Balan 2025 Results, Kinetic Analysis).",
      source_name = "Age"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "male",
      notes = "Screened but not statistically significant (Balan 2025 Results, Kinetic Analysis).",
      source_name = "Sex"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15,
    n_studies = 1,
    n_observations = "280 plasma dilution measurements (mean 19 per patient) over 180 min; 68 urine-output measurements were collected but not used in the final model",
    age_range = "41-79 years (mean 64 +/- 9)",
    weight_range = "50-100 kg (mean 80 +/- 15)",
    height_range = "1.60-1.90 m",
    sex_female_pct = 26.7,
    disease_state = paste(
      "Adults undergoing open vascular surgery (femoral / carotid endarterectomy, bypass",
      "surgery, embolectomy, varicose vein removal); 14 of 15 ASA class III, 1 ASA class II;",
      "2 emergencies"
    ),
    dose_range = "Gelofusine 4% 10 mL/kg (807 +/- 148 mL) as a 30-min constant-rate intravenous infusion",
    co_medication = paste(
      "Noradrenaline infusion as clinically needed in 8 of 15 patients (3.8 +/- 2.7 ug/min,",
      "maximum 15, over 136 +/- 54 min); sevoflurane / fentanyl / rocuronium anaesthesia"
    ),
    regions = "Romania (Bucharest, single centre)",
    notes = paste(
      "Balan 2025 Methods, Results (Baseline Data) and Tables 1-2. Besides age and sex",
      "(covariatesDataExcluded), the time-varying mean arterial pressure (83 +/- 13 mmHg) and",
      "the preoperative urinary creatinine concentration (147 +/- 67 mg/dL) were screened and",
      "were not statistically significant covariates."
    )
  )

  ini({
    # Structural parameters, Balan 2025 Table 3 (typical values with no noradrenaline)
    lvc <- log(2.16)
    label("Baseline central fluid volume Vc, the plasma, at 80 kg (L)") # Table 3 tvVc = 2.16 L (95% CI 1.96-2.35)
    lk12 <- log(1.57e-3)
    label("Distribution rate constant central -> extravascular, k12 (1/min)") # Table 3 tvk12 = 1.57 x 10^-3 min^-1
    lk21 <- log(0.66e-3)
    label("Redistribution (lymphatic) rate constant extravascular -> central, k21 (1/min)") # Table 3 tvk21 = 0.66 x 10^-3 min^-1
    lkel <- log(5.97e-3)
    label("Elimination rate constant k10 (1/min)") # Table 3 tvk10 = 5.97 x 10^-3 min^-1

    # Covariate effects, Balan 2025 Table 3 (linear model for noradrenaline, power model for weight)
    cov_dose_norepinephrine_ugmin_kel <- 0.33
    label("Linear slope of noradrenaline rate on k10 (min/ug)") # Table 3 k10 / NA rate = 0.33
    cov_dose_norepinephrine_ugmin_k12 <- 1.23
    label("Linear slope of noradrenaline rate on k12 (min/ug)") # Table 3 k12 / NA rate = 1.23
    cov_dose_norepinephrine_ugmin_k21 <- 5.80
    label("Linear slope of noradrenaline rate on k21 (min/ug)") # Table 3 k21 / NA rate = 5.80
    cov_dose_norepinephrine_ugmin_vc <- -0.027
    label("Linear slope of noradrenaline rate on Vc (min/ug)") # Table 3 Vc / NA rate = -0.027
    cov_wt_vc <- 0.55
    label("Power exponent of body weight on Vc (unitless)") # Table 3 Vc / Body weight = 0.55

    # Residual error: not reported in the source (Phoenix NLME residual model not published)
    addSd <- fixed(0)
    label("Additive residual error on plasma dilution; ZERO - not reported in source (unitless)") # not reported
  })
  model({
    # Covariate-modified individual parameters (Table 3 footnote: linear covariate model
    # for the noradrenaline rate centred on its median 0 ug/min; power model for body
    # weight centred on its median 80 kg)
    vc <- exp(lvc) * (WT / 80)^cov_wt_vc *
      (1 + cov_dose_norepinephrine_ugmin_vc * DOSE_NOREPINEPHRINE_UGMIN)
    k12 <- exp(lk12) * (1 + cov_dose_norepinephrine_ugmin_k12 * DOSE_NOREPINEPHRINE_UGMIN)
    k21 <- exp(lk21) * (1 + cov_dose_norepinephrine_ugmin_k21 * DOSE_NOREPINEPHRINE_UGMIN)
    kel <- exp(lkel) * (1 + cov_dose_norepinephrine_ugmin_kel * DOSE_NOREPINEPHRINE_UGMIN)

    # Baseline extravascular volume implied by steady state (k12 * Vc = k21 * Vt);
    # reported only for reference (64.2 mL/kg at 80 kg, Results), it does not enter the ODEs
    vp <- vc * k12 / k21

    # Eqs. 4-6. States are volume EXPANSIONS above baseline in mL:
    # central = vc(t) - Vc, peripheral1 = vt(t) - Vt, urine = cumulative eliminated volume.
    # The Gelofusine infusion (Ro, mL/min) is dosed into central.
    d / dt(central) <- -k12 * central + k21 * peripheral1 - kel * central
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1
    d / dt(urine) <- kel * central

    # Eq. 7: plasma dilution = (vc - Vc) / Vc; vc is in L, the states in mL
    Cc <- central / (vc * 1000)
    Cc ~ add(addSd)
  })
}
