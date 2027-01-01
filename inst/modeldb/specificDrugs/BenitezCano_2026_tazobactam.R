BenitezCano_2026_tazobactam <- function() {
  description <- paste(
    "One-compartment intravenous population PK model for the tazobactam",
    "component of ceftolozane/tazobactam administered by continuous infusion",
    "in critically ill surgical ICU adults with nosocomial pneumonia, paired",
    "with an algebraic linear plasma-to-epithelial-lining-fluid (ELF) link",
    "(Celf = relf * Cc; Benitez-Cano 2026, Table 2). No covariates were",
    "retained; inter-individual variability was significant on clearance only",
    "and residual error is proportional, with ELF residual variability fixed to",
    "the plasma estimate because each patient contributed a single BAL sample.",
    "Cc is total plasma concentration and Celf is treated as unbound ELF",
    "concentration (plasma protein binding 30% is applied downstream when",
    "evaluating unbound plasma targets). Companion models from the same",
    "randomized trial: BenitezCano_2026_ceftolozane, BenitezCano_2026_ceftazidime,",
    "and BenitezCano_2026_avibactam.",
    sep = " "
  )
  reference <- paste(
    "Benitez-Cano A, Sancho-Araiz A, Carazo J, Ramos I, Sanchez-Font A,",
    "Chalela R, Lopez-Palacio M, Garcia-Prieto FF, Navarrete-Rouco ME,",
    "Juanes-Borrego AM, Gomez-Junyent J, Horcajada JP, Adalia R, Roberts J,",
    "Sorli L, Luque S. Intrapulmonary penetration of ceftolozane/tazobactam",
    "and ceftazidime/avibactam administered by continuous infusion in",
    "critically ill patients with nosocomial pneumonia: a randomized",
    "pharmacokinetic trial. Crit Care. 2026;30:305.",
    "doi:10.1186/s13054-026-06075-w",
    "(Methods 'Population pharmacokinetic modeling'; Results 'Population",
    "pharmacokinetic model'; Table 2; Supplementary Material S3).",
    sep = " "
  )
  vignette <- "BenitezCano_2026_ceftolozane_tazobactam_ceftazidime_avibactam"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "tazobactam", units = "mg", specimen = "plasma", verified = TRUE)
  )

  # Methods ('Population pharmacokinetic modeling') and Supplementary Material
  # S3 state that baseline clinical/laboratory variables (Table 1) were
  # screened graphically and statistically, and no covariates were retained in
  # the final model.
  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "",
      type = "categorical",
      reference_category = "0 = male",
      notes = "6 of 15 patients (40.0%) female in the TOL/TAZ arm (Table 1). Screened; not retained.",
      source_name = "Female"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 78.0 years (IQR 11.0) in the TOL/TAZ arm (Table 1). Screened; not retained.",
      source_name = "Age"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 70.0 kg (IQR 19.0) in the TOL/TAZ arm (Table 1). Screened; not retained.",
      source_name = "Body weight"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 26.1 kg/m^2 (IQR 2.9) in the TOL/TAZ arm (Table 1). Screened; not retained.",
      source_name = "BMI"
    ),
    SCORE_CCI = list(
      description = "Charlson Comorbidity Index total score",
      units = "",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 7.0 (IQR 2.0) in the TOL/TAZ arm (Table 1). Screened; not retained.",
      source_name = "Charlson Comorbidity Index"
    ),
    APACHE_II = list(
      description = "Acute Physiology and Chronic Health Evaluation II score at ICU admission",
      units = "",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 20.0 (IQR 8.0) in the TOL/TAZ arm (Table 1). Screened; not retained.",
      source_name = "APACHE II score"
    ),
    SOFA = list(
      description = "Sequential Organ Failure Assessment score at pneumonia diagnosis",
      units = "",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 3 (IQR 5) in the TOL/TAZ arm (Table 1). Screened; not retained.",
      source_name = "SOFA score"
    ),
    DIS_VABP = list(
      description = "Ventilator-associated pneumonia indicator",
      units = "",
      type = "categorical",
      reference_category = "0 = hospital-acquired pneumonia",
      notes = "6 of 15 (40.0%) VAP and 9 of 15 (60.0%) HAP in the TOL/TAZ arm (Table 1). Screened; not retained.",
      source_name = "Ventilator-associated pneumonia"
    ),
    DIS_SEPSIS = list(
      description = "Active sepsis indicator at pneumonia diagnosis",
      units = "",
      type = "categorical",
      reference_category = "0 = no sepsis",
      notes = "10 of 15 (66.7%) with sepsis and 5 of 15 (33.3%) with septic shock in the TOL/TAZ arm (Table 1). Screened; not retained.",
      source_name = "Sepsis"
    ),
    MECH_VENT = list(
      description = "Invasive mechanical ventilation status indicator",
      units = "",
      type = "categorical",
      reference_category = "0 = not mechanically ventilated",
      notes = "8 of 15 (53.3%) mechanically ventilated in the TOL/TAZ arm (Table 1). Screened; not retained.",
      source_name = "Mechanical ventilation"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (CKD-EPI equation) at pneumonia diagnosis",
      units = "mL/min/1.73m2",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 90.5 mL/min/1.73m2 (IQR 53) in the TOL/TAZ arm (Table 1; overall cohort CrCL median 76.0 [IQR 96.0] mL/min in Abstract). Screened; not retained.",
      source_name = "GFR"
    ),
    CRP = list(
      description = "C-reactive protein at pneumonia diagnosis",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 20.7 mg/dL (IQR 25.7) in the TOL/TAZ arm (Table 1). Screened; not retained.",
      source_name = "C-reactive protein"
    ),
    PROCALCITONIN = list(
      description = "Serum procalcitonin at pneumonia diagnosis",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 1.7 ng/mL (IQR 2) in the TOL/TAZ arm (Table 1). Screened; not retained.",
      source_name = "Procalcitonin"
    ),
    TPRO = list(
      description = "Total serum protein at pneumonia diagnosis",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 4.6 g/dL (IQR 0.7) in the TOL/TAZ arm (Table 1). Screened; not retained.",
      source_name = "Total serum protein"
    ),
    ALB = list(
      description = "Serum albumin at pneumonia diagnosis",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 2.7 g/dL (IQR 0.5) in the TOL/TAZ arm (Table 1). Screened; not retained.",
      source_name = "Serum albumin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    n_concentrations = "75 plasma samples (15 patients) and 15 ELF samples (15 patients)",
    age_median = "78.0 years (IQR 11.0)",
    weight_median = "70.0 kg (IQR 19.0)",
    bmi_median = "26.1 kg/m^2 (IQR 2.9)",
    sex_female_pct = 40.0,
    disease_state = paste(
      "Critically ill adults in a surgical ICU with nosocomial pneumonia",
      "(6/15 ventilator-associated, 9/15 hospital-acquired; 10/15 sepsis,",
      "5/15 septic shock; 8/15 mechanically ventilated; median admission",
      "APACHE II 20.0 [IQR 8.0], SOFA 3 [IQR 5], Charlson Comorbidity Index",
      "7.0 [IQR 2.0]).",
      sep = " "
    ),
    dose_range = paste(
      "Ceftolozane/tazobactam 2000/1000 mg IV loading dose over 60 min",
      "followed by continuous infusion of 2000/1000 mg every 8 h over 8 h",
      "(total 3000 mg/day tazobactam). Model simulations evaluated low",
      "(500 mg q8h), standard (1000 mg q8h), and high (1500 mg q8h)",
      "tazobactam maintenance continuous infusions after the 1000 mg 1-h LD.",
      sep = " "
    ),
    regions = "Spain (single-center surgical ICU, Hospital del Mar, Barcelona)",
    renal_function = paste(
      "CKD-EPI eGFR median 90.5 mL/min/1.73m2 (IQR 53) at pneumonia",
      "diagnosis; patients receiving renal replacement therapy or",
      "extracorporeal support were excluded.",
      sep = " "
    ),
    notes = paste(
      "Single-center, open-label, 1:1 randomized PK trial (EudraCT",
      "2021-006908-32, July 2022-December 2024; n = 30 total, 15 per arm;",
      "Table 1). Plasma sampled on day 1 at end of loading dose and 1, 4,",
      "and 8 h into maintenance CI, plus paired plasma and BAL ELF on days",
      "3-4 (one ELF sample per patient at 1, 4, or 8 h after bag",
      "replacement). ELF concentration derived by urea dilution and treated",
      "as unbound. Literature plasma protein binding for tazobactam is 30%",
      "(fu = 0.70) and is applied post hoc when evaluating plasma fT > CT.",
      "Sequential estimation in Monolix 2019R1.",
      sep = " "
    )
  )

  ini({
    # Structural plasma PK parameters -- Table 2, Tazobactam column.
    lvc   <- log(24.9);  label("Central volume of distribution, V1 (L)")               # Table 2 Tazobactam: V1 = 24.9 L (RSE 7%)
    lcl   <- log(12.12); label("Clearance (L/h)")                                      # Table 2 Tazobactam: CL = 12.12 L/h (RSE 11%)

    # Linear plasma-to-ELF link parameter -- Eq. 2 and Table 2, Tazobactam column.
    lratio_elf_plasma <- log(0.43);  label("ELF-to-total-plasma concentration ratio, EPR (unitless)") # Table 2 Tazobactam: EPR = 0.43 (RSE 11%); Eq. 2 C_ELF = R_ELF/plasma * C_plasma

    # Inter-individual variability -- Table 2, Tazobactam column.
    # Monolix reports omega as a log-scale standard deviation (verified against
    # Table S3.2 efficacy probabilities and Fig. 3 PTA curves); nlmixr2 ini()
    # takes variances, so omega^2 = 0.42^2 = 0.1764.
    etalcl ~ 0.42^2 # Table 2 Tazobactam: Omega CL = 0.42 (RSE 19%, Monolix log-scale SD -> variance 0.1764)

    # Residual variability -- Table 2, Tazobactam column.
    # Methods ('Population pharmacokinetic modeling'): due to sparse ELF
    # sampling (one sample per participant), ELF RUV was fixed to the plasma
    # proportional error value.
    propSd      <- 0.36;        label("Plasma proportional residual error (fraction)") # Table 2 Tazobactam: Proportional error = 0.36 (RSE 10%)
    propSd_Celf <- fixed(0.36); label("ELF proportional residual error, equal to plasma value (fraction)") # Methods: ELF RUV fixed to plasma value (0.36)
  })

  model({
    # Individual parameters
    cl   <- exp(lcl + etalcl)
    vc   <- exp(lvc)
    ratio_elf_plasma <- exp(lratio_elf_plasma)

    # Micro-constant
    kel <- cl / vc

    # One-compartment IV plasma ODE
    d/dt(central) <- -kel * central

    # Observations: total plasma concentration (Cc) and algebraic unbound ELF
    # concentration (Celf = relf * Cc, Eq. 2)
    Cc   <- central / vc
    Celf <- ratio_elf_plasma * Cc

    Cc   ~ prop(propSd)
    Celf ~ prop(propSd_Celf)
  })
}
