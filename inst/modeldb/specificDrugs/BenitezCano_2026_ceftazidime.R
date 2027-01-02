BenitezCano_2026_ceftazidime <- function() {
  description <- paste(
    "One-compartment intravenous population PK model for the ceftazidime",
    "component of ceftazidime/avibactam administered by continuous infusion in",
    "critically ill surgical ICU adults with nosocomial pneumonia, paired with",
    "an algebraic linear plasma-to-epithelial-lining-fluid (ELF) link",
    "(Celf = relf * Cc; Benitez-Cano 2026, Table 2). No covariates were",
    "retained; inter-individual variability was significant on clearance only",
    "and residual error is proportional, with ELF residual variability fixed to",
    "the plasma estimate because each patient contributed a single BAL sample.",
    "Cc is total plasma concentration and Celf is treated as unbound ELF",
    "concentration (plasma protein binding 10% is applied downstream when",
    "evaluating unbound plasma targets). Companion models from the same",
    "randomized trial: BenitezCano_2026_avibactam, BenitezCano_2026_ceftolozane,",
    "and BenitezCano_2026_tazobactam.",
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
    central = list(analyte = "ceftazidime", units = "mg", specimen = "plasma", verified = TRUE)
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
      notes = "1 of 15 patients (6.7%) female in the CAZ/AVI arm (Table 1). Screened; not retained.",
      source_name = "Female"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 77.0 years (IQR 6.0) in the CAZ/AVI arm (Table 1). Screened; not retained.",
      source_name = "Age"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 74.0 kg (IQR 13.0) in the CAZ/AVI arm (Table 1). Screened; not retained.",
      source_name = "Body weight"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 25.7 kg/m^2 (IQR 5.2) in the CAZ/AVI arm (Table 1). Screened; not retained.",
      source_name = "BMI"
    ),
    SCORE_CCI = list(
      description = "Charlson Comorbidity Index total score",
      units = "",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 6.0 (IQR 7.0) in the CAZ/AVI arm (Table 1). Screened; not retained.",
      source_name = "Charlson Comorbidity Index"
    ),
    APACHE_II = list(
      description = "Acute Physiology and Chronic Health Evaluation II score at ICU admission",
      units = "",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 16.0 (IQR 8.0) in the CAZ/AVI arm (Table 1). Screened; not retained.",
      source_name = "APACHE II score"
    ),
    SOFA = list(
      description = "Sequential Organ Failure Assessment score at pneumonia diagnosis",
      units = "",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 5 (IQR 4) in the CAZ/AVI arm (Table 1). Screened; not retained.",
      source_name = "SOFA score"
    ),
    DIS_VABP = list(
      description = "Ventilator-associated pneumonia indicator",
      units = "",
      type = "categorical",
      reference_category = "0 = hospital-acquired pneumonia",
      notes = "5 of 15 (33.3%) VAP and 10 of 15 (66.7%) HAP in the CAZ/AVI arm (Table 1). Screened; not retained.",
      source_name = "Ventilator-associated pneumonia"
    ),
    DIS_SEPSIS = list(
      description = "Active sepsis indicator at pneumonia diagnosis",
      units = "",
      type = "categorical",
      reference_category = "0 = no sepsis",
      notes = "9 of 15 (60.0%) with sepsis and 6 of 15 (40.0%) with septic shock in the CAZ/AVI arm (Table 1). Screened; not retained.",
      source_name = "Sepsis"
    ),
    MECH_VENT = list(
      description = "Invasive mechanical ventilation status indicator",
      units = "",
      type = "categorical",
      reference_category = "0 = not mechanically ventilated",
      notes = "7 of 15 (46.7%) mechanically ventilated in the CAZ/AVI arm (Table 1). Screened; not retained.",
      source_name = "Mechanical ventilation"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (CKD-EPI equation) at pneumonia diagnosis",
      units = "mL/min/1.73m2",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 63.0 mL/min/1.73m2 (IQR 53) in the CAZ/AVI arm (Table 1; overall cohort CrCL median 76.0 [IQR 96.0] mL/min in Abstract). Screened; not retained.",
      source_name = "GFR"
    ),
    CRP = list(
      description = "C-reactive protein at pneumonia diagnosis",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 15.9 mg/dL (IQR 14.4) in the CAZ/AVI arm (Table 1). Screened; not retained.",
      source_name = "C-reactive protein"
    ),
    PROCALCITONIN = list(
      description = "Serum procalcitonin at pneumonia diagnosis",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 0.5 ng/mL (IQR 3) in the CAZ/AVI arm (Table 1). Screened; not retained.",
      source_name = "Procalcitonin"
    ),
    TPRO = list(
      description = "Total serum protein at pneumonia diagnosis",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 5.1 g/dL (IQR 1.4) in the CAZ/AVI arm (Table 1). Screened; not retained.",
      source_name = "Total serum protein"
    ),
    ALB = list(
      description = "Serum albumin at pneumonia diagnosis",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Median 2.9 g/dL (IQR 0.9) in the CAZ/AVI arm (Table 1). Screened; not retained.",
      source_name = "Serum albumin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    n_concentrations = "74 plasma samples (15 patients) and 14 ELF samples (14 patients; 1 died before day 3 bronchoalveolar lavage)",
    age_median = "77.0 years (IQR 6.0)",
    weight_median = "74.0 kg (IQR 13.0)",
    bmi_median = "25.7 kg/m^2 (IQR 5.2)",
    sex_female_pct = 6.7,
    disease_state = paste(
      "Critically ill adults in a surgical ICU with nosocomial pneumonia",
      "(5/15 ventilator-associated, 10/15 hospital-acquired; 9/15 sepsis,",
      "6/15 septic shock; 7/15 mechanically ventilated; median admission",
      "APACHE II 16.0 [IQR 8.0], SOFA 5 [IQR 4], Charlson Comorbidity Index",
      "6.0 [IQR 7.0]).",
      sep = " "
    ),
    dose_range = paste(
      "Ceftazidime/avibactam 2000/500 mg IV loading dose over 120 min",
      "followed by continuous infusion of 2000/500 mg every 8 h over 8 h",
      "(total 6000 mg/day ceftazidime). Model simulations evaluated low",
      "(1000 mg q8h), standard (2000 mg q8h), and high (3000 mg q8h)",
      "ceftazidime maintenance continuous infusions after the 2000 mg 2-h LD.",
      sep = " "
    ),
    regions = "Spain (single-center surgical ICU, Hospital del Mar, Barcelona)",
    renal_function = paste(
      "CKD-EPI eGFR median 63.0 mL/min/1.73m2 (IQR 53) at pneumonia",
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
      "as unbound. Literature plasma protein binding for ceftazidime is 10%",
      "(fu = 0.90) and is applied post hoc when evaluating plasma fT > MIC.",
      "Sequential estimation in Monolix 2019R1.",
      sep = " "
    )
  )

  ini({
    # Structural plasma PK parameters -- Table 2, Ceftazidime column.
    lvc   <- log(13.88); label("Central volume of distribution, V1 (L)")               # Table 2 Ceftazidime: V1 = 13.88 L (RSE 12%)
    lcl   <- log(2.86);  label("Clearance (L/h)")                                      # Table 2 Ceftazidime: CL = 2.86 L/h (RSE 6%)

    # Linear plasma-to-ELF link parameter -- Eq. 2 and Table 2, Ceftazidime column.
    lratio_elf_plasma <- log(0.51);  label("ELF-to-total-plasma concentration ratio, EPR (unitless)") # Table 2 Ceftazidime: EPR = 0.51 (RSE 10%); Eq. 2 C_ELF = R_ELF/plasma * C_plasma

    # Inter-individual variability -- Table 2, Ceftazidime column.
    # Monolix reports omega as a log-scale standard deviation (verified against
    # Table S3.2 toxicity probabilities and Fig. 3 PTA curves); nlmixr2 ini()
    # takes variances, so omega^2 = 0.35^2 = 0.1225.
    etalcl ~ 0.35^2 # Table 2 Ceftazidime: Omega CL = 0.35 (RSE 26%, Monolix log-scale SD -> variance 0.1225)

    # Residual variability -- Table 2, Ceftazidime column.
    # Methods ('Population pharmacokinetic modeling'): due to sparse ELF
    # sampling (one sample per participant), ELF RUV was fixed to the plasma
    # proportional error value.
    propSd      <- 0.27;        label("Plasma proportional residual error (fraction)") # Table 2 Ceftazidime: Proportional error = 0.27 (RSE 10%)
    propSd_Celf <- fixed(0.27); label("ELF proportional residual error, equal to plasma value (fraction)") # Methods: ELF RUV fixed to plasma value (0.27)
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
