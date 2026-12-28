Lin_2026_levetiracetam <- function() {
  description <- "One-compartment oral population PK model for levetiracetam in Chinese adults with epilepsy, with apparent clearance a power function of Cockcroft-Gault creatinine clearance and 30% higher in men (Lin 2026)"
  reference <- "Lin X, Xiong F, Chen H, He A, Jiang X. Population Pharmacokinetic Modeling of Levetiracetam and Simulation-Based Remedial Dosing Strategies for Missed Doses in Chinese Adults with Epilepsy. Drug Des Devel Ther. 2026;20:657670. doi:10.2147/DDDT.S657670"
  vignette <- "Lin_2026_levetiracetam"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "levetiracetam", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "levetiracetam", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance estimated by the Cockcroft-Gault formula, raw mL/min (NOT BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Lin 2026 Methods 'Patients': Ccr estimated with the Cockcroft-Gault formula. Enters CL/F as (CRCL / 106.7)^0.49; 106.7 mL/min is the printed reference value (described in the Discussion as the modelling-cohort median). Modelling cohort 108.2 +/- 32.9 mL/min (range 33.3-234.5; Table 1).",
      source_name = "Ccr"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "male (SEXF = 0)",
      notes = "The paper codes Gender as male = 1, female = 0 and multiplies CL/F by (1 + 0.30 x Gender), so the model uses (1 - SEXF) as the male indicator: CL/F is 30% higher in men than in women.",
      source_name = "Gender"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in stepwise covariate selection; not retained in the final model (Results, 'Population Pharmacokinetic Modelling')."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Evaluated during covariate analysis but not retained (Discussion)."
    ),
    CONMED_VPA = list(
      description = "Concomitant valproic acid",
      units = "(binary)",
      type = "binary",
      notes = "Screened (44.7% of the modelling cohort); no significant interaction with levetiracetam was observed."
    ),
    CONMED_OXC = list(
      description = "Concomitant oxcarbazepine",
      units = "(binary)",
      type = "binary",
      notes = "Screened (18.9% of the modelling cohort); no significant interaction was observed."
    ),
    CONMED_PB = list(
      description = "Concomitant phenobarbital",
      units = "(binary)",
      type = "binary",
      notes = "Screened (11.4% of the modelling cohort); no significant interaction was observed."
    ),
    CONMED_RABEPRAZOLE = list(
      description = "Concomitant rabeprazole",
      units = "(binary)",
      type = "binary",
      notes = "Screened (46.2% of the modelling cohort); no significant interaction was observed."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 132L,
    n_studies = 1L,
    age_range = "18-89 years",
    age_mean = "53.8 +/- 17.1 years",
    weight_range = "39-100 kg",
    weight_mean = "63.2 +/- 11.3 kg",
    sex_female_pct = 31.1,
    race_ethnicity = "Chinese (single centre in Quanzhou, Fujian)",
    disease_state = "Hospitalized adults with epilepsy on stable oral levetiracetam for at least 3 days; 79.4% of the full 160-patient sample took other antiseizure medications",
    renal_function = "Cockcroft-Gault creatinine clearance 108.2 +/- 32.9 mL/min (range 33.3-234.5); renal replacement therapy excluded",
    dose_range = "Oral maintenance levetiracetam (doses not tabulated); steady-state troughs about 30 min before the next dose",
    regions = "China (Quanzhou First Hospital Affiliated to Fujian Medical University, April 2025 - March 2026)",
    notes = "Modelling cohort per Lin 2026 Table 1 (91 male / 41 female). A further 28 patients formed an external validation cohort. Plasma levetiracetam by enzyme-enhanced immunoassay (linear 2-100 ug/mL). Phoenix NLME 8.3, FOCE-ELS."
  )

  ini({
    # Structural parameters: Lin 2026 Table 2 'Estimates (RSE%)' column and the
    # final-model equation printed under it.
    lka <- fixed(log(2.44)); label("Absorption rate constant (1/h)") # Table 2: Ka = 2.44 h-1 (Fixed), taken from Pigeolet 2007 (ref 13, Japanese and Western adults)
    lcl <- log(3.51); label("Apparent clearance CL/F for a woman with CRCL = 106.7 mL/min (L/h)") # Table 2: CL/F = 3.51 L/h (RSE 10.5%); see the note on the sex effect in model()
    lvc <- log(84.53); label("Apparent volume of distribution V/F (L)") # Table 2: V/F = 84.53 L (RSE 12.1%)

    # Covariate effects on CL/F: Table 2 and the printed equation
    # CL/F = 3.51 x (Ccr/106.7)^0.49 x (1 + 0.30 x Gender), Gender male = 1.
    cov_crcl_cl <- 0.49; label("Power exponent of CRCL/106.7 on CL/F (unitless)") # Table 2: theta_Ccr = 0.49 (RSE 18.6%)
    cov_sexm_cl <- 0.30; label("Fractional increase in CL/F for men vs women (unitless)") # Table 2: theta_Gender = 0.30 (RSE 22.4%)

    # IIV: exponential on CL/F only; IIV on V/F was not estimated (Methods,
    # 'Basic Model'). Table 2 reports omega^2, a variance.
    etalcl ~ 0.14 # Table 2: omega2_CL = 0.14 (RSE 16.8%)

    # Proportional residual error: Table 2 'Residual error (proportional)' sigma = 0.35.
    propSd <- 0.35; label("Proportional residual error (fraction)") # Table 2: sigma = 0.35 (RSE 5.4%)
  })
  model({
    # The printed equation multiplies the typical CL/F by (1 + 0.30 x Gender)
    # with Gender = 1 for men, so 3.51 L/h is the WOMAN's typical value and a
    # man's is 3.51 x 1.30 = 4.56 L/h. The male indicator is 1 - SEXF.
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (CRCL / 106.7)^cov_crcl_cl * (1 + cov_sexm_cl * (1 - SEXF))
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg, volume in L -> mg/L (= ug/mL).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
