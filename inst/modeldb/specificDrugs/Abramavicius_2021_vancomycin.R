Abramavicius_2021_vancomycin <- function() {
  description <- "One-compartment IV bolus population PK model for vancomycin in hospitalised adults with acute kidney injury (Abramavicius 2021), fitted in SAS PROC NLMIXED to sparse trough concentrations from 34 patients. Clearance is an uncentred exponential function of Cockcroft-Gault creatinine clearance and volume of distribution an uncentred exponential function of total body weight. The source prints only the typical-value equation: neither the between-subject variances nor the residual-error model are reported, so all random effects and residual-error magnitudes are encoded as zero and the model gives population-typical predictions."
  reference <- "Abramavicius S, Galaune V, Tunaityte A, Vitkauskiene A, Gumbrevicius G, Radzeviciene A, Maciulaitis R. The Glomerular Filtration Rate Estimators in the Pharmacokinetic Modelling in Acute Kidney Injury: An Observational Study. Antibiotics (Basel). 2021;10(2):158. doi:10.3390/antibiotics10020158"
  vignette <- "Abramavicius_2021_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Vancomycin was given as intravenous infusions, but the published final
  # model (Abramavicius 2021 equation 5) is the bolus form
  # dose/vol * exp(-(CL/Vol) * time), so the dose enters `central` directly.
  # Concentrations were measured in serum (Section 2.3, turbidimetric
  # inhibition immunoassay of 'VCM serum concentrations').
  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance estimated by the Cockcroft-Gault equation (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Source name CG. Abramavicius 2021 equation 5 enters it as the UNCENTRED exponential term exp(-5.5079 + 0.01593 * CG (mL/min)) on clearance. Appendix A equation A5 gives the estimator: [140 - age (years)] x body weight (kg) / (72 x serum creatinine (mg/dL)), 15% less in women; it is in raw mL/min with no BSA normalization (the BSA adjustment in Section 2.4 applies only to the individual single-dose-infusion models, not to the population model). Table 1 mean 41.77 mL/min (SD 27.19). In acute kidney injury serum creatinine is not at steady state; Section 3 states that the first creatinine was measured before the first vancomycin dose and the second before the second dose, but does not say which of the two (or their mean) entered the population model.",
      source_name = "CG"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Source name 'weight (kg)'. Abramavicius 2021 equation 5 enters it as the UNCENTRED exponential term exp(2.8501 + 0.01306 * weight (kg)) on volume of distribution. Table 1 mean 87.65 kg (SD 25.91).",
      source_name = "weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 34L,
    n_studies = 1L,
    n_sites = 1L,
    age_range = "adults (18 years and older)",
    age_mean = "62.19 years (SD 15.61) (Table 1)",
    weight_mean = "87.65 kg (SD 25.91) (Table 1)",
    height_mean = "172.76 cm (SD 9.10) (Table 1)",
    sex_female_pct = 25,
    disease_state = "Hospitalised adults receiving vancomycin who developed non-vancomycin-induced acute kidney injury (KDIGO: serum creatinine rise of at least 0.3 mg/dL within 48 h, or to at least 1.5 times baseline within 7 days, or oliguria below 0.5 mL/kg/h for 6 h). Patients on haemodialysis or with chronic renal failure were excluded. Indications (Figure 1): endocarditis 12, soft-tissue infection 7, osteomyelitis 3, and 2 or fewer each of peritonitis, febrile neutropenia, cholangitis, pyelonephritis, meningitis, pneumonia, mediastinitis and infection of unknown cause.",
    dose_range = "First dose 15 mg/kg intravenous infusion, not reduced for the degree of renal injury (Section 2.3).",
    regions = "Lithuania (Lithuanian University of Health Sciences Kaunas Clinics)",
    renal_function = "Table 1 means: serum creatinine 263.91 umol/L (SD 204.73); Cockcroft-Gault 41.77 mL/min (SD 27.19); MDRD 30.35 (SD 22.27); CKD-EPI 30.48 (SD 21.84); Chen kinetic eGFR 29.34 (SD 19.92); Yashiro kinetic eGFR 25.42 (SD 16.63); Jelliffe and Jelliffe 44.36 (SD 30.71).",
    sampling = "Sparse: one trough concentration per patient, drawn no more than 1 h before the second vancomycin dose (Section 2.3).",
    notes = "Retrospective observational study: 163 vancomycin-treated patients screened (1 January 2016 to 1 January 2017), 40 with acute kidney injury identified (26 men, 14 women); 34 used for model development and 6 held out for external evaluation (MPE -16.91%, MAE 24.47%). Section 3 gives the development set as '24 men and 8 women', which sums to 32, not 34; sex_female_pct is 8/32. Table 1 does not say whether it summarises the 34 or the 40 patients. Fit in SAS University Edition PROC NLMIXED (first-order method, dual quasi-Newton). Six creatinine-based GFR estimators were compared as clearance covariates (Table 4); Cockcroft-Gault gave the lowest -2 log-likelihood and AIC."
  )

  ini({
    # Abramavicius 2021 equation 5 (Section 3), the printed final model:
    #   Predicted concentration = dose/vol * exp(-1 * (CL/Vol) * time)
    #   CL  = exp(-5.5079 + 0.01593 * CG (mL/min))
    #   vol = exp( 2.8501 + 0.01306 * weight (kg))
    # Table 4 gives clearance in L/min; exp(-5.5079) = 0.00406 L/min matches
    # its 'Model with CG' row (0.004 L/min) and exp(2.8501) = 17.29 L matches
    # that row's volume (17.29 L) exactly, so the intercepts are the values
    # at CG = 0 and weight = 0. CL is converted from L/min to L/h in model().
    lcl <- -5.5079
    label("log clearance at CRCL = 0 (log L/min; converted to L/h in model())") # Abramavicius 2021 equation 5; Table 4 'Model with CG' pop. clearance 0.004 L/min
    lvc <- 2.8501
    label("log volume of distribution at WT = 0 (log L)") # Abramavicius 2021 equation 5; Table 4 'Model with CG' pop. volume 17.29 L

    e_crcl_cl <- 0.01593
    label("Exponential coefficient of CRCL on CL (per mL/min)") # Abramavicius 2021 equation 5
    e_wt_vc <- 0.01306
    label("Exponential coefficient of WT on V (per kg)") # Abramavicius 2021 equation 5

    # Between-subject variability. Section 2.6 says the final model carried
    # random effects on clearance and volume, but no variance, CV% or
    # shrinkage is reported anywhere in the article (Table 4's last row,
    # 'Model with 2 random effects based on CG', gives only clearance 0.091
    # L/min and volume 7.91 L, which disagree with equation 5). Encoded as
    # zero rather than invented.
    etalcl ~ fixed(0) # Abramavicius 2021 Section 2.6 (random effect on clearance declared; magnitude not reported)
    etalvc ~ fixed(0) # Abramavicius 2021 Section 2.6 (random effect on volume declared; magnitude not reported)

    # Residual error. PROC NLMIXED requires a residual model, but neither its
    # form nor its magnitude is reported, so both a proportional and an
    # additive component are declared and fixed at zero.
    propSd <- fixed(0)
    label("Proportional residual SD (fraction; not reported in the source)") # not reported
    addSd <- fixed(0)
    label("Additive residual SD (mg/L; not reported in the source)") # not reported
  })
  model({
    # Equation 5. Both covariate terms are uncentred exponentials exactly as
    # printed. The factor 60 converts the published L/min clearance to L/h.
    cl <- 60 * exp(lcl + e_crcl_cl * CRCL + etalcl)
    vc <- exp(lvc + e_wt_vc * WT + etalvc)

    kel <- cl / vc

    d/dt(central) <- -kel * central

    # Dose in mg and volume in L, so central/vc is mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
