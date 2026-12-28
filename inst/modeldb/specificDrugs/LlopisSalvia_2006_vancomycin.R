LlopisSalvia_2006_vancomycin <- function() {
  description <- "Two-compartment IV population PK model for vancomycin in critically ill adult ICU patients (Llopis-Salvia 2006). Clearance is the sum of a renal arm proportional to Cockcroft-Gault creatinine clearance and a non-renal arm proportional to total body weight; central and peripheral volumes are proportional to total body weight; intercompartmental clearance is a single fixed-effect constant. Log-normal inter-individual variability on CL, Vc and Vp (converted from the paper's proportional 1 + eta form) and combined proportional + additive residual error."
  reference <- "Llopis-Salvia P, Jimenez-Torres NV. Population pharmacokinetic parameters of vancomycin in critically ill patients. J Clin Pharm Ther. 2006;31(5):447-454. doi:10.1111/j.1365-2710.2006.00762.x"
  vignette <- "LlopisSalvia_2006_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Source symbol TBW. Llopis-Salvia 2006 Table 1, group A (model-building cohort, n = 30): mean 75.00 kg (SD 12.50, range 50-130). Enters the model uncentred and linearly: non-renal CL = 0.015 L/h/kg * TBW, Vc = 0.414 L/kg * TBW and Vp = 1.32 L/kg * TBW (Table 3).",
      source_name = "TBW"
    ),
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance computed on lean body weight, raw mL/min (not BSA-normalised), capped at 120 mL/min",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Source symbol Clcr. Llopis-Salvia 2006 Eq. 2: Clcr = LBW (kg) * (140 - age) / (Cr (mg/dL) * 72), multiplied by 0.85 for women, with a maximum of 120 mL/min adopted when serum creatinine is below 0.5 mg/dL (Methods, Patients). Note the weight term is LEAN body weight, not total body weight. Table 1 group A: initial Clcr mean 68.45 mL/min (SD 32.17, range 21.95-120.00). Enters CL uncentred and linearly as 0.034 L/h per mL/min of Clcr (Table 3; Eq. 1 ClVAN = p * Clcr + Clnr).",
      source_name = "Clcr"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "18-77 years (group A, model building)",
    age_median = "67 years (group A)",
    weight_range = "50-130 kg (group A)",
    weight_median = "75.0 kg (group A mean, SD 12.5)",
    sex_female_pct = 36.7,
    race_ethnicity = "Not reported (single-centre Spanish ICU cohort)",
    disease_state = "Adult critically ill ICU patients with suspected or documented infection by vancomycin-sensitive micro-organisms (empirical treatment in 66%, documented infection in 34%; Staphylococcus spp. 83% of isolates). Stable renal function (plasma creatinine fluctuation no more than +/- 0.5 mg/dL); no patient on renal replacement therapy.",
    dose_range = "Intravenous intermittent infusion, mostly over at least 60 min (70% of doses), mainly twice daily; group A mean 17.3 mg/kg/day (SD 8.4, range 4.9-38.7).",
    regions = "Spain (ICU of the University Hospital Dr Peset, Valencia)",
    renal_function = "Cockcroft-Gault (lean body weight) creatinine clearance, group A initial mean 68.45 mL/min (SD 32.17, range 21.95-120), final mean 71.91 mL/min (SD 34.37).",
    n_concentrations = 234L,
    notes = "Retrospective cohort of 50 ICU patients collected over 4 years; randomised into a model-building group A (30 patients, 234 serum concentrations, 11 women : 19 men) and an external-validation group B (20 patients, 103 concentrations; 20 paired steady-state Cmax/Cmin used for a priori prediction). Routine TDM sampling (fluorescence polarisation immunoassay, TDx-FLx; CV < 6%, sensitivity limit 2.0 mg/L). Non-steady-state concentrations excluded. Fit in NONMEM with FOCE (Table 1, Results, Methods)."
  )

  ini({
    # Table 3 (p. 451), 'Fixed parameters'; Cl (L/h) = theta1 * Clcr + theta2 * TBW, Clcr in mL/min, TBW in kg.
    lcl_renal <- log(0.034); label("Renal CL slope on creatinine clearance (L/h/(mL/min))") # Table 3 theta1 = 0.034 (95% CI 0.010, 0.056)
    lcl_nonrenal <- log(0.015); label("Non-renal CL per kg total body weight (L/h/kg)") # Table 3 theta2 = 0.015 (95% CI -0.001, 0.039)
    lvc <- log(0.414); label("Central volume per kg total body weight (L/kg)") # Table 3 'Vc (L/h) = theta3 * TBW', theta3 = 0.414 (95% CI 0.356, 0.471)
    lq <- log(7.48); label("Intercompartmental clearance (L/h)") # Table 3 'Q (L/h) = theta4', theta4 = 7.48 (95% CI 6.151, 8.809)
    lvp <- log(1.32); label("Peripheral volume per kg total body weight (L/kg)") # Table 3 'Vp (L/kg) = theta5 * TBW', theta5 = 1.32 (95% CI 0.785, 1.855)

    # Table 3 'Interindividual variability' (% CV); paper form TV * (1 + eta) (Eqs. 4-6),
    # encoded log-normal with omega^2 = log(1 + CV^2). No IIV on Q.
    etalcl ~ log(1 + 0.292^2) # Table 3 'Cl (% CV)' = 29.2 (95% CI 12.93, 45.47)
    etalvc ~ log(1 + 0.364^2) # Table 3 'Vc (% CV)' = 36.4 (95% CI 19.18, 53.61)
    etalvp ~ log(1 + 0.398^2) # Table 3 'VP (% CV)' = 39.8 (95% CI 22.28, 57.32)

    # Table 3 'Residual variability'; Eq. 3 Y = F * (1 + eps1) + eps2.
    propSd <- 0.239; label("Proportional residual error (fraction)") # Table 3 sigma1 = 23.9 (% CV; 95% CI 8.63, 39.16)
    addSd <- sqrt(18.5); label("Additive residual error (mg/L)") # Table 3 sigma2 = 18.5, read as the additive variance in (mg/L)^2 (95% CI 4.60, 32.40); SD = 4.301 mg/L
  })
  model({
    # Eq. 1 and Table 3: ClVAN = theta1 * Clcr + theta2 * TBW (L/h); IIV on the total.
    cl <- (exp(lcl_renal) * CRCL + exp(lcl_nonrenal) * WT) * exp(etalcl)
    vc <- exp(lvc + etalvc) * WT
    q <- exp(lq)
    vp <- exp(lvp + etalvp) * WT

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, vc in L -> mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
