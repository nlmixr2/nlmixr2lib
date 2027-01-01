AlJalali_2023_vancomycin <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous vancomycin in healthy",
    "adult male volunteers with simultaneous total plasma, in vitro ultrafiltrate,",
    "intravascular microdialysate and retrodialysis observations (Al Jalali 2023).",
    "Total plasma concentration is central / V1. Unbound plasma concentrations are",
    "constant fractions of total plasma: fu_ultrafiltrate for ultrafiltration and",
    "fu_microdialysis for intravascular microdialysis. Raw microdialysate",
    "concentration is the catheter relative recovery (rr_md) times the",
    "microdialysis unbound plasma concentration, and retrodialysis observes the",
    "dialysate-to-perfusate ratio 1 - rr_md. The source fitted raw microdialysate",
    "as the mean over each collection interval (Tunblad integral sampling); here",
    "it is evaluated instantaneously at the observation time."
  )
  reference <- paste(
    "Al Jalali V, Bauer M, Woelfl-Duchek M, Sarhan M, Wicha SG, Poschner S,",
    "Jaeger W, Koenig F, Male C, Zeitlinger M. Pilot Pharmacokinetic Study in",
    "Healthy Adults Using Intravascular Microdialysis Catheters Modified for Use",
    "in Paediatric Patients to Assess Vancomycin Blood Levels. Clin Pharmacokinet.",
    "2023;62(1):77-87. doi:10.1007/s40262-022-01190-7. PMCID PMC9898326."
  )
  vignette <- "AlJalali_2023_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "vancomycin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Total (bound + unbound) vancomycin amount in the central compartment V1; central / vc is the total plasma concentration Cc."
    ),
    peripheral1 = list(
      analyte = "vancomycin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Peripheral distribution compartment V2 of the two-compartment model (Results 'Pharmacometric Data Analysis'; Table 6); not sampled directly."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "median 27 years (IQR 25-28; mean 27.3, SD 5.1)",
    weight_range = "median 77.6 kg (IQR 72-80; mean 75.5, SD 6.4)",
    height_range = "median 178 cm (IQR 176-182)",
    sex_female_pct = 0,
    race_ethnicity = "Not reported",
    disease_state = "Healthy adult male volunteers",
    renal_function = "CKD-EPI eGFR median 120.5 mL/min (IQR 107-122); all within normal range (Table 3)",
    albumin = "Serum albumin median 45.5 g/L (IQR 45-47); total protein median 71.7 g/L (IQR 69-72); plasma protein binding median 49.7% (IQR 45-52; mean 49%, SD 1.7%) (Table 3)",
    dose_range = "Single 1000 mg intravenous infusion of vancomycin over 60 min",
    regions = "Austria (single centre, Department of Clinical Pharmacology, Medical University of Vienna)",
    notes = "Prospective, open-label, single-centre PK study in 10 healthy adult male volunteers (Table 3). Plasma sampled at baseline and 0.5, 1, 2, 3, 4, 5, 6, 8, 12 and 24 h; duplicate modified intravascular microdialysis probes (20G IV line, 1% human albumin perfusate at 2.0 uL/min; 18 of 20 probes included after excluding 2 probes with retrodialysis loss < 10%) sampled over matching intervals (15-45 min, 45-75 min, 1.5-2.5, 2.5-3.5, 3.5-4.5, 4.5-5.5, 5.5-6.5, 7.5-8.5, 11.5-12.5 and 23.5-24.5 h), followed by retrodialysis calibration (10 ug/mL vancomycin in 1% human albumin, 2.0 uL/min, 30 min run-in and 2 x 30 min samples). Ex vivo plasma ultrafiltration spiked at 2.5 and 50 mg/L. Fitted in NONMEM 7.4.3 with PsN; uncertainty by LLP-SIR (Table 6)."
  )

  ini({
    # Structural two-compartment PK parameters for total plasma vancomycin (Table 6)
    lcl <- log(4.74); label("Clearance CL (L/h)") # Table 6 CL = 4.74 L/h (95% CI 4.47-5.02)
    lvc <- log(10.8); label("Central volume of distribution V1 (L)") # Table 6 V1 = 10.8 L (95% CI 9.27-12.5)
    lq <- log(4.95); label("Intercompartmental clearance Q (L/h)") # Table 6 Q = 4.95 L/h (95% CI 4.2-5.8)
    lvp <- log(19.0); label("Peripheral volume of distribution V2 (L)") # Table 6 V2 = 19.0 L (95% CI 17.8-20.2)

    # Microdialysis probe relative recovery and method-specific fractions unbound (Table 6)
    lrr_md <- log(0.175); label("Relative recovery of the intravascular microdialysis probe (fraction)") # Table 6 Recovery = 0.175 (95% CI 0.156-0.193; Results text prints 17.6%)
    lfu_microdialysis <- log(0.48); label("Fraction unbound in plasma estimated from microdialysis (fraction)") # Table 6 FUMD = 0.48 (95% CI 0.40-0.59)
    lfu_ultrafiltrate <- log(0.51); label("Fraction unbound in plasma estimated from ultrafiltration (fraction)") # Table 6 FUUF = 0.51 (95% CI 0.50-0.53)

    # Inter-individual variability, log-normal (Methods 'Statistics, Pharmacokinetic Analysis and Study Endpoints'; Table 6).
    # Table 6 footnote a states 'IIV was calculated as square root of the estimated variance in NONMEM', so omega^2 = (CV/100)^2.
    etalcl ~ 0.090^2 # Table 6 IIV CL = 9.0 %CV; footnote a gives sqrt(omega^2)
    etalvc ~ 0.210^2 # Table 6 IIV V1 = 21.0 %CV; footnote a gives sqrt(omega^2)
    etalrr_md ~ 0.157^2 # Table 6 IIV Recovery = 15.7 %CV; footnote a gives sqrt(omega^2)
    etalfu_microdialysis ~ 0.277^2 # Table 6 IIV FUMD = 27.7 %CV; footnote a gives sqrt(omega^2)

    # Residual error, proportional per observation type (Table 6)
    propSd <- 0.139; label("Proportional residual error, total plasma Cc (fraction)") # Table 6 sigma Plasma Prop. = 13.9 %CV (95% CI 11.3-17.9)
    propSd_Cc_ultrafiltrate_unbound <- 0.071; label("Proportional residual error, ultrafiltrate Cu_ultrafiltrate (fraction)") # Table 6 sigma UF Prop. = 7.1 %CV (95% CI 5.6-8.6)
    propSd_Cmd <- 0.347; label("Proportional residual error, raw microdialysate Cmd (fraction)") # Table 6 sigma MD Prop. = 34.7 %CV (95% CI 30.2-39.2)
    propSd_Crd_ratio <- 0.055; label("Proportional residual error, retrodialysis ratio Crd_ratio (fraction)") # Table 6 sigma Recovery Prop. = 5.5 %CV (95% CI 4.1-7.2)
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    rr_md <- exp(lrr_md + etalrr_md)
    fu_microdialysis <- exp(lfu_microdialysis + etalfu_microdialysis)
    fu_ultrafiltrate <- exp(lfu_ultrafiltrate)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Total plasma and constant-fraction unbound plasma concentrations (Results)
    Cc <- central / vc
    Cc_ultrafiltrate_unbound <- fu_ultrafiltrate * Cc
    Cc_microdialysis_unbound <- fu_microdialysis * Cc

    # Raw microdialysate concentration and retrodialysis ratio (Tunblad et al.
    # 2004). The source fitted Cmd as the mean over each collection interval;
    # here it is evaluated at the observation time (midpoint of the interval).
    Cmd <- rr_md * Cc_microdialysis_unbound
    Crd_ratio <- 1 - rr_md

    Cc ~ prop(propSd)
    Cc_ultrafiltrate_unbound ~ prop(propSd_Cc_ultrafiltrate_unbound)
    Cmd ~ prop(propSd_Cmd)
    Crd_ratio ~ prop(propSd_Crd_ratio)
  })
}
