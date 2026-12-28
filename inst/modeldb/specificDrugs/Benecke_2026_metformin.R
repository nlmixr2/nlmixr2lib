Benecke_2026_metformin <- function() {
  description <- "One-compartment population PK model for once-daily oral extended-release (XR) metformin in obese Black South African women living with HIV on dolutegravir-based antiretroviral therapy (Benecke 2026). The XR tablet releases the dose zero-order over an estimated duration D into an absorption (depot) compartment, from which it is absorbed first-order (ka) into the central compartment; elimination is first-order. Apparent clearance CL/F and apparent volume V/F scale with DEXA-measured lean body mass (fixed allometric exponents 0.75 and 1, referenced to the cohort median 51.16 kg). Log-normal IIV on ka, CL/F and V/F; combined additive plus proportional residual error. Dolutegravir exposure (AUC0-24, Ctrough, and a time-varying competitive-inhibition term), eGFR, age and transporter genotype were tested but not retained."
  reference <- paste(
    "Benecke RM, Pillay-Fuentes Lorente V, Decloedt E, van Rensburg R (2026).",
    "Mechanistic Population Pharmacokinetic Modeling of Extended-Release",
    "Metformin in Obese South African Women Living with HIV on Dolutegravir.",
    "Clin Pharmacol Ther. doi:10.1002/cpt.70565.",
    sep = " "
  )
  vignette <- "Benecke_2026_metformin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # The XR dose is given into depot with rate = -2, so rxode2 delivers it
  # zero-order over dur(depot) = d1 (the tablet compartment A_tab of Eq. S1).
  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "metformin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "metformin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    LBM = list(
      description = "Lean body mass measured by whole-body dual-energy X-ray absorptiometry (DEXA)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline, directly measured by DEXA (not a formula estimate; the paper shows that the Janmahasatian lean body weight overestimates DEXA lean mass by a mean 13.34 kg in this cohort, Figure S3). Power form (LBM / 51.16)^e on CL/F (exponent 0.75 fixed) and V/F (exponent 1 fixed); reference 51.16 kg = cohort median LBM (Methods 'Comparison with a DTG-free reference' and Figure 3 caption). Cohort mean 51.6 kg, range 40.8-62.7 kg (Results). For simulation the paper drew LBM from LBM = 42.2 + 0.206 * BMI with residual SD 6.82 kg, bounded to 38-66 kg (Methods 'Body-size and dose spectrum').",
      source_name = "LBM"
    )
  )

  covariatesDataExcluded <- list(
    AUC_DOLUTEGRAVIR = list(
      description = "Dolutegravir steady-state AUC0-24 from non-compartmental analysis",
      units = "mg*h/L",
      type = "continuous",
      notes = "Tested as a power covariate on CL/F; imprecise (RSE > 100%) with negligible change in OFV and not retained. The non-retained point estimate (exponent 0.156, 95% CI -0.18 to 0.50) was used only in a sensitivity simulation comparing the cohort median DTG AUC0-24 24.4 mg*h/L with the 95th percentile 42.0 mg*h/L (8.1% lower metformin AUC0-24; Results 'Covariate effects', Figure S4)."
    ),
    CTROUGH_DOLUTEGRAVIR = list(
      description = "Dolutegravir trough concentration (C at the end of the 24 h dosing interval)",
      units = "mg/L",
      type = "continuous",
      notes = "Tested as a power covariate on CL/F; imprecise (RSE > 100%) and not retained (Results 'Covariate effects')."
    ),
    CONC_DOLUTEGRAVIR = list(
      description = "Time-varying individual plasma dolutegravir concentration",
      units = "mg/L",
      type = "continuous",
      notes = "Tested as a competitive inhibitor of metformin clearance, CL/F_eff = CL/F / (1 + C_DTG / Ki). Ki was unidentifiable (estimate > 10^14 mg/L against observed DTG concentrations of 0.5-3 mg/L, infinite RSE), delta OFV about 0, delta AIC about +2; not retained (Results 'Covariate effects')."
    ),
    EGFR = list(
      description = "Estimated glomerular filtration rate by CKD-EPI",
      units = "mL/min/1.73m^2",
      type = "continuous",
      notes = "Tested as a power covariate on CL/F; no meaningful change in fit, precision or IIV over the narrow observed range 72-110 mL/min/1.73 m^2; not retained."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested; no meaningful change in fit, precision or IIV; not retained."
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = "Body-size descriptor screened alongside BMI, DEXA fat mass and DEXA lean body mass; lean body mass gave the best fit and was the only one retained."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened as a body-size descriptor and not retained; used only to generate LBM for the simulations (LBM = 42.2 + 0.206 * BMI, residual SD 6.82 kg). Cohort range 35.6-56.7 kg/m^2."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    n_observations = 120L,
    age_range = "24-66 years (mean 43.8)",
    bmi_range = "35.6-56.7 kg/m^2 (mean 45.6; class II-III obesity)",
    lbm_range = "40.8-62.7 kg (mean 51.6, median 51.16; DEXA)",
    renal_function = "eGFR 72-110 mL/min/1.73 m^2 (CKD-EPI); preserved renal function",
    sex_female_pct = 100,
    race_ethnicity = c(`Black African` = 100),
    disease_state = "Virally suppressed women living with HIV with severe obesity, without diabetes (excluded from the parent SMART trial NCT05571319)",
    co_medication = "Dolutegravir 50 mg / tenofovir disoproxil fumarate 300 mg / lamivudine 300 mg fixed-dose combination once daily",
    dose_range = "Metformin XR 1000 mg once daily at steady state, taken with a standardised moderate-fat meal after an overnight fast",
    regions = "South Africa (single centre)",
    notes = "Secondary analysis of a pharmacokinetic sub-study of the SMART trial. Steady-state sampling predose and 1, 3, 4, 6, 8, 10 and 12 h after the observed dose; all concentrations above the LLOQ of 15.63 ng/mL. Model fit in Monolix 2024R1 (SAEM)."
  )

  ini({
    lka <- log(0.124); label("First-order absorption rate constant from depot (1/h)") # Table 1 'ka' = 0.124 h-1 (RSE 6.0%)
    lcl <- log(70.2); label("Apparent clearance CL/F at reference LBM 51.16 kg (L/h)") # Table 1 'CL/F' = 70.2 L/h (RSE 6.4%)
    lvc <- log(35.7); label("Apparent central volume V/F at reference LBM 51.16 kg (L)") # Table 1 'V/F' = 35.7 L (RSE 29.6%)
    ld1 <- log(5.15); label("Duration of zero-order release from the XR tablet into depot (h)") # Table 1 'Drelease' = 5.15 h (RSE 4.2%)
    cov_lbm_cl <- fixed(0.75); label("Allometric exponent of LBM on CL/F (unitless)") # Table 1 'beta CL,LBM' = 0.75, fixed a priori
    cov_lbm_vc <- fixed(1); label("Allometric exponent of LBM on V/F (unitless)") # Table 1 'beta V,LBM' = 1.00, fixed a priori

    # Table 1 reports IIV as omega (SD of eta); variance = omega^2
    etalka ~ 0.0361 # Table 1 ka omega = 0.19 (CV 19%); 0.19^2
    etalcl ~ 0.058564 # Table 1 CL/F omega = 0.242 (CV 25%); 0.242^2
    etalvc ~ 0.512656 # Table 1 V/F omega = 0.716 (CV 82%); 0.716^2

    addSd <- 0.0512; label("Additive residual error (mg/L)") # Table 1 'Additive residual error' = 0.0512 mg/L (RSE 18.9%)
    propSd <- 0.0794; label("Proportional residual error (fraction)") # Table 1 'Proportional residual error' = 0.0794 (RSE 17.1%)
  })
  model({
    # Reference LBM = cohort median 51.16 kg (Methods; Figure 3 caption)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (LBM / 51.16)^cov_lbm_cl
    vc <- exp(lvc + etalvc) * (LBM / 51.16)^cov_lbm_vc
    d1 <- exp(ld1)

    kel <- cl / vc

    # Eq. S1: A_tab releases zero-order over D into A_gut (here depot via
    # dur(depot) on a rate = -2 dose), A_gut absorbs first-order into central
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    dur(depot) <- d1

    # central in mg, vc in L -> mg/L
    Cc <- central / vc
    # Monolix combined error; Monolix's default combined1 form g = a + b * f
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
