Tsai_2026_vancomycin <- function() {
  description <- "One-compartment population PK model for intravenous vancomycin in First Nations Australian adults with end-stage renal disease on three-times-weekly intermittent high-flux hemodialysis (Tsai 2026). Clearance is replaced (not augmented) by a higher dialytic clearance while a session is running, gated by the time-varying RRT_HEMODIAL_ACTIVE covariate; actual body weight acts on the volume of distribution through a power function normalised to 75 kg. Log-normal IIV on interdialytic clearance and volume, proportional residual error. Estimated with Monolix SAEM from 302 retrospective TDM concentrations (80 courses, 58 patients)."
  reference <- paste(
    "Tsai D, Hernandez-Mitre MP, Legg A, Martin J, Sajiv C, Kodgire S,",
    "Naughton W, Janson S, Hughes JT, Liu X, Roberts JA. Optimising Therapeutic",
    "Target Attainment in Vancomycin Therapy for Patients Requiring",
    "Intermittent Haemodialysis. Nephrology (Carlton). 2026;31(7):e70239.",
    "doi:10.1111/nep.70239.",
    sep = " "
  )
  vignette <- "Tsai_2026_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Actual body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the volume of distribution, V = 87.02 * (weight / 75)^0.46 (Tsai 2026 Results equation for V). 75 kg is the cohort median actual body weight (Table 1: 75 kg, IQR 66.5-85.5). The only covariate retained in the final model; sex and age were tested and not retained (Methods, 'Population Pharmacokinetic Analysis and Validation'). Treated as time-fixed per course in the source analysis.",
      source_name = "weight (ABW)"
    ),
    RRT_HEMODIAL_ACTIVE = list(
      description = "Hemodialysis-active indicator (1 while an intermittent high-flux hemodialysis session is running, 0 in the interdialytic interval)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no dialysis session running)",
      notes = "Time-varying within subject. Tsai 2026 Results prints the clearance as a two-case conditional, CL = CLnoniHD when dialysis is off and CL = CLiHD when dialysis is on, so the dialytic clearance REPLACES the interdialytic clearance for the duration of a session rather than being added to it (the same replacement rule as the group's Tsai 2023 ceftriaxone and Duke 2024 cefazolin models). Dialysers were high-flux polysulfone (FX80 / FX100 / FX120, Fresenius); sessions were 4 h, and maintenance doses were given during the last hour of a session. The paper does not state the source dataset column name for the dialysis switch.",
      source_name = "dialysis on / off"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 58L,
    n_courses = 80L,
    n_studies = 1L,
    n_samples = 302L,
    age_median = "52 years (IQR 45-61); full range not reported",
    weight_median = "75 kg (IQR 66.5-85.5) actual body weight; full range not reported",
    sex_female_pct = 77.6,
    race_ethnicity = "100% First Nations Australian (Table 1). The Discussion argues that inter-ethnic differences in vancomycin PK are unlikely, so the authors regard the model as transferable to other ethnic backgrounds.",
    disease_state = "Adults (>= 18 years) with end-stage renal disease on intermittent hemodialysis for >= 3 months, prescribed vancomycin with >= 1 recorded concentration. Indications (per course): bacteraemia 35%, skin and soft-tissue infection 31%, diabetic foot infection 18%, other 16%. Median time on hemodialysis 3 years (IQR 1.5-6).",
    renal_function = "End-stage renal disease on three-times-weekly 4 h intermittent high-flux hemodialysis (Helixone polysulfone dialysers FX80 / FX100 / FX120, ultrafiltration coefficients 59 / 73 / 87 mL/h/mmHg, surface areas 1.8 / 2.2 / 2.5 m^2).",
    dose_range = "Loading doses of 1 g or 25 mg/kg actual body weight (maximum 2 g) infused at 500 mg/h outside dialysis; maintenance doses guided by a pre-dialysis-trough nomogram, given during the last hour of a 4 h session three times weekly (intervals of 2, 2 and 3 days). Mean 3.66 doses per course.",
    regions = "Australia (renal dialysis unit and primary referral centre, remote Central Australia)",
    notes = "Retrospective therapeutic-drug-monitoring population PK study (2017-2024). Mostly pre-dialysis trough samples (drawn within 30 min before a session). Plasma vancomycin assayed on a Vitros XT7600 integrated system. Table 1 lists 62 (78%) female for the n = 80 courses, while the Abstract and Results state 45 of the 58 patients were female (77.6%); sex_female_pct uses the patient-level count."
  )

  ini({
    # Structural parameters: Tsai 2026 Table 2, 'Estimate (RSE%)' column
    # (Monolix 2024R1 SAEM final estimates).
    lcl <- log(0.54)
    label("Interdialytic (dialysis-off) clearance CLnoniHD (L/h)")
    # Tsai 2026 Table 2: CL noniHD 0.54 L/h (RSE 4.23%); bootstrap median 0.54 (0.46-0.61)

    lcl_hemodialysis <- log(4.84)
    label("Intradialytic (dialysis-on) clearance CLiHD (L/h)")
    # Tsai 2026 Table 2: CL iHD 4.84 L/h (RSE 7.95%); bootstrap median 4.86 (3.32-6.62)

    lvc <- log(87.02)
    label("Volume of distribution V at 75 kg actual body weight (L)")
    # Tsai 2026 Table 2: V 87.02 L (RSE 3.62%); bootstrap median 86.89 (80.47-93.29)

    cov_wt_vc <- 0.46
    label("Power exponent of actual body weight on V (unitless)")
    # Tsai 2026 Table 2: ABW effect on V 0.46 (RSE 32.9%); Results equation V = 87.02*(weight/75)^0.46

    # Interindividual variability. Table 2 reports the Monolix omega (SD
    # scale) together with the CV%; the CV% is the more precise figure
    # (omega printed to two decimals), so the variance is taken from it via
    # omega^2 = log(CV^2 + 1):
    #   CLnoniHD : CV 22.52% -> omega^2 = 0.049471 (omega 0.2224; printed 0.22)
    #   V        : CV 28.99% -> omega^2 = 0.080697 (omega 0.2841; printed 0.28)
    # No IIV was estimated on CLiHD.
    etalcl ~ 0.049471 # Tsai 2026 Table 2: IIV_CL noniHD 0.22 (CV% 22.52)
    etalvc ~ 0.080697 # Tsai 2026 Table 2: IIV_V 0.28 (CV% 28.99)

    propSd <- 0.14
    label("Proportional residual error (fraction)")
    # Tsai 2026 Table 2: Residual variability, Proportional 0.14 (RSE 4.45%)
  })

  model({
    # Reference weight for the volume covariate: the cohort median actual
    # body weight (Tsai 2026 Table 1; Results equation for V).
    wt_ref <- 75

    vc <- exp(lvc + etalvc) * (WT / wt_ref)^cov_wt_vc
    cl_hemodialysis <- exp(lcl_hemodialysis)

    # Dialysis REPLACES the interdialytic clearance rather than adding to
    # it (Tsai 2026 Results: CL = CLnoniHD when dialysis is off, CLiHD when
    # dialysis is on). The gated total is written into cl itself.
    cl <- (1 - RRT_HEMODIAL_ACTIVE) *
      exp(lcl + etalcl) +
      RRT_HEMODIAL_ACTIVE * cl_hemodialysis

    kel <- cl / vc
    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
