Velasquez_2016_citalopram_nonpregnant_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment linear PK model for racemic",
    "(+/-)-citalopram in nonpregnant female CD-1 mice after a single",
    "0.6 mg (20 mg/kg) intraperitoneal bolus dose (Velasquez 2016).",
    "Macro-constants (A, B, alpha, beta) fitted in SAAM II to serum",
    "concentrations from 3.5 min to 3.5 h (Supplementary Table 1) are",
    "converted exactly into clearance/volume parameters for a bolus into",
    "the central compartment. Companion models from the same paper cover",
    "pregnant GD14 (Velasquez_2016_citalopram_gd14_mouse), pregnant GD18",
    "weight-adjusted (Velasquez_2016_citalopram_gd18_mouse), and pregnant",
    "GD18 fixed-dose (Velasquez_2016_citalopram_gd18fd_mouse) dams.",
    sep = " "
  )
  reference <- paste(
    "Velasquez JC, Goeden N, Herod SM, Bonnin A. Maternal Pharmacokinetics",
    "and Fetal Disposition of (+/-)-Citalopram during Mouse Pregnancy.",
    "ACS Chem Neurosci. 2016;7(3):327-338.",
    "doi:10.1021/acschemneuro.5b00287. PMID: 26765210; PMCID: PMC5384759.",
    "Parameters derived analytically from Supplementary Table 1 (Non-pregnant)",
    "and verified against Table 1 and Methods.",
    sep = " "
  )
  vignette <- "Velasquez_2016_citalopram_mouse"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "citalopram",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "citalopram",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (CD-1, nonpregnant female)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "8-10 weeks",
    weight_mean = "30.1 +/- 1.5 g (n = 19, Supplementary Table 2)",
    sex_female_pct = 100,
    disease_state = "healthy nonpregnant adult female mice",
    dose_range = "0.6 mg (20 mg/kg) single IP injection",
    notes = paste(
      "Destructive sampling with N = 3 mice per time point from 3.5 min to",
      "3.5 h post-dose (Methods). Serum citalopram measured by HPLC-FLD",
      "(LOD 1.5 ng/mL). Fitted in SAAM II using a two-stage population PK",
      "approach to C(t) = A*exp(-alpha*t) + B*exp(-beta*t); no IIV variance",
      "or residual error magnitude was published."
    )
  )

  ini({
    # Analytical bijection from Supplementary Table 1 (Non-pregnant):
    # A = 1282 ng/mL, B = 769 ng/mL, alpha = 22.7 1/h, beta = 0.653 1/h;
    # Dose = 0.6 mg = 600,000 ng (Methods 'Citalopram Administration', Table 1).
    # C0 = A + B = 2051 ng/mL; Vc = Dose / C0 = 292.54 mL (Table 1 prints
    # VD = 29.3 mL, a 10-fold decimal reporting error relative to Dose/C0
    # and CL/k10; see vignette Assumptions and deviations).
    # k21 = (A*beta + B*alpha)/(A + B) = 8.9193 1/h;
    # k10 = alpha*beta/k21 = 1.6619 1/h (matches Results text 1.67 1/h);
    # k12 = alpha + beta - k21 - k10 = 12.7718 1/h.
    lvc <- log(292.54); label("Central volume of distribution Vc (mL)")        # Supp Table 1 + Table 1: Dose / (A + B) = 600000 / (1282 + 769)
    lcl <- log(486.18); label("Systemic clearance CL (mL/h)")                  # Supp Table 1 + Table 1: Dose / (A/alpha + B/beta); Table 1 reports 486 +/- 9 mL/h
    lvp <- log(418.90); label("Peripheral volume of distribution Vp (mL)")     # Supp Table 1: Vc * k12 / k21
    lq  <- log(3736.27); label("Intercompartmental clearance Q (mL/h)")        # Supp Table 1: Vc * k12

    # Two-stage SAAM II mean curve fit; no residual error SD published.
    propSd <- fixed(0); label("Proportional residual error; not published (fraction)") # Methods: residual error not reported
  })

  model({
    vc <- exp(lvc)
    cl <- exp(lcl)
    vp <- exp(lvp)
    q  <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central)     <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # central is in mg and vc is in mL; multiply by 1e6 to convert mg/mL to ng/mL.
    Cc <- 1e6 * central / vc
    Cc ~ prop(propSd)
  })
}
