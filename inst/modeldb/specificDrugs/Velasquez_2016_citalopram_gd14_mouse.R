Velasquez_2016_citalopram_gd14_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment linear PK model for racemic",
    "(+/-)-citalopram in pregnant CD-1 dams at gestational day 14 (GD14)",
    "after a single weight-adjusted 20 mg/kg (mean 0.9 mg) intraperitoneal",
    "bolus dose (Velasquez 2016). Macro-constants (A, B, alpha, beta) fitted",
    "in SAAM II to maternal serum concentrations from 3.5 min to 3.5 h",
    "(Supplementary Table 1, E14) are converted exactly into clearance/volume",
    "parameters for a bolus into the central compartment. Companion models",
    "from the same paper cover nonpregnant",
    "(Velasquez_2016_citalopram_nonpregnant_mouse), pregnant GD18",
    "weight-adjusted (Velasquez_2016_citalopram_gd18_mouse), and pregnant",
    "GD18 fixed-dose (Velasquez_2016_citalopram_gd18fd_mouse) mice.",
    sep = " "
  )
  reference <- paste(
    "Velasquez JC, Goeden N, Herod SM, Bonnin A. Maternal Pharmacokinetics",
    "and Fetal Disposition of (+/-)-Citalopram during Mouse Pregnancy.",
    "ACS Chem Neurosci. 2016;7(3):327-338.",
    "doi:10.1021/acschemneuro.5b00287. PMID: 26765210; PMCID: PMC5384759.",
    "Parameters derived analytically from Supplementary Table 1 (E14)",
    "and verified against Table 3 and Methods.",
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
    species = "mouse (CD-1, pregnant female at GD14)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "8-10 weeks",
    gestational_day = "GD14 (E14)",
    weight_mean = "43.3 +/- 1.9 g (n = 25, Supplementary Table 2)",
    sex_female_pct = 100,
    disease_state = "healthy pregnant mice at gestational day 14",
    dose_range = "20 mg/kg weight-adjusted (mean 0.9 +/- 0.04 mg) single IP injection",
    notes = paste(
      "Destructive sampling with N = 3 dams per time point from 3.5 min to",
      "3.5 h post-dose (Methods). Maternal serum citalopram measured by",
      "HPLC-FLD (LOD 1.5 ng/mL). Fitted in SAAM II using a two-stage",
      "population PK approach to C(t) = A*exp(-alpha*t) + B*exp(-beta*t);",
      "no IIV variance or residual error magnitude was published."
    )
  )

  ini({
    # Analytical bijection from Supplementary Table 1 (E14):
    # A = 1592 ng/mL, B = 687 ng/mL, alpha = 4.69 1/h, beta = 0.664 1/h;
    # Mean dose = 0.9 mg = 900,000 ng (Methods: 'E14 = 0.9 +/- 0.04 mg CIT').
    # C0 = A + B = 2279 ng/mL; Vc = Dose / C0 = 394.91 mL (Table 3 prints
    # VD = 41.7 mL, reflecting a 10-fold decimal reporting error; see
    # vignette Assumptions and deviations).
    # k21 = (A*beta + B*alpha)/(A + B) = 1.8776 1/h;
    # k10 = alpha*beta/k21 = 1.6586 1/h;
    # k12 = alpha + beta - k21 - k10 = 1.8178 1/h.
    lvc <- log(394.91); label("Central volume of distribution Vc (mL)")        # Supp Table 1 + Methods: Dose / (A + B) = 900000 / (1592 + 687)
    lcl <- log(654.98); label("Systemic clearance CL (mL/h)")                  # Supp Table 1 + Methods: Dose / (A/alpha + B/beta); Table 3 reports 689 +/- 15 mL/h
    lvp <- log(382.33); label("Peripheral volume of distribution Vp (mL)")     # Supp Table 1: Vc * k12 / k21
    lq  <- log(717.87); label("Intercompartmental clearance Q (mL/h)")         # Supp Table 1: Vc * k12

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
