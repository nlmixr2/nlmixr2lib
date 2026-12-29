Velasquez_2016_citalopram_gd18_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment linear PK model for racemic",
    "(+/-)-citalopram in pregnant CD-1 dams at gestational day 18 (GD18)",
    "after a single weight-adjusted 20 mg/kg (mean 1.17 mg) intraperitoneal",
    "bolus dose (Velasquez 2016). Macro-constants (A, B, alpha, beta) fitted",
    "in SAAM II to maternal serum concentrations from 3.5 min to 3.5 h",
    "(Supplementary Table 1, E18) are converted exactly into clearance/volume",
    "parameters for a bolus into the central compartment. Companion models",
    "from the same paper cover nonpregnant",
    "(Velasquez_2016_citalopram_nonpregnant_mouse), pregnant GD14",
    "(Velasquez_2016_citalopram_gd14_mouse), and pregnant GD18 fixed-dose",
    "(Velasquez_2016_citalopram_gd18fd_mouse) mice.",
    sep = " "
  )
  reference <- paste(
    "Velasquez JC, Goeden N, Herod SM, Bonnin A. Maternal Pharmacokinetics",
    "and Fetal Disposition of (+/-)-Citalopram during Mouse Pregnancy.",
    "ACS Chem Neurosci. 2016;7(3):327-338.",
    "doi:10.1021/acschemneuro.5b00287. PMID: 26765210; PMCID: PMC5384759.",
    "Parameters derived analytically from Supplementary Table 1 (E18)",
    "and verified against Tables 2-3 and Methods.",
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
    species = "mouse (CD-1, pregnant female at GD18)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "8-10 weeks",
    gestational_day = "GD18 (E18)",
    weight_mean = "58.7 +/- 2.8 g (n = 37, Supplementary Table 2)",
    sex_female_pct = 100,
    disease_state = "healthy pregnant mice at gestational day 18",
    dose_range = "20 mg/kg weight-adjusted (mean 1.17 +/- 0.05 mg) single IP injection",
    notes = paste(
      "Destructive sampling with N = 3 dams per time point from 3.5 min to",
      "3.5 h post-dose (Methods). Maternal serum citalopram measured by",
      "HPLC-FLD (LOD 1.5 ng/mL). Fitted in SAAM II using a two-stage",
      "population PK approach to C(t) = A*exp(-alpha*t) + B*exp(-beta*t);",
      "no IIV variance or residual error magnitude was published."
    )
  )

  ini({
    # Analytical bijection from Supplementary Table 1 (E18):
    # A = 1044 ng/mL, B = 1309 ng/mL, alpha = 5.16 1/h, beta = 0.644 1/h;
    # Mean dose = 1.17 mg = 1,170,000 ng (Results and Methods: '1.17 +/- 0.05 mg CIT').
    # C0 = A + B = 2353 ng/mL; Vc = Dose / C0 = 497.24 mL (Tables 2-3 print
    # VD = 50.9 mL, reflecting a 10-fold decimal reporting error; see
    # vignette Assumptions and deviations).
    # k21 = (A*beta + B*alpha)/(A + B) = 3.1563 1/h;
    # k10 = alpha*beta/k21 = 1.0528 1/h;
    # k12 = alpha + beta - k21 - k10 = 1.5949 1/h.
    lvc <- log(497.24); label("Central volume of distribution Vc (mL)")        # Supp Table 1 + Methods: Dose / (A + B) = 1170000 / (1044 + 1309)
    lcl <- log(523.51); label("Systemic clearance CL (mL/h)")                  # Supp Table 1 + Methods: Dose / (A/alpha + B/beta); Table 2 reports 537 +/- 19 mL/h, Table 3 reports 544 +/- 39 mL/h
    lvp <- log(251.25); label("Peripheral volume of distribution Vp (mL)")     # Supp Table 1: Vc * k12 / k21
    lq  <- log(793.03); label("Intercompartmental clearance Q (mL/h)")         # Supp Table 1: Vc * k12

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
