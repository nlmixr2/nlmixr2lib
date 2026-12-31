Velasquez_2016_citalopram_gd18fd_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment linear PK model for racemic",
    "(+/-)-citalopram in pregnant CD-1 dams at gestational day 18 given a",
    "nonpregnant-equivalent fixed 0.6 mg intraperitoneal bolus dose (GD18FD,",
    "labelled E18-NP in Supplementary Table 1; Velasquez 2016).",
    "Macro-constants (A, B, alpha, beta) fitted in SAAM II to maternal serum",
    "concentrations from 3.5 min to 3.5 h are converted exactly into",
    "clearance/volume parameters for a bolus into the central compartment.",
    "Companion models from the same paper cover nonpregnant",
    "(Velasquez_2016_citalopram_nonpregnant_mouse), pregnant GD14",
    "(Velasquez_2016_citalopram_gd14_mouse), and pregnant GD18",
    "weight-adjusted (Velasquez_2016_citalopram_gd18_mouse) mice.",
    sep = " "
  )
  reference <- paste(
    "Velasquez JC, Goeden N, Herod SM, Bonnin A. Maternal Pharmacokinetics",
    "and Fetal Disposition of (+/-)-Citalopram during Mouse Pregnancy.",
    "ACS Chem Neurosci. 2016;7(3):327-338.",
    "doi:10.1021/acschemneuro.5b00287. PMID: 26765210; PMCID: PMC5384759.",
    "Parameters derived analytically from Supplementary Table 1 (E18-NP)",
    "and verified against Tables 1-2 and Methods.",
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
    species = "mouse (CD-1, pregnant female at GD18, fixed dose)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "8-10 weeks",
    gestational_day = "GD18 (E18)",
    weight_mean = "58.7 +/- 2.8 g (n = 37, Supplementary Table 2)",
    sex_female_pct = 100,
    disease_state = "healthy pregnant mice at gestational day 18 (fixed-dose maintenance arm)",
    dose_range = "0.6 mg fixed dose (nonpregnant 20 mg/kg equivalent) single IP injection",
    notes = paste(
      "Destructive sampling with N = 3 dams per time point from 3.5 min to",
      "3.5 h post-dose (Methods). Maternal serum citalopram measured by",
      "HPLC-FLD (LOD 1.5 ng/mL). Fitted in SAAM II using a two-stage",
      "population PK approach to C(t) = A*exp(-alpha*t) + B*exp(-beta*t);",
      "no IIV variance or residual error magnitude was published."
    )
  )

  ini({
    # Analytical bijection from Supplementary Table 1 (E18-NP = GD18FD):
    # A = 1163 ng/mL, B = 504 ng/mL, alpha = 4.36 1/h, beta = 0.744 1/h;
    # Fixed dose = 0.6 mg = 600,000 ng (Results and Methods).
    # C0 = A + B = 1667 ng/mL; Vc = Dose / C0 = 359.93 mL (Tables 1-2 print
    # VD = 36.0 mL, a 10-fold decimal reporting error relative to Dose/C0
    # and CL/k10; see vignette Assumptions and deviations).
    # k21 = (A*beta + B*alpha)/(A + B) = 1.8373 1/h;
    # k10 = alpha*beta/k21 = 1.7656 1/h (matches Results text 1.76 1/h);
    # k12 = alpha + beta - k21 - k10 = 1.5012 1/h.
    lvc <- log(359.93); label("Central volume of distribution Vc (mL)")        # Supp Table 1 + Table 1: Dose / (A + B) = 600000 / (1163 + 504)
    lcl <- log(635.48); label("Systemic clearance CL (mL/h)")                  # Supp Table 1 + Table 1: Dose / (A/alpha + B/beta); Tables 1-2 report 647 +/- 20 mL/h
    lvp <- log(294.08); label("Peripheral volume of distribution Vp (mL)")     # Supp Table 1: Vc * k12 / k21
    lq  <- log(540.31); label("Intercompartmental clearance Q (mL/h)")         # Supp Table 1: Vc * k12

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
