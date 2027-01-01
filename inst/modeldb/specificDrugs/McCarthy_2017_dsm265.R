McCarthy_2017_dsm265 <- function() {
  description <- paste(
    "Two-compartment population PK model for the long-acting antimalarial",
    "DHODH inhibitor DSM265 in plasma after single fasted oral doses",
    "(25-800 mg) in healthy adult male volunteers (McCarthy et al. 2017).",
    "Features zero-order absorption directly into the central compartment",
    "with dose-dependent absorption duration (D1: 1.84 h for <= 250 mg,",
    "3.51 h for >= 400 mg) and dose-dependent relative bioavailability",
    "(F1: 1 reference for <= 250 mg, 0.87 at 400 mg, 0.75 at 600 mg,",
    "0.62 at 800 mg), read from the administered central dose amount via",
    "podo(central). Doses enter central with rate = -2 so rxode2 applies",
    "dur(central).",
    sep = " "
  )
  reference <- paste(
    "McCarthy JS, Lotharius J, Ruckle T, Chalon S, Phillips MA, Elliott S,",
    "Sekuloski S, Griffin P, Ng CL, Fidock DA, Marquart L, Williams NS,",
    "Gobeau N, Bebrevska L, Rosario M, Marsh K, Mohrle JJ.",
    "Safety, tolerability, pharmacokinetics, and activity of the novel",
    "long-acting antimalarial DSM265: a two-part first-in-human phase",
    "1a/1b randomised study.",
    "Lancet Infect Dis. 2017;17(6):626-635.",
    "doi:10.1016/S1473-3099(17)30171-8.",
    sep = " "
  )
  vignette <- "McCarthy_2017_dsm265"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "DSM265",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "DSM265",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 44L,
    n_studies = 1L,
    age_range = "18-55 years",
    age_mean = "26.1 years (SD 6.8 years; Part 1 DSM265 n=55)",
    weight_mean = "78.7 kg (SD 11.1 kg; Part 1 DSM265 n=55)",
    height_mean = "177.9 cm (SD 6.4 cm; Part 1 DSM265 n=55)",
    bmi_mean = "24.8 kg/m^2 (SD 3.0 kg/m^2; Part 1 DSM265 n=55)",
    sex_female_pct = 0,
    race_ethnicity = c(White = 85, Asian = 11, Black_African = 4),
    disease_state = "healthy volunteers",
    dose_range = "25-800 mg single fasted oral dose (popPK analysis cohorts; 25-1200 mg in full Part 1 SAD)",
    regions = "Australia (Q-Pharm, Brisbane, QLD)",
    notes = paste(
      "Table 1 reports baseline demographics for all Part 1 DSM265",
      "participants (n=55, all male). The population plasma PK analysis",
      "(Results p. 631; Appendix Table S12 p. 28, Figure S2 p. 29) was",
      "performed on fasted single-dose cohorts from 25 mg to 800 mg (n=44);",
      "the 1200 mg cohort and the 250 mg fed crossover arm were excluded",
      "from the popPK fit.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters (Appendix Table S12, p. 28; fasted 25-800 mg)
    lvc <- log(7.68); label("Central volume of distribution (L)")                                          # Appendix Table S12 p. 28: V = 7.68 L (SE 2.74, RSE 35.7%)
    lcl <- log(0.24); label("Central clearance (L/h)")                                                     # Appendix Table S12 p. 28: CL = 0.24 L/h (SE 0.04, RSE 15.1%)
    ld1 <- log(1.84); label("Zero-order absorption duration for doses <= 250 mg (h)")                      # Appendix Table S12 p. 28: D1 (<=250 mg) = 1.84 h (SE 0.17, RSE 9.1%)
    cov_dosehigh_d1 <- log(3.51 / 1.84); label("Log ratio of D1 for doses >= 400 mg vs <= 250 mg (unitless)") # Appendix Table S12 p. 28: D1 (>=400 mg) = 3.51 h (SE 0.46, RSE 13.0%) vs 1.84 h
    lvp <- log(23.4); label("Peripheral volume of distribution (L)")                                       # Appendix Table S12 p. 28: V2 = 23.4 L (SE 6.49, RSE 27.7%)
    lq <- log(11.8); label("Inter-compartmental clearance (L/h)")                                          # Appendix Table S12 p. 28: CL2 = 11.8 L/h (SE 6.50, RSE 55.1%)

    # Relative bioavailability (F1 = 1 reference for <= 250 mg; estimated for 400, 600, 800 mg)
    lfcentral <- fixed(log(1)); label("Reference relative bioavailability for doses <= 250 mg (fraction)") # Appendix Table S12 p. 28: reference F1 = 1 for doses <= 250 mg
    cov_dose400_fcentral <- 0.87; label("Relative bioavailability at 400 mg vs <= 250 mg reference (fraction)") # Appendix Table S12 p. 28: F1 (400 mg) = 0.87 (SE 0.98, RSE 112.5%)
    cov_dose600_fcentral <- 0.75; label("Relative bioavailability at 600 mg vs <= 250 mg reference (fraction)") # Appendix Table S12 p. 28: F1 (600 mg) = 0.75 (SE 0.13, RSE 16.8%)
    cov_dose800_fcentral <- 0.62; label("Relative bioavailability at 800 mg vs <= 250 mg reference (fraction)") # Appendix Table S12 p. 28: F1 (800 mg) = 0.62 (SE 0.10, RSE 16.7%)

    # Inter-individual variability (Appendix Table S12, p. 28; NONMEM omega variances)
    etalvc ~ 0.4140       # Appendix Table S12 p. 28: ETA 'V (L)' = 0.4140 (SE 0.3510, RSE 84.8%)
    etalcl ~ 0.0447       # Appendix Table S12 p. 28: ETA 'CL (L/h)' = 0.0447 (SE 0.1480, RSE 331.1%)
    etalfcentral ~ 0.0410 # Appendix Table S12 p. 28: ETA 'F1' = 0.0410 (SE 0.0434, RSE 105.9%)
    etalvp ~ 0.1440       # Appendix Table S12 p. 28: ETA printed as 'V3 (L/h)' = 0.1440 (SE 0.0874, RSE 60.7%); peripheral volume V2 in 2-cmt model

    # Residual variability (Appendix Table S12, p. 28; NONMEM sigma variance 0.0296 -> SD = sqrt(0.0296))
    propSd <- sqrt(0.0296); label("Proportional residual error SD (fraction)") # Appendix Table S12 p. 28: sigma 'Proportional error (CV%)' = 0.0296 (SE 0.0041, RSE 13.7%), SD = 0.1720
  })

  model({
    # 1. Derived dose-level indicators from the administered central dose (mg)
    dose_amt <- podo(central)
    dose_ge400 <- 0
    if (dose_amt >= 400) {
      dose_ge400 <- 1
    }

    f_dose <- 1
    if (dose_amt >= 800) {
      f_dose <- cov_dose800_fcentral
    } else if (dose_amt >= 600) {
      f_dose <- cov_dose600_fcentral
    } else if (dose_amt >= 400) {
      f_dose <- cov_dose400_fcentral
    }

    # 2. Individual PK parameters (simple exponential independent random effects)
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl)
    vp <- exp(lvp + etalvp)
    q <- exp(lq)
    d1 <- exp(ld1 + cov_dosehigh_d1 * dose_ge400)
    fcentral <- exp(lfcentral + etalfcentral) * f_dose

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment ODE system (amounts in mg, time in h)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Zero-order absorption duration and relative bioavailability into central
    dur(central) <- d1
    f(central) <- fcentral

    # 6. Plasma concentration (ng/mL; mg/L * 1000 = ng/mL) and proportional error
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
