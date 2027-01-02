Felix_2025_enrofloxacin_chicken <- function() {
  description <- "Preclinical (chicken, broiler). Two-compartment population PK model of enrofloxacin in healthy male Cobb broiler chickens after a single 10 mg/kg intravenous or oral-gavage dose, with first-order oral absorption, oral bioavailability fixed at 87%, linear elimination, log-normal IIV on ka, CL, Q and V2 (ka, CL and V2 correlated; no IIV on V1) and a proportional residual error. All clearances and volumes are per kg body weight. The unbound concentration Cu = fu * Cc (fu = 0.78, 22% plasma protein binding) drives the paper's fAUC24/MIC probability-of-target-attainment simulations (Felix 2025)"
  reference <- "Felix LA, Egito BM, David DD, Zangeronimo MG, Wosiacki SR, Ferrante M. Pharmacokinetics, pharmacodynamic efficacy prediction indices, and Monte Carlo simulations of enrofloxacin for the treatment of colibacillosis in broiler chickens. Open Vet J. 2025;15(9):4454-4469. doi:10.5455/ovj.2025.v15.i9.52"
  vignette <- "Felix_2025_enrofloxacin_chicken"
  # Doses are mg enrofloxacin per kg body weight and volumes are mL/kg, so
  # central / vc is mg/mL; x 1000 gives ug/mL, the unit of the paper's data
  # (Supplemental Tables S1 and S2).
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "enrofloxacin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "enrofloxacin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "enrofloxacin", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "chicken (broiler, Cobb)",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "38-40 days",
    weight_range = "mean 2.27 kg (SD 0.95)",
    sex_female_pct = 0,
    disease_state = "Clinically healthy broiler chickens",
    dose_range = "10 mg/kg single dose, intravenous (n = 6) or oral gavage (n = 6), 5% enrofloxacin solution in physiological saline (Bayer, purity 98.7%)",
    regions = "Argentina (Universidad Nacional del Litoral, Santa Fe; data from the Kruse 2008 thesis)",
    sampling = "IV: 0.083, 0.25, 0.5, 1, 2, 4, 6, 8, 12, 24 and 36 h; oral: 0.25, 0.75, 1.5, 2, 3, 4, 6, 8, 12, 24 and 36 h (Supplemental Tables S1 and S2)",
    notes = "Raw concentration-time data re-analysed from Kruse (2008). Fitted in Monolix 2024R1 (SAEM); IV and oral data fitted jointly (model Enro_IVPO_004, Supplemental Table S3). No covariate analysis was performed. The Monte Carlo PTA simulations used 10,000 virtual birds per single oral dose of 10, 20, 30 or 50 mg/kg and fu = 0.78 (22% protein binding, Bugyei et al. 1999)."
  )

  ini({
    lka <- log(0.42); label("First-order absorption rate constant ka (1/h)") # Table 1, Ka = 0.42 /h
    lcl <- log(209.50); label("Clearance CL (mL/h/kg)") # Table 1, Cl = 209.50 ml/kg/h
    lvc <- log(785.50); label("Central volume of distribution V1 (mL/kg)") # Table 1, V1 = 785.50 ml/kg
    lq <- log(1647.54); label("Intercompartmental clearance Q (mL/h/kg)") # Table 1, Q = 1647.54 ml/kg/h
    lvp <- log(3234.73); label("Peripheral volume of distribution V2 (mL/kg)") # Table 1, V2 = 3234.73 ml/kg
    lfdepot <- fixed(log(0.87)); label("Oral bioavailability F (fraction)") # Table 1, F = 0.87 Fixed (from Kruse 2008)
    fu <- fixed(0.78); label("Fraction of enrofloxacin unbound in plasma (fraction)") # Methods 'Simulation and PTA analysis', 22% protein binding (Bugyei 1999) -> fu = 0.78

    # Table 1 Monolix omegas are SDs of the log-normal etas (printed x 100 as
    # '%'): ka 0.42, Cl 0.26, V2 0.62, Q 0.73. Covariances = corr * SD_i * SD_j
    # with Corr(ka_Cl) = -0.9, Corr(ka_V2) = -0.91, Corr(V2_Cl) = 0.96.
    etalka + etalcl + etalvp ~ c(
      0.1764,
      -0.09828, 0.0676,
      -0.236964, 0.154752, 0.3844
    )
    etalq ~ 0.5329 # Table 1, omega Q = 73 percent -> 0.73^2

    propSd <- 0.17; label("Proportional residual error (fraction)") # Table 1, b (proportional) = 0.17
  })
  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)

    # mg/kg / (mL/kg) = mg/mL; x 1000 for ug/mL
    Cc <- 1000 * central / vc
    # Unbound plasma concentration used for fAUC24/MIC (Supplemental File F1 'fCc')
    Cc_unbound <- fu * Cc
    Cc ~ prop(propSd)
  })
}
