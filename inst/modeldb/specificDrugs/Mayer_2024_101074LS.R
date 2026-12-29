Mayer_2024_101074LS <- function() {
  description <- "Two-compartment population PK model for the HIV-1 broadly neutralizing IgG1 monoclonal antibody 10-1074-LS (V3 glycan epitope) in healthy adults without HIV after IV or SC administration (first-order SC absorption); covariate-free base model with log-normal IIV and combined additive + proportional residual error (Mayer 2024)."
  reference <- paste(
    "Mayer BT, Zhang L, deCamp AC, Yu C, Sato A, Angier H, et al.",
    "Impact of LS Mutation on Pharmacokinetics of Preventive HIV",
    "Broadly Neutralizing Monoclonal Antibodies: A Cross-Protocol Analysis of",
    "16 Clinical Trials in People without HIV. Pharmaceutics.",
    "2024;16(5):594. doi:10.3390/pharmaceutics16050594.",
    sep = " "
  )
  vignette <- "Mayer_2024_hiv_bnab_ls"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "10-1074-LS", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "10-1074-LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "10-1074-LS", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 56L,
    n_studies = 1L,
    age_median = "49 (35-55) years (median (IQR))",
    weight_median = "83 (71-95) kg (median (IQR))",
    sex_female_pct = 34,
    disease_state = "Healthy adults without HIV enrolled in phase 1 HIV-prevention bnAb trials",
    dose_range = "Single or repeat IV or SC doses in the source trials (single mAb and combination with 3BNC117-LS); individual dose levels are not tabulated in Mayer 2024",
    regions = "USA",
    notes = "Trials: YCO-0971 (NCT03554408). 14 IV and 42 SC participants (Table 1). Creatinine clearance 102 (88-127) mL/min (median (IQR)). Demographics from Mayer 2024 Supplemental Table S3; trial design from Table 1. Only participants without HIV were included."
  )

  ini({
    # Population (typical) values from the trial-pooled, covariate-unadjusted base
    # model fitted in Monolix 2021R2 (SAEM).
    lka <- log(0.294); label("Absorption rate constant after SC administration (1/day)") # Mayer 2024 Supplemental Table S4, 10-1074-LS, Ka (1/day) = 0.294
    lcl <- log(0.026); label("Clearance from the central compartment (L/day)") # Mayer 2024 Supplemental Table S4, 10-1074-LS, CL (L/day) = 0.026
    lvc <- log(1.562); label("Volume of the central compartment (L)") # Mayer 2024 Supplemental Table S4, 10-1074-LS, Vc (L) = 1.562
    lq <- log(0.203); label("Intercompartmental clearance (L/day)") # Mayer 2024 Supplemental Table S4, 10-1074-LS, Q (L/day) = 0.203
    lvp <- log(1.334); label("Volume of the peripheral compartment (L)") # Mayer 2024 Supplemental Table S4, 10-1074-LS, Vp (L) = 1.334
    lfdepot <- log(0.593); label("Bioavailability after SC administration (fraction)") # Mayer 2024 Supplemental Table S4, 10-1074-LS, F = 0.593

    # IIV: Table S4 reports omega as the SD of the log-normal random effect;
    # variances below are omega^2. Diagonal (no correlations). No IIV on ka or F
    # (Methods section 2.4).
    etalcl ~ 0.116281 # Mayer 2024 Supplemental Table S4, 10-1074-LS, omega CL = 0.341 (SD)
    etalvc ~ 0.173889 # Mayer 2024 Supplemental Table S4, 10-1074-LS, omega Vc = 0.417 (SD)
    etalq ~ 0.793881 # Mayer 2024 Supplemental Table S4, 10-1074-LS, omega Q = 0.891 (SD)
    etalvp ~ 0.103684 # Mayer 2024 Supplemental Table S4, 10-1074-LS, omega Vp = 0.322 (SD)

    addSd <- 0.342; label("Additive residual error (ug/mL)") # Mayer 2024 Supplemental Table S4, 10-1074-LS, sigma (constant) = 0.342
    propSd <- 0.195; label("Proportional residual error (fraction)") # Mayer 2024 Supplemental Table S4, 10-1074-LS, sigma (proportional) = 0.195
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)

    # Dose in mg, volume in L: mg/L = ug/mL (serum).
    Cc <- central / vc
    # Methods section 2.4: residual variance is the sum of a constant and a
    # proportional term (variance-additive combined error, nlmixr2 combined2).
    Cc ~ add(addSd) + prop(propSd)
  })
}
