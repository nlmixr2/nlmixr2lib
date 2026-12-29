Mayer_2024_PGT121414LS <- function() {
  description <- "Two-compartment population PK model for the HIV-1 broadly neutralizing IgG1 monoclonal antibody PGT121.414.LS (V3 glycan epitope) in healthy adults without HIV after IV or SC administration (first-order SC absorption); covariate-free base model with log-normal IIV and combined additive + proportional residual error (Mayer 2024)."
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
    depot = list(analyte = "PGT121.414.LS", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "PGT121.414.LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PGT121.414.LS", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 33L,
    n_studies = 1L,
    age_median = "31 (26-38) years (median (IQR))",
    weight_median = "76 (67-89) kg (median (IQR))",
    sex_female_pct = 58,
    disease_state = "Healthy adults without HIV enrolled in phase 1 HIV-prevention bnAb trials",
    dose_range = "Single or repeat IV or SC doses in the source trials (single mAb and combination regimens); individual dose levels are not tabulated in Mayer 2024",
    regions = "USA",
    notes = "Trials: HVTN 136/HPTN 092 (NCT04212091). 20 IV and 13 SC participants (Table 1). Creatinine clearance 128 (107-144) mL/min (median (IQR)). Demographics from Mayer 2024 Supplemental Table S3; trial design from Table 1. Only participants without HIV were included."
  )

  ini({
    # Population (typical) values from the trial-pooled, covariate-unadjusted base
    # model fitted in Monolix 2021R2 (SAEM).
    lka <- log(0.277); label("Absorption rate constant after SC administration (1/day)") # Mayer 2024 Supplemental Table S4, PGT121.414.LS, Ka (1/day) = 0.277
    lcl <- log(0.062); label("Clearance from the central compartment (L/day)") # Mayer 2024 Supplemental Table S4, PGT121.414.LS, CL (L/day) = 0.062
    lvc <- log(2.942); label("Volume of the central compartment (L)") # Mayer 2024 Supplemental Table S4, PGT121.414.LS, Vc (L) = 2.942
    lq <- log(0.541); label("Intercompartmental clearance (L/day)") # Mayer 2024 Supplemental Table S4, PGT121.414.LS, Q (L/day) = 0.541
    lvp <- log(3.023); label("Volume of the peripheral compartment (L)") # Mayer 2024 Supplemental Table S4, PGT121.414.LS, Vp (L) = 3.023
    lfdepot <- log(0.783); label("Bioavailability after SC administration (fraction)") # Mayer 2024 Supplemental Table S4, PGT121.414.LS, F = 0.783

    # IIV: Table S4 reports omega as the SD of the log-normal random effect;
    # variances below are omega^2. Diagonal (no correlations). No IIV on ka or F
    # (Methods section 2.4).
    etalcl ~ 0.085849 # Mayer 2024 Supplemental Table S4, PGT121.414.LS, omega CL = 0.293 (SD)
    etalvc ~ 0.259081 # Mayer 2024 Supplemental Table S4, PGT121.414.LS, omega Vc = 0.509 (SD)
    etalq ~ 0.206116 # Mayer 2024 Supplemental Table S4, PGT121.414.LS, omega Q = 0.454 (SD)
    etalvp ~ 0.092416 # Mayer 2024 Supplemental Table S4, PGT121.414.LS, omega Vp = 0.304 (SD)

    addSd <- 1.104; label("Additive residual error (ug/mL)") # Mayer 2024 Supplemental Table S4, PGT121.414.LS, sigma (constant) = 1.104
    propSd <- 0.076; label("Proportional residual error (fraction)") # Mayer 2024 Supplemental Table S4, PGT121.414.LS, sigma (proportional) = 0.076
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
