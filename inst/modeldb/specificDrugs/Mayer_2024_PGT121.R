Mayer_2024_PGT121 <- function() {
  description <- "Two-compartment population PK model for the HIV-1 broadly neutralizing IgG1 monoclonal antibody PGT121 (V3 glycan epitope) in healthy adults without HIV after IV or SC administration (first-order SC absorption); covariate-free base model with log-normal IIV and combined additive + proportional residual error (Mayer 2024)."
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
    depot = list(analyte = "PGT121", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "PGT121", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PGT121", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 40L,
    n_studies = 3L,
    age_median = "25 (23-28) years (median (IQR))",
    weight_median = "71 (64-83) kg (median (IQR))",
    sex_female_pct = 60,
    disease_state = "Healthy adults without HIV enrolled in phase 1 HIV-prevention bnAb trials",
    dose_range = "Single or repeat IV or SC doses in the source trials (single mAb and combination regimens); individual dose levels are not tabulated in Mayer 2024",
    regions = "USA",
    notes = "Trials: IAVI T001 (NCT02960581), IAVI T002 (NCT03205917), HVTN 130/HPTN 089 (NCT03928821). Table 1 lists 39 IV and 4 SC participants across the three trials while Table S3 gives N = 40. Creatinine clearance 124 (115-147) mL/min (median (IQR)). Demographics from Mayer 2024 Supplemental Table S3; trial design from Table 1. Only participants without HIV were included."
  )

  ini({
    # Population (typical) values from the trial-pooled, covariate-unadjusted base
    # model fitted in Monolix 2021R2 (SAEM).
    lka <- log(0.384); label("Absorption rate constant after SC administration (1/day)") # Mayer 2024 Supplemental Table S4, PGT121, Ka (1/day) = 0.384
    lcl <- log(0.305); label("Clearance from the central compartment (L/day)") # Mayer 2024 Supplemental Table S4, PGT121, CL (L/day) = 0.305
    lvc <- log(3.998); label("Volume of the central compartment (L)") # Mayer 2024 Supplemental Table S4, PGT121, Vc (L) = 3.998
    lq <- log(0.735); label("Intercompartmental clearance (L/day)") # Mayer 2024 Supplemental Table S4, PGT121, Q (L/day) = 0.735
    lvp <- log(5.039); label("Volume of the peripheral compartment (L)") # Mayer 2024 Supplemental Table S4, PGT121, Vp (L) = 5.039
    lfdepot <- log(0.387); label("Bioavailability after SC administration (fraction)") # Mayer 2024 Supplemental Table S4, PGT121, F = 0.387

    # IIV: Table S4 reports omega as the SD of the log-normal random effect;
    # variances below are omega^2. Diagonal (no correlations). No IIV on ka or F
    # (Methods section 2.4).
    etalcl ~ 0.060516 # Mayer 2024 Supplemental Table S4, PGT121, omega CL = 0.246 (SD)
    etalvc ~ 0.088209 # Mayer 2024 Supplemental Table S4, PGT121, omega Vc = 0.297 (SD)
    etalq ~ 0.351649 # Mayer 2024 Supplemental Table S4, PGT121, omega Q = 0.593 (SD)
    etalvp ~ 0.053824 # Mayer 2024 Supplemental Table S4, PGT121, omega Vp = 0.232 (SD)

    addSd <- 0.222; label("Additive residual error (ug/mL)") # Mayer 2024 Supplemental Table S4, PGT121, sigma (constant) = 0.222
    propSd <- 0.096; label("Proportional residual error (fraction)") # Mayer 2024 Supplemental Table S4, PGT121, sigma (proportional) = 0.096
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
