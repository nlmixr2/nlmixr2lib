Mayer_2024_VRC01 <- function() {
  description <- "Two-compartment population PK model for the HIV-1 broadly neutralizing IgG1 monoclonal antibody VRC01 (CD4 binding site epitope) in healthy adults without HIV after IV or SC administration (first-order SC absorption); covariate-free base model with log-normal IIV and combined additive + proportional residual error (Mayer 2024)."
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
    depot = list(analyte = "VRC01", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "VRC01", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "VRC01", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 169L,
    n_studies = 3L,
    age_median = "28 (24-34) years (median (IQR))",
    weight_median = "73 (63-86) kg (median (IQR))",
    sex_female_pct = 48,
    disease_state = "Healthy adults without HIV enrolled in phase 1 HIV-prevention bnAb trials",
    dose_range = "Single or repeat IV or SC doses in the source trials (single mAb); individual dose levels are not tabulated in Mayer 2024",
    regions = "USA, South Africa",
    notes = "Trials: VRC602 (NCT01993706), HVTN 104 (NCT02165267), HVTN 116 (NCT02797171). 144 IV and 25 SC participants (Table 1). Creatinine clearance 127 (110-147) mL/min (median (IQR)). Demographics from Mayer 2024 Supplemental Table S3; trial design from Table 1. Only participants without HIV were included."
  )

  ini({
    # Population (typical) values from the trial-pooled, covariate-unadjusted base
    # model fitted in Monolix 2021R2 (SAEM).
    lka <- log(0.199); label("Absorption rate constant after SC administration (1/day)") # Mayer 2024 Supplemental Table S4, VRC01, Ka (1/day) = 0.199
    lcl <- log(0.345); label("Clearance from the central compartment (L/day)") # Mayer 2024 Supplemental Table S4, VRC01, CL (L/day) = 0.345
    lvc <- log(1.999); label("Volume of the central compartment (L)") # Mayer 2024 Supplemental Table S4, VRC01, Vc (L) = 1.999
    lq <- log(0.835); label("Intercompartmental clearance (L/day)") # Mayer 2024 Supplemental Table S4, VRC01, Q (L/day) = 0.835
    lvp <- log(4.12); label("Volume of the peripheral compartment (L)") # Mayer 2024 Supplemental Table S4, VRC01, Vp (L) = 4.12
    lfdepot <- log(0.669); label("Bioavailability after SC administration (fraction)") # Mayer 2024 Supplemental Table S4, VRC01, F = 0.669

    # IIV: Table S4 reports omega as the SD of the log-normal random effect;
    # variances below are omega^2. Diagonal (no correlations). No IIV on ka or F
    # (Methods section 2.4).
    etalcl ~ 0.116281 # Mayer 2024 Supplemental Table S4, VRC01, omega CL = 0.341 (SD)
    etalvc ~ 0.084681 # Mayer 2024 Supplemental Table S4, VRC01, omega Vc = 0.291 (SD)
    etalq ~ 0.090601 # Mayer 2024 Supplemental Table S4, VRC01, omega Q = 0.301 (SD)
    etalvp ~ 0.139129 # Mayer 2024 Supplemental Table S4, VRC01, omega Vp = 0.373 (SD)

    addSd <- 0.472; label("Additive residual error (ug/mL)") # Mayer 2024 Supplemental Table S4, VRC01, sigma (constant) = 0.472
    propSd <- 0.218; label("Proportional residual error (fraction)") # Mayer 2024 Supplemental Table S4, VRC01, sigma (proportional) = 0.218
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
