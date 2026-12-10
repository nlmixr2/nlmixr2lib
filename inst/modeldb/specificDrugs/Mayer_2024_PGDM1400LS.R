Mayer_2024_PGDM1400LS <- function() {
  description <- "Two-compartment population PK model for the HIV-1 broadly neutralizing IgG1 monoclonal antibody PGDM1400LS (V1V2 glycan epitope) in healthy adults without HIV after IV or SC administration (first-order SC absorption); covariate-free base model with log-normal IIV and combined additive + proportional residual error (Mayer 2024)."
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
    depot = list(analyte = "PGDM1400LS", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "PGDM1400LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PGDM1400LS", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    age_median = "27 (26-34) years (median (IQR))",
    weight_median = "72 (65-76) kg (median (IQR))",
    sex_female_pct = 67,
    disease_state = "Healthy adults without HIV enrolled in phase 1 HIV-prevention bnAb trials",
    dose_range = "Single or repeat IV or SC doses in the source trials (single mAb); individual dose levels are not tabulated in Mayer 2024",
    regions = "USA, Kenya, South Africa, Zimbabwe",
    notes = "Trials: HVTN 140/HPTN 101 Part A (NCT05184452). 9 IV and 6 SC participants (Table 1). Creatinine clearance 116 (102-139) mL/min (median (IQR)). Demographics from Mayer 2024 Supplemental Table S3; trial design from Table 1. Only participants without HIV were included."
  )

  ini({
    # Population (typical) values from the trial-pooled, covariate-unadjusted base
    # model fitted in Monolix 2021R2 (SAEM).
    lka <- log(0.484); label("Absorption rate constant after SC administration (1/day)") # Mayer 2024 Supplemental Table S4, PGDM1400LS, Ka (1/day) = 0.484
    lcl <- log(0.051); label("Clearance from the central compartment (L/day)") # Mayer 2024 Supplemental Table S4, PGDM1400LS, CL (L/day) = 0.051
    lvc <- log(3.59); label("Volume of the central compartment (L)") # Mayer 2024 Supplemental Table S4, PGDM1400LS, Vc (L) = 3.59
    lq <- log(0.032); label("Intercompartmental clearance (L/day)") # Mayer 2024 Supplemental Table S4, PGDM1400LS, Q (L/day) = 0.032
    lvp <- log(0.387); label("Volume of the peripheral compartment (L)") # Mayer 2024 Supplemental Table S4, PGDM1400LS, Vp (L) = 0.387
    lfdepot <- log(0.648); label("Bioavailability after SC administration (fraction)") # Mayer 2024 Supplemental Table S4, PGDM1400LS, F = 0.648

    # IIV: Table S4 reports omega as the SD of the log-normal random effect;
    # variances below are omega^2. Diagonal (no correlations). No IIV on ka or F
    # (Methods section 2.4).
    etalcl ~ 0.034596 # Mayer 2024 Supplemental Table S4, PGDM1400LS, omega CL = 0.186 (SD)
    etalvc ~ 0.082944 # Mayer 2024 Supplemental Table S4, PGDM1400LS, omega Vc = 0.288 (SD)
    # No IIV on Q or Vp for PGDM1400LS (Methods section 2.4: limited data).

    addSd <- 5.862; label("Additive residual error (ug/mL)") # Mayer 2024 Supplemental Table S4, PGDM1400LS, sigma (constant) = 5.862
    propSd <- 0.083; label("Proportional residual error (fraction)") # Mayer 2024 Supplemental Table S4, PGDM1400LS, sigma (proportional) = 0.083
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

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
