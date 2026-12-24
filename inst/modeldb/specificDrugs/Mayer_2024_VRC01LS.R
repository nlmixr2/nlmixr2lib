Mayer_2024_VRC01LS <- function() {
  description <- "Two-compartment population PK model for the HIV-1 broadly neutralizing IgG1 monoclonal antibody VRC01LS (CD4 binding site epitope) in healthy adults without HIV after IV or SC administration (first-order SC absorption); covariate-free base model with log-normal IIV and proportional residual error (Mayer 2024)."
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
    depot = list(analyte = "VRC01LS", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "VRC01LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "VRC01LS", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 56L,
    n_studies = 2L,
    age_median = "30 (26-36) years (median (IQR))",
    weight_median = "71 (65-88) kg (median (IQR))",
    sex_female_pct = 50,
    disease_state = "Healthy adults without HIV enrolled in phase 1 HIV-prevention bnAb trials",
    dose_range = "Single or repeat IV or SC doses in the source trials (single mAb); individual dose levels are not tabulated in Mayer 2024",
    regions = "USA, South Africa",
    notes = "Trials: VRC606 (NCT02599896), HVTN 116 (NCT02797171). 38 IV and 18 SC participants (Table 1). Creatinine clearance 125 (108-149) mL/min (median (IQR)). Demographics from Mayer 2024 Supplemental Table S3; trial design from Table 1. Only participants without HIV were included."
  )

  ini({
    # Population (typical) values from the trial-pooled, covariate-unadjusted base
    # model fitted in Monolix 2021R2 (SAEM).
    lka <- log(0.232); label("Absorption rate constant after SC administration (1/day)") # Mayer 2024 Supplemental Table S4, VRC01LS, Ka (1/day) = 0.232
    lcl <- log(0.036); label("Clearance from the central compartment (L/day)") # Mayer 2024 Supplemental Table S4, VRC01LS, CL (L/day) = 0.036
    lvc <- log(1.072); label("Volume of the central compartment (L)") # Mayer 2024 Supplemental Table S4, VRC01LS, Vc (L) = 1.072
    lq <- log(1.131); label("Intercompartmental clearance (L/day)") # Mayer 2024 Supplemental Table S4, VRC01LS, Q (L/day) = 1.131
    lvp <- log(1.975); label("Volume of the peripheral compartment (L)") # Mayer 2024 Supplemental Table S4, VRC01LS, Vp (L) = 1.975
    lfdepot <- log(0.6); label("Bioavailability after SC administration (fraction)") # Mayer 2024 Supplemental Table S4, VRC01LS, F = 0.6

    # IIV: Table S4 reports omega as the SD of the log-normal random effect;
    # variances below are omega^2. Diagonal (no correlations). No IIV on ka or F
    # (Methods section 2.4).
    etalcl ~ 0.106929 # Mayer 2024 Supplemental Table S4, VRC01LS, omega CL = 0.327 (SD)
    etalvc ~ 0.485809 # Mayer 2024 Supplemental Table S4, VRC01LS, omega Vc = 0.697 (SD)
    etalq ~ 1.713481 # Mayer 2024 Supplemental Table S4, VRC01LS, omega Q = 1.309 (SD)
    etalvp ~ 0.188356 # Mayer 2024 Supplemental Table S4, VRC01LS, omega Vp = 0.434 (SD)

    propSd <- 0.26; label("Proportional residual error (fraction)") # Mayer 2024 Supplemental Table S4, VRC01LS, sigma (proportional) = 0.26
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
    Cc ~ prop(propSd)
  })
}
