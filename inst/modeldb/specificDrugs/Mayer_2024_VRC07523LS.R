Mayer_2024_VRC07523LS <- function() {
  description <- "Two-compartment population PK model for the HIV-1 broadly neutralizing IgG1 monoclonal antibody VRC07-523LS (CD4 binding site epitope) in healthy adults without HIV after IV or SC administration (first-order SC absorption); covariate-free base model with log-normal IIV and combined additive + proportional residual error (Mayer 2024)."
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
    depot = list(analyte = "VRC07-523LS", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "VRC07-523LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "VRC07-523LS", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 171L,
    n_studies = 4L,
    age_median = "27 (24-35) years (median (IQR))",
    weight_median = "73 (63-85) kg (median (IQR))",
    sex_female_pct = 58,
    disease_state = "Healthy adults without HIV enrolled in phase 1 HIV-prevention bnAb trials",
    dose_range = "Single or repeat IV or SC doses in the source trials (single mAb and combination regimens); individual dose levels are not tabulated in Mayer 2024",
    regions = "USA, Switzerland",
    notes = "Trials: VRC605 (NCT03015181), HVTN 127/HPTN 087 (NCT03387150), HVTN 130/HPTN 089 (NCT03928821), HVTN 136/HPTN 092 (NCT04212091). 112 IV and 59 SC participants (Table 1). Creatinine clearance 122 (107-139) mL/min (median (IQR)). Demographics from Mayer 2024 Supplemental Table S3; trial design from Table 1. Only participants without HIV were included."
  )

  ini({
    # Population (typical) values from the trial-pooled, covariate-unadjusted base
    # model fitted in Monolix 2021R2 (SAEM).
    lka <- log(0.282); label("Absorption rate constant after SC administration (1/day)") # Mayer 2024 Supplemental Table S4, VRC07-523LS, Ka (1/day) = 0.282
    lcl <- log(0.115); label("Clearance from the central compartment (L/day)") # Mayer 2024 Supplemental Table S4, VRC07-523LS, CL (L/day) = 0.115
    lvc <- log(2.996); label("Volume of the central compartment (L)") # Mayer 2024 Supplemental Table S4, VRC07-523LS, Vc (L) = 2.996
    lq <- log(0.405); label("Intercompartmental clearance (L/day)") # Mayer 2024 Supplemental Table S4, VRC07-523LS, Q (L/day) = 0.405
    lvp <- log(3.894); label("Volume of the peripheral compartment (L)") # Mayer 2024 Supplemental Table S4, VRC07-523LS, Vp (L) = 3.894
    lfdepot <- log(0.486); label("Bioavailability after SC administration (fraction)") # Mayer 2024 Supplemental Table S4, VRC07-523LS, F = 0.486

    # IIV: Table S4 reports omega as the SD of the log-normal random effect;
    # variances below are omega^2. Diagonal (no correlations). No IIV on ka or F
    # (Methods section 2.4).
    etalcl ~ 0.091204 # Mayer 2024 Supplemental Table S4, VRC07-523LS, omega CL = 0.302 (SD)
    etalvc ~ 0.247009 # Mayer 2024 Supplemental Table S4, VRC07-523LS, omega Vc = 0.497 (SD)
    etalq ~ 0.3721 # Mayer 2024 Supplemental Table S4, VRC07-523LS, omega Q = 0.61 (SD)
    etalvp ~ 0.148225 # Mayer 2024 Supplemental Table S4, VRC07-523LS, omega Vp = 0.385 (SD)

    addSd <- 0.135; label("Additive residual error (ug/mL)") # Mayer 2024 Supplemental Table S4, VRC07-523LS, sigma (constant) = 0.135
    propSd <- 0.174; label("Proportional residual error (fraction)") # Mayer 2024 Supplemental Table S4, VRC07-523LS, sigma (proportional) = 0.174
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
