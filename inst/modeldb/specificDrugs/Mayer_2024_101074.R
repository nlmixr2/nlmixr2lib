Mayer_2024_101074 <- function() {
  description <- "Two-compartment population PK model for the HIV-1 broadly neutralizing IgG1 monoclonal antibody 10-1074 (V3 glycan epitope) in healthy adults without HIV after IV administration; covariate-free base model with log-normal IIV and combined additive + proportional residual error (Mayer 2024)."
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
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "10-1074", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "10-1074", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 37L,
    n_studies = 2L,
    age_median = "41 (30-52) years (median (IQR))",
    weight_median = "82 (68-88) kg (median (IQR))",
    sex_female_pct = 22,
    disease_state = "Healthy adults without HIV enrolled in phase 1 HIV-prevention bnAb trials",
    dose_range = "Single or repeat IV doses in the source trials (single mAb and combination with 3BNC117); individual dose levels are not tabulated in Mayer 2024",
    regions = "USA",
    notes = "Trials: MCA-0885 (NCT02511990), YCO-0899 (NCT02824536). Table 1 lists 32 IV participants (14 + 18) while Table S3 gives N = 37; IV only. Creatinine clearance 108 (98-126) mL/min (median (IQR)). Demographics from Mayer 2024 Supplemental Table S3; trial design from Table 1. Only participants without HIV were included."
  )

  ini({
    # Population (typical) values from the trial-pooled, covariate-unadjusted base
    # model fitted in Monolix 2021R2 (SAEM).
    lcl <- log(0.165); label("Clearance from the central compartment (L/day)") # Mayer 2024 Supplemental Table S4, 10-1074, CL (L/day) = 0.165
    lvc <- log(2.576); label("Volume of the central compartment (L)") # Mayer 2024 Supplemental Table S4, 10-1074, Vc (L) = 2.576
    lq <- log(0.426); label("Intercompartmental clearance (L/day)") # Mayer 2024 Supplemental Table S4, 10-1074, Q (L/day) = 0.426
    lvp <- log(2.34); label("Volume of the peripheral compartment (L)") # Mayer 2024 Supplemental Table S4, 10-1074, Vp (L) = 2.34

    # IIV: Table S4 reports omega as the SD of the log-normal random effect;
    # variances below are omega^2. Diagonal (no correlations). No IIV on ka or F
    # (Methods section 2.4).
    etalcl ~ 0.226576 # Mayer 2024 Supplemental Table S4, 10-1074, omega CL = 0.476 (SD)
    etalvc ~ 0.286225 # Mayer 2024 Supplemental Table S4, 10-1074, omega Vc = 0.535 (SD)
    etalq ~ 0.219024 # Mayer 2024 Supplemental Table S4, 10-1074, omega Q = 0.468 (SD)
    etalvp ~ 0.131044 # Mayer 2024 Supplemental Table S4, 10-1074, omega Vp = 0.362 (SD)

    addSd <- 0.064; label("Additive residual error (ug/mL)") # Mayer 2024 Supplemental Table S4, 10-1074, sigma (constant) = 0.064
    propSd <- 0.199; label("Proportional residual error (fraction)") # Mayer 2024 Supplemental Table S4, 10-1074, sigma (proportional) = 0.199
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L: mg/L = ug/mL (serum).
    Cc <- central / vc
    # Methods section 2.4: residual variance is the sum of a constant and a
    # proportional term (variance-additive combined error, nlmixr2 combined2).
    Cc ~ add(addSd) + prop(propSd)
  })
}
