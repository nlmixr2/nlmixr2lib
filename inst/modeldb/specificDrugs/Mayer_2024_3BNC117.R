Mayer_2024_3BNC117 <- function() {
  description <- "Two-compartment population PK model for the HIV-1 broadly neutralizing IgG1 monoclonal antibody 3BNC117 (CD4 binding site epitope) in healthy adults without HIV after IV administration; covariate-free base model with log-normal IIV and combined additive + proportional residual error (Mayer 2024)."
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
    central = list(analyte = "3BNC117", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "3BNC117", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 40L,
    n_studies = 2L,
    age_median = "44 (30-52) years (median (IQR))",
    weight_median = "81 (67-89) kg (median (IQR))",
    sex_female_pct = 20,
    disease_state = "Healthy adults without HIV enrolled in phase 1 HIV-prevention bnAb trials",
    dose_range = "Single or repeat IV doses in the source trials (single mAb and combination with 10-1074); individual dose levels are not tabulated in Mayer 2024",
    regions = "USA",
    notes = "Trials: MCA-0835 (NCT02018510), YCO-0899 (NCT02824536). 40 IV and 0 SC participants (Table 1). Creatinine clearance 110 (95-133) mL/min (median (IQR)). Demographics from Mayer 2024 Supplemental Table S3; trial design from Table 1. Only participants without HIV were included."
  )

  ini({
    # Population (typical) values from the trial-pooled, covariate-unadjusted base
    # model fitted in Monolix 2021R2 (SAEM).
    lcl <- log(0.688); label("Clearance from the central compartment (L/day)") # Mayer 2024 Supplemental Table S4, 3BNC117, CL (L/day) = 0.688
    lvc <- log(4.263); label("Volume of the central compartment (L)") # Mayer 2024 Supplemental Table S4, 3BNC117, Vc (L) = 4.263
    lq <- log(2.279); label("Intercompartmental clearance (L/day)") # Mayer 2024 Supplemental Table S4, 3BNC117, Q (L/day) = 2.279
    lvp <- log(9.561); label("Volume of the peripheral compartment (L)") # Mayer 2024 Supplemental Table S4, 3BNC117, Vp (L) = 9.561

    # IIV: Table S4 reports omega as the SD of the log-normal random effect;
    # variances below are omega^2. Diagonal (no correlations). No IIV on ka or F
    # (Methods section 2.4).
    etalcl ~ 0.174724 # Mayer 2024 Supplemental Table S4, 3BNC117, omega CL = 0.418 (SD)
    etalvc ~ 0.155236 # Mayer 2024 Supplemental Table S4, 3BNC117, omega Vc = 0.394 (SD)
    etalq ~ 0.212521 # Mayer 2024 Supplemental Table S4, 3BNC117, omega Q = 0.461 (SD)
    etalvp ~ 0.065536 # Mayer 2024 Supplemental Table S4, 3BNC117, omega Vp = 0.256 (SD)

    addSd <- 0.109; label("Additive residual error (ug/mL)") # Mayer 2024 Supplemental Table S4, 3BNC117, sigma (constant) = 0.109
    propSd <- 0.219; label("Proportional residual error (fraction)") # Mayer 2024 Supplemental Table S4, 3BNC117, sigma (proportional) = 0.219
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
