Mayer_2024_PGDM1400 <- function() {
  description <- "Two-compartment population PK model for the HIV-1 broadly neutralizing IgG1 monoclonal antibody PGDM1400 (V1V2 glycan epitope) in healthy adults without HIV after IV administration; covariate-free base model with log-normal IIV and combined additive + proportional residual error (Mayer 2024)."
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
    central = list(analyte = "PGDM1400", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PGDM1400", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 33L,
    n_studies = 2L,
    age_median = "26 (23-32) years (median (IQR))",
    weight_median = "71 (61-84) kg (median (IQR))",
    sex_female_pct = 48,
    disease_state = "Healthy adults without HIV enrolled in phase 1 HIV-prevention bnAb trials",
    dose_range = "Single or repeat IV doses in the source trials (single mAb and combination regimens); individual dose levels are not tabulated in Mayer 2024",
    regions = "USA",
    notes = "Trials: IAVI T002 (NCT03205917), HVTN 130/HPTN 089 (NCT03928821). Table 1 lists 36 IV participants across its three rows (IAVI T002 single and combination arms, HVTN 130) while Table S3 gives N = 33; IV only. Creatinine clearance 120 (101-147) mL/min (median (IQR)). Demographics from Mayer 2024 Supplemental Table S3; trial design from Table 1. Only participants without HIV were included."
  )

  ini({
    # Population (typical) values from the trial-pooled, covariate-unadjusted base
    # model fitted in Monolix 2021R2 (SAEM).
    lcl <- log(0.207); label("Clearance from the central compartment (L/day)") # Mayer 2024 Supplemental Table S4, PGDM1400, CL (L/day) = 0.207
    lvc <- log(3.247); label("Volume of the central compartment (L)") # Mayer 2024 Supplemental Table S4, PGDM1400, Vc (L) = 3.247
    lq <- log(0.212); label("Intercompartmental clearance (L/day)") # Mayer 2024 Supplemental Table S4, PGDM1400, Q (L/day) = 0.212
    lvp <- log(1.849); label("Volume of the peripheral compartment (L)") # Mayer 2024 Supplemental Table S4, PGDM1400, Vp (L) = 1.849

    # IIV: Table S4 reports omega as the SD of the log-normal random effect;
    # variances below are omega^2. Diagonal (no correlations). No IIV on ka or F
    # (Methods section 2.4).
    etalcl ~ 0.034596 # Mayer 2024 Supplemental Table S4, PGDM1400, omega CL = 0.186 (SD)
    etalvc ~ 0.142129 # Mayer 2024 Supplemental Table S4, PGDM1400, omega Vc = 0.377 (SD)
    etalq ~ 0.659344 # Mayer 2024 Supplemental Table S4, PGDM1400, omega Q = 0.812 (SD)
    etalvp ~ 0.078961 # Mayer 2024 Supplemental Table S4, PGDM1400, omega Vp = 0.281 (SD)

    addSd <- 0.129; label("Additive residual error (ug/mL)") # Mayer 2024 Supplemental Table S4, PGDM1400, sigma (constant) = 0.129
    propSd <- 0.117; label("Proportional residual error (fraction)") # Mayer 2024 Supplemental Table S4, PGDM1400, sigma (proportional) = 0.117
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
