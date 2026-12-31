Mahomed_2026_PGDM1400LS <- function() {
  description <- "Two-compartment population PK model with first-order subcutaneous absorption for the V2-apex broadly neutralizing anti-HIV-1 monoclonal antibody PGDM1400LS in healthy adults without HIV-1, given alone (HVTN 140/HPTN 101 part A) or sequentially with VRC07-523LS and PGT121.414.LS (part B); single administration lowers clearance, inter-compartmental clearance and peripheral volume relative to the triple combination (Mahomed 2026)."
  reference <- paste(
    "Mahomed S, Paez CA, Huang Y, Seaton KE, Yu C, Gillespie K, Miner MD,",
    "Karuna ST, Gamble T, Heptinstall J, et al.; HVTN 140/HPTN 101 study team.",
    "Safety, pharmacokinetics, and neutralisation activity of PGDM1400LS,",
    "VRC07-523LS, and PGT121.414.LS infused intravenously or subcutaneously",
    "(HVTN 140/HPTN 101 part B): a phase 1, randomised trial.",
    "Lancet HIV. 2026;13(7):e452-e464. doi:10.1016/S2352-3018(25)00356-X"
  )
  vignette <- "Mahomed_2026_HIV_bnAb_combination"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "PGDM1400LS", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "PGDM1400LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PGDM1400LS", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    CONMED_PGT121414LS_VRC07523LS = list(
      description = "PGDM1400LS administered as part of the triple combination with VRC07-523LS and PGT121.414.LS (1) versus PGDM1400LS alone (0)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (triple combination; the typical values are those of co-administered PGDM1400LS)",
      notes = paste(
        "Time-fixed per subject. Part A participants (groups T1-T5, n = 15) received a",
        "single PGDM1400LS administration alone (CONMED = 0); part B participants",
        "(groups T6-T10, n = 80) received PGDM1400LS, VRC07-523LS and PGT121.414.LS",
        "sequentially at months 0 and 4 (CONMED = 1). Supplemental Table 8 Panel A",
        "estimates the effect as beta_CLsingle, beta_Qsingle and beta_Vpsingle for the",
        "single-administration category, and the main-text Results quote the panel's",
        "typical values as those of 'PGDM1400LS (when co-administered)', so the triple",
        "combination is the reference. The model applies the effect to (1 - CONMED)."
      ),
      source_name = "single vs co-administration"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 95L,
    n_studies = 1L,
    age_range = "18-48 years (part B)",
    age_median = "27 years (part B)",
    weight_range = "44.3-110.8 kg (part B)",
    weight_median = "66 kg (part B; Results text gives 65.8 kg across all groups)",
    sex_female_pct = 47.5,
    race_ethnicity = "Part B: Black or African American 74%, White 19%, multiracial 4%, other 3%, Asian 1%; Hispanic or Latinx 6%",
    disease_state = "Healthy adults without HIV-1 in the HVTN 140/HPTN 101 phase 1 trial (NCT05184452)",
    dose_range = "Part A (n = 15, PGDM1400LS alone, single dose): 5 mg/kg IV, 20 or 40 mg/kg IV or SC. Part B (n = 80, triple combination at months 0 and 4): 20 mg/kg IV (T6), 20 mg/kg SC (T7), 1.4 g IV (T8), 1.4 g SC (T9), 40 mg/kg IV (T10) of each mAb",
    regions = "USA (part A and part B), Kenya, South Africa and Zimbabwe (part B)",
    sampling = "Serum concentrations by validated anti-idiotype binding multiplex assay (LLOQ 50-100 ng/mL) on days 0 (pre-dose and 1 h post-infusion), 3, 6, 28, 56, 112 (pre-dose and 1 h post-infusion), 168, 224 and 280.",
    notes = "Demographics are those of the 80 part B participants (Mahomed 2026 Table 1); the 15 part A participants are described in Seaton 2025 (Lancet HIV 12:e405-15). Monolix 2020R1. Final model = Supplemental Table 8 Panel A."
  )

  ini({
    # Final model: Supplemental Table 8 Panel A ('The model in Panel A is
    # considered the final popPK model for PGDM1400LS in this study').
    # Typical values are those of PGDM1400LS co-administered with VRC07-523LS
    # and PGT121.414.LS.
    lfdepot <- log(0.730)
    label("Subcutaneous bioavailability F (fraction)") # Supp Table 8A: F = 0.730 (95% CI 0.675, 0.785; RSE 3.86%); Abstract 73.0%
    lka <- log(0.277)
    label("First-order subcutaneous absorption rate constant ka (1/day)") # Supp Table 8A: ka = 0.277 (RSE 6.45%)
    lcl <- log(0.072)
    label("Clearance CL, triple combination (L/day)") # Supp Table 8A: CL = 0.072 L/day (RSE 3.10%); Results text 0.07
    lvc <- log(2.542)
    label("Central volume Vc (L)") # Supp Table 8A: Vc = 2.542 L (RSE 4.24%); Results text 2.54
    lq <- log(0.460)
    label("Inter-compartmental clearance Q, triple combination (L/day)") # Supp Table 8A: Q = 0.460 L/day (RSE 5.41%); Results text 0.46
    lvp <- log(2.803)
    label("Peripheral volume Vp, triple combination (L)") # Supp Table 8A: Vp = 2.803 L (RSE 3.95%); Results text 2.80

    # Single (part A) versus co-administration (part B) effects, log scale.
    cov_single_cl <- -0.305
    label("Log-scale effect of single PGDM1400LS administration on CL (unitless)") # Supp Table 8A: beta_CLsingle = -0.305 (RSE 22.85%)
    cov_single_q <- -1.595
    label("Log-scale effect of single PGDM1400LS administration on Q (unitless)") # Supp Table 8A: beta_Qsingle = -1.595 (RSE 34.32%)
    cov_single_vp <- -1.185
    label("Log-scale effect of single PGDM1400LS administration on Vp (unitless)") # Supp Table 8A: beta_Vpsingle = -1.185 (RSE 17.94%)

    # IIV: Supp Table 8A reports SDs (omega) and the CL-Vp correlation;
    # variance = omega^2, covariance = rho * omega_CL * omega_Vp.
    etalcl + etalvp ~ c(
      0.054289,
      0.029238937,
      0.038809
    ) # Supp Table 8A: omega_CL = 0.233, omega_Vp = 0.197, rho_VpCl = 0.637; 0.233^2, 0.637*0.233*0.197, 0.197^2
    etalvc ~ 0.103684 # Supp Table 8A: omega_Vc = 0.322; 0.322^2

    # Residual error: Supp Table 8A 'sigma (constant)' and 'sigma (proportional)'.
    addSd <- 3.070
    label("Additive residual error SD (ug/mL)") # Supp Table 8A: sigma constant = 3.070 (RSE 13.89%)
    propSd <- 0.134
    label("Proportional residual error SD (fraction)") # Supp Table 8A: sigma proportional = 0.134 (RSE 4.57%)
  })

  model({
    # Single-administration indicator (part A); the triple combination is the
    # reference category.
    single <- 1 - CONMED_PGT121414LS_VRC07523LS

    ka <- exp(lka)
    cl <- exp(lcl + etalcl + cov_single_cl * single)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + cov_single_q * single)
    vp <- exp(lvp + etalvp + cov_single_vp * single)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # SC doses go to 'depot'; IV infusions go to 'central'.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
