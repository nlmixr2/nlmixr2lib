Mahomed_2026_VRC07523LS <- function() {
  description <- "Two-compartment population PK model with first-order subcutaneous absorption for the CD4-binding-site broadly neutralizing anti-HIV-1 monoclonal antibody VRC07-523LS given intravenously or subcutaneously in combination with PGDM1400LS and PGT121.414.LS to healthy adults without HIV-1 (HVTN 140/HPTN 101 part B; Mahomed 2026)."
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
    depot = list(analyte = "VRC07523LS", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "VRC07523LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "VRC07523LS", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 80L,
    n_studies = 1L,
    age_range = "18-48 years",
    age_median = "27 years",
    weight_range = "44.3-110.8 kg",
    weight_median = "66 kg (Results text gives 65.8 kg)",
    sex_female_pct = 47.5,
    race_ethnicity = "Black or African American 74%, White 19%, multiracial 4%, other 3%, Asian 1%; Hispanic or Latinx 6%",
    disease_state = "Healthy adults without HIV-1 in the HVTN 140/HPTN 101 phase 1 trial, part B (NCT05184452)",
    dose_range = "Triple combination at months 0 and 4: 20 mg/kg IV (T6), 20 mg/kg SC (T7), 1.4 g IV (T8), 1.4 g SC (T9), 40 mg/kg IV (T10) of each mAb; 16 participants per group",
    regions = "USA, Kenya, South Africa and Zimbabwe",
    sampling = "Serum concentrations by validated anti-idiotype binding multiplex assay (LLOQ 50-100 ng/mL) on days 0 (pre-dose and 1 h post-infusion), 3, 6, 28, 56, 112 (pre-dose and 1 h post-infusion), 168, 224 and 280.",
    notes = "Demographics from Mahomed 2026 Table 1 (total N = 80). No single-administration data were available for VRC07-523LS in this trial, so no single-vs-combination effect could be estimated. Monolix 2020R1. Final model = Supplemental Table 10."
  )

  ini({
    # Final model: Supplemental Table 10.
    lfdepot <- log(0.801)
    label("Subcutaneous bioavailability F (fraction)") # Supp Table 10: F = 0.801 (95% CI 0.714, 0.888; RSE 5.54%); Abstract 80.1%
    lka <- log(0.223)
    label("First-order subcutaneous absorption rate constant ka (1/day)") # Supp Table 10: ka = 0.223 (RSE 7.09%)
    lcl <- log(0.130)
    label("Clearance CL (L/day)") # Supp Table 10: CL = 0.130 L/day (RSE 3.57%); Results text 0.13
    lvc <- log(2.396)
    label("Central volume Vc (L)") # Supp Table 10: Vc = 2.396 L (RSE 5.98%); Results text 2.40
    lq <- log(0.424)
    label("Inter-compartmental clearance Q (L/day)") # Supp Table 10: Q = 0.424 L/day (RSE 4.90%); Results text 0.42
    lvp <- log(4.694)
    label("Peripheral volume Vp (L)") # Supp Table 10: Vp = 4.694 L (RSE 3.67%); Results text 4.69

    # IIV: Supp Table 10 reports SDs (omega) and the Vc-CL correlation;
    # variance = omega^2, covariance = rho * omega_CL * omega_Vc.
    etalcl + etalvc ~ c(
      0.059049,
      0.062486235,
      0.156025
    ) # Supp Table 10: omega_CL = 0.243, omega_Vc = 0.395, rho_VcCl = 0.651; 0.243^2, 0.651*0.243*0.395, 0.395^2
    etalvp ~ 0.035344 # Supp Table 10: omega_Vp = 0.188; 0.188^2

    addSd <- 1.388
    label("Additive residual error SD (ug/mL)") # Supp Table 10: sigma constant = 1.388 (RSE 17.25%)
    propSd <- 0.185
    label("Proportional residual error SD (fraction)") # Supp Table 10: sigma proportional = 0.185 (RSE 4.55%)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)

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
