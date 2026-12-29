Mahomed_2026_PGT121414LS <- function() {
  description <- "Two-compartment population PK model with first-order subcutaneous absorption for the V3-glycan broadly neutralizing anti-HIV-1 monoclonal antibody PGT121.414.LS given intravenously or subcutaneously in combination with PGDM1400LS and VRC07-523LS to healthy adults without HIV-1 (HVTN 140/HPTN 101 part B; Mahomed 2026)."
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
    depot = list(analyte = "PGT121414LS", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "PGT121414LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PGT121414LS", units = "mg", specimen = "tissue", verified = TRUE)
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
    notes = "Demographics from Mahomed 2026 Table 1 (total N = 80). No single-administration data were available for PGT121.414.LS, so no single-vs-combination effect could be estimated. Monolix 2020R1. Final model = Supplemental Table 9."
  )

  ini({
    # Final model: Supplemental Table 9.
    lfdepot <- log(0.777)
    label("Subcutaneous bioavailability F (fraction)") # Supp Table 9: F = 0.777 (95% CI 0.712, 0.841; RSE 4.22%); Abstract 77.7%
    lka <- log(0.253)
    label("First-order subcutaneous absorption rate constant ka (1/day)") # Supp Table 9: ka = 0.253 (RSE 5.77%)
    lcl <- log(0.050)
    label("Clearance CL (L/day)") # Supp Table 9: CL = 0.050 L/day (RSE 3.18%); Results text 0.05
    lvc <- log(1.661)
    label("Central volume Vc (L)") # Supp Table 9: Vc = 1.661 L (RSE 4.15%); Results text 1.66
    lq <- log(0.433)
    label("Inter-compartmental clearance Q (L/day)") # Supp Table 9: Q = 0.433 L/day (RSE 6.20%); Results text 0.43
    lvp <- log(2.750)
    label("Peripheral volume Vp (L)") # Supp Table 9: Vp = 2.750 L (RSE 3.38%); Results text 2.75

    # IIV: Supp Table 9 reports SDs (omega) and the Vc-CL correlation;
    # variance = omega^2, covariance = rho * omega_CL * omega_Vc.
    etalcl + etalvc ~ c(
      0.053824,
      0.040148064,
      0.064009
    ) # Supp Table 9: omega_CL = 0.232, omega_Vc = 0.253, rho_VcCl = 0.684; 0.232^2, 0.684*0.232*0.253, 0.253^2
    etalvp ~ 0.035344 # Supp Table 9: omega_Vp = 0.188; 0.188^2

    addSd <- 4.881
    label("Additive residual error SD (ug/mL)") # Supp Table 9: sigma constant = 4.881 (RSE 12.12%)
    propSd <- 0.165
    label("Proportional residual error SD (fraction)") # Supp Table 9: sigma proportional = 0.165 (RSE 3.48%)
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
