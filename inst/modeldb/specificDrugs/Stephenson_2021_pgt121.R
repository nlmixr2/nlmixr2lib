Stephenson_2021_pgt121 <- function() {
  description <- "Two-compartment population PK model for PGT121 (HIV-1 V3-glycan broadly neutralizing monoclonal antibody) after single IV infusion or SC injection in HIV-uninfected adults."
  reference <- paste(
    "Stephenson KE, Julg B, Tan CS, Zash R, Walsh SR, Rolle CP, Monczor AN,",
    "Lupo S, Gelderblom HC, Ansel JL, Kanjilal DG, Maxfield LF, Nkolola J,",
    "Borducchi EN, Abbink P, Liu J, Peter L, Chandrashekar A, Nityanandam R,",
    "Lin Z, Setaro A, Sapiente J, Chen Z, Sunner L, Cassidy T, Bennett C,",
    "Sato A, Mayer B, Perelson AS, deCamp A, Priddy FH, Wagh K, Giorgi EE,",
    "Yates NL, Arduino RC, DeJesus E, Tomaras GD, Seaman MS, Korber B,",
    "Barouch DH. Safety, pharmacokinetics and antiviral activity of PGT121,",
    "a broadly neutralizing monoclonal antibody against HIV-1: a randomized,",
    "placebo-controlled, phase 1 clinical trial.",
    "Nat Med. 2021;27(10):1718-1724. doi:10.1038/s41591-021-01509-0.",
    sep = " "
  )
  vignette <- "Stephenson_2021_pgt121"
  dosing   <- c("depot", "central")
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline body weight; applied as median-adjusted log10-transformed",
        "weight on peripheral volume Vp. Cohort median weight was not reported",
        "(Group 1 active mean 71.3 kg, range 58.4-92.7 kg in Supplemental",
        "Table 2); centered at the standard 70 kg adult reference weight."
      ),
      source_name = "wt"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "PGT121", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "PGT121", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PGT121", units = "mg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    age_range = "19-48 years",
    age_mean = "27.7 years",
    weight_range = "58.4-92.7 kg",
    weight_mean = "71.3 kg",
    height_range = "153.7-183.9 cm",
    bmi_range = "21.4-30.4 kg/m^2",
    sex_female_pct = 62.5,
    race_ethnicity = c(
      White = 68.8,
      Asian = 12.5,
      Black = 6.3,
      White_American_Indian = 6.3,
      Unknown_Other = 6.3
    ),
    ethnicity_hispanic_pct = 12.5,
    disease_state = "HIV-uninfected healthy adults",
    dose_range = "3, 10, or 30 mg/kg single IV infusion (60 min) or 3 mg/kg single SC injection (n = 4 active per subgroup)",
    regions = "United States (Beth Israel Deaconess Medical Center, Boston, MA)",
    notes = paste(
      "Demographics for Group 1 active PGT121 recipients (n = 16; 4 additional",
      "participants received placebo) from Table 1 and Supplemental Table 2.",
      "Trial IAVI T001 (NCT02960581). Serum PGT121 measured by binding",
      "antibody multiplex assay (LLoQ 0.5 ug/mL for HIV-uninfected) and",
      "TZM-bl neutralization assay. The paper also fit a separate Monolix",
      "model for HIV-infected participants (Groups 2 and 3, n = 25 active)",
      "and a participant-specific HIV viral kinetic ODE model, but their",
      "fitted parameter tables were not published."
    )
  )

  ini({
    # Structural PK parameters (Monolix v.2019R1 SAEM; Supplemental Table 7)
    lfdepot <- log(0.366); label("Subcutaneous bioavailability (fraction)") # Supplemental Table 7: F = 0.366 (95% CI 0.283-0.449, RSE 11.552%)
    lka     <- log(0.371); label("Subcutaneous absorption rate constant (1/day)") # Supplemental Table 7: ka = 0.371 1/day (95% CI 0.303-0.44, RSE 9.415%)
    lcl     <- log(0.272); label("Clearance (L/day)") # Supplemental Table 7: CL = 0.272 L/day (95% CI 0.236-0.307, RSE 6.682%)
    lvc     <- log(3.351); label("Central volume of distribution (L)") # Supplemental Table 7: Vc = 3.351 L (95% CI 2.93-3.773, RSE 6.418%)
    lq      <- log(1.037); label("Intercompartmental clearance (L/day)") # Supplemental Table 7: Q = 1.037 L/day (95% CI 0.821-1.253, RSE 10.616%)
    lvp     <- log(4.526); label("Peripheral volume of distribution at 70 kg reference weight (L)") # Supplemental Table 7: Vp = 4.526 L (95% CI 4.126-4.926, RSE 4.507%)

    # Covariate effect on Vp (Methods and Supplemental Table 7)
    cov_wt_vp <- 0.519; label("Effect of median-adjusted log10 body weight on Vp (unitless)") # Supplemental Table 7: beta_Vp_wt = 0.519 (95% CI 0.105-0.933, RSE 40.671%)

    # Inter-individual variability (Monolix reports log-scale SD omega; squared to variance)
    etalcl + etalvc ~ c(
      0.227^2,
      0.795 * 0.227 * 0.221, 0.221^2
    ) # Supplemental Table 7: omega_CL = 0.227 (RSE 19.300%), omega_Vc = 0.221 (RSE 19.234%), rho_VcCL = 0.795 (RSE 13.572%)
    etalq  ~ 0.302^2 # Supplemental Table 7: omega_Q = 0.302 (95% CI 0.135-0.47, RSE 28.238%)
    etalvp ~ 0.064^2 # Supplemental Table 7: omega_Vp = 0.064 (95% CI 0.007-0.121, RSE 45.469%)

    # Residual error (Monolix combined1 additive plus proportional error; Supplemental Table 7)
    addSd  <- 0.245; label("Additive residual error (ug/mL)") # Supplemental Table 7: sigma constant = 0.245 ug/mL (95% CI 0.188-0.301, RSE 11.752%)
    propSd <- 0.086; label("Proportional residual error (fraction)") # Supplemental Table 7: sigma proportional = 0.086 (95% CI 0.075-0.096, RSE 6.312%)
  })

  model({
    # Individual PK parameters (Monolix log-normal distribution with log10-transformed
    # median-adjusted weight covariate on Vp; 70 kg reference weight)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q  <- exp(lq  + etalq)
    vp <- exp(lvp + cov_wt_vp * log10(WT / 70) + etalvp)

    # Micro-constants (1/day)
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Two-compartment ODE system with SC depot and IV central dosing
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Subcutaneous bioavailability applied to depot compartment
    f(depot) <- exp(lfdepot)

    # Serum PGT121 concentration (dose in mg, Vc in L -> mg/L = ug/mL)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
