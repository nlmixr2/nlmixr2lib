Ding_2020_pyrazinamide <- function() {
  description <- "One-compartment population PK model for oral pyrazinamide in plasma in Vietnamese adults with tuberculous meningitis (Ding 2020). Absorption through a dose compartment and two transit compartments sharing one rate constant ktr = 3/MTT (Supplementary Table S4; the Results text says one transit compartment); first-order elimination with CL/F falling exponentially with plasma AST. Fixed allometric fat-free-mass scaling on CL/F (0.75) and V/F (1). IIV on MTT, CL/F and V/F; additive-on-log-scale residual error."
  reference <- paste(
    "Ding J, Thuy Thuong Thuong N, Pham TV, Heemskerk D, Pouplin T,",
    "Tran CTH, Nguyen MTH, Nguyen PH, Phan LP, Nguyen CVV, Thwaites G,",
    "Tarning J. (2020).",
    "Pharmacokinetics and pharmacodynamics of intensive antituberculosis",
    "treatment of tuberculous meningitis.",
    "Clin Pharmacol Ther 107(4):1023-1033. doi:10.1002/cpt.1783.",
    "Parameter values from Supplementary Table S4.",
    sep = " "
  )
  vignette <- "Ding_2020_antituberculosis_tbm"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Janmahasatian fat-free mass from body weight, height and sex (Methods Eq. 2-3; the published control streams compute LBW = 9270*WT/(6680 + 216*BMI) for males and 9270*WT/(8780 + 244*BMI) for females). Allometric scaling (FFM/70)^0.75 on CL/F and (FFM/70)^1 on V/F. Reference 70 kg (Table S4 footnote).",
      source_name = "LBW"
    ),
    AST = list(
      description = "Plasma aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Exponential effect CL = CLTV*exp(-0.0036*(AST - 30)) (Table S4 footnote; 'AST on CL (%)' = -0.36% per U/L). Reference 30 U/L. Cohort median 28.5 U/L (standard arm, range 11-153) and 31.0 U/L (intensified arm, 8-337), Table S1.",
      source_name = "AST"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "pyrazinamide", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "pyrazinamide", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "pyrazinamide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pyrazinamide", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 233L,
    n_studies = 1L,
    age_range = "18-86 years (median 34.5 standard arm, 33.0 intensified arm)",
    weight_range = "28-77 kg (median 50.0 standard arm, 48.5 intensified arm)",
    sex_female_pct = 31.3,
    race_ethnicity = "Vietnamese",
    disease_state = "Adults with a clinical diagnosis of tuberculous meningitis; 42.9% HIV-coinfected. All received adjunctive dexamethasone for 6-8 weeks.",
    dose_range = "Pyrazinamide 25 mg/kg/day orally (maximum 2 g/day) for the first 3 months, with rifampicin, isoniazid and ethambutol",
    regions = "Vietnam (Hospital for Tropical Diseases, Ho Chi Minh City); PK/PD substudy of trial ISRCTN61649292",
    notes = "Demographics from Table S1. 1,063 plasma pyrazinamide concentrations (plasma only); 2.3% below the 800 ng/mL LLOQ omitted (M1)."
  )

  ini({
    # Supplementary Table S4 'NONMEM estimates'
    lcl <- log(4.88)
    label("Apparent oral clearance CL/F at FFM 70 kg and AST 30 U/L (L/h)") # Table S4 CL/F = 4.88 L/h (RSE 4.5%)
    lvc <- log(62.2)
    label("Apparent central volume of distribution V/F at FFM 70 kg (L)") # Table S4 V/F = 62.2 L (RSE 9.7%)
    lmtt <- log(0.240)
    label("Mean transit absorption time MTT (h)") # Table S4 MTT = 0.240 h (RSE 28.1%)
    ntr <- fixed(2)
    label("Number of absorption transit compartments (unitless)") # Table S4 'The number of transit comp.' = 2 fix (Results text says one; see vignette)
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability (fraction)") # Table S4 F = 100% fix

    cov_ast_cl <- -0.0036
    label("Exponential coefficient of AST on CL/F, per U/L above 30 U/L (1/(U/L))") # Table S4 'AST on CL (%)' = -0.36 (RSE 27.6%), i.e. -0.36% per U/L

    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on CL/F (unitless)") # Methods Eq. 2
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on V/F (unitless)") # Methods Eq. 3

    # IIV: Table S4 prints 100*sqrt(omega^2) (Table 1 convention), so
    # omega^2 = (CV/100)^2.
    etalmtt ~ 1.050625 # Table S4 IIV MTT = 102.5%; 1.025^2
    etalcl ~ 0.178084 # Table S4 IIV CL/F = 42.2%; 0.422^2
    etalvc ~ 0.470596 # Table S4 IIV V/F = 68.6%; 0.686^2

    # Residual error: additive on log-transformed concentrations; Table S4
    # 'RUV' is the variance (Table 1 convention); SD = sqrt(variance).
    expSd <- sqrt(0.0312)
    label("Residual error SD on the log scale, plasma (unitless)") # Table S4 RUV = 0.0312 (RSE 13.7%)
  })

  model({
    # 1. Individual parameters
    cl <- exp(lcl + etalcl) * (FFM / 70)^cov_ffm_cl * exp(cov_ast_cl * (AST - 30))
    vc <- exp(lvc + etalvc) * (FFM / 70)^cov_ffm_vc
    mtt <- exp(lmtt + etalmtt)
    ktr <- (ntr + 1) / mtt

    # 2. ODE system
    Cc <- central / vc
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(central) <- ktr * transit2 - cl / vc * central

    # 3. Bioavailability
    f(depot) <- exp(lfdepot)

    # 4. Observation: additive error on log-transformed concentrations
    Cc ~ lnorm(expSd)
  })
}
