Ding_2020_ethambutol <- function() {
  description <- "Two-compartment population PK model for oral ethambutol in plasma in Vietnamese adults with tuberculous meningitis (Ding 2020). Absorption through a dose compartment and one transit compartment sharing one rate constant ktr = 2/MTT; first-order elimination. Fixed allometric fat-free-mass scaling on CL/F and Q/F (0.75) and on V2/F and V3/F (1). IIV on MTT, CL/F and V2/F; additive-on-log-scale residual error."
  reference <- paste(
    "Ding J, Thuy Thuong Thuong N, Pham TV, Heemskerk D, Pouplin T,",
    "Tran CTH, Nguyen MTH, Nguyen PH, Phan LP, Nguyen CVV, Thwaites G,",
    "Tarning J. (2020).",
    "Pharmacokinetics and pharmacodynamics of intensive antituberculosis",
    "treatment of tuberculous meningitis.",
    "Clin Pharmacol Ther 107(4):1023-1033. doi:10.1002/cpt.1783.",
    "Parameter values from Supplementary Table S3.",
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
      notes = "Janmahasatian fat-free mass from body weight, height and sex (Methods Eq. 2-3; the published control streams compute LBW = 9270*WT/(6680 + 216*BMI) for males and 9270*WT/(8780 + 244*BMI) for females). Methods: FFM 'allometrically scaled to all clearance parameters (Eq. 2), and volume of distribution parameters (Eq. 3)', so (FFM/70)^0.75 on CL/F and Q/F and (FFM/70)^1 on V2/F and V3/F. Reference 70 kg (Table S3 footnote).",
      source_name = "LBW"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ethambutol", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "ethambutol", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ethambutol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ethambutol", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 131L,
    n_studies = 1L,
    age_range = "18-86 years (whole substudy; Table S1)",
    weight_range = "28-77 kg (whole substudy; Table S1)",
    race_ethnicity = "Vietnamese",
    disease_state = "Adults with a clinical diagnosis of tuberculous meningitis; 42.9% HIV-coinfected in the whole substudy. All received adjunctive dexamethasone for 6-8 weeks.",
    dose_range = "Ethambutol 20 mg/kg/day orally (maximum 1.2 g/day) for the first 3 months, with rifampicin, isoniazid and pyrazinamide",
    regions = "Vietnam (Hospital for Tropical Diseases, Ho Chi Minh City); PK/PD substudy of trial ISRCTN61649292",
    notes = "584 plasma concentrations from 131 of the 233 substudy patients (ethambutol was measured in plasma only); 1.2% below the 8 ng/mL LLOQ omitted (M1). Demographics of this subset are not reported separately."
  )

  ini({
    # Supplementary Table S3 'NONMEM estimates'
    lcl <- log(80.3)
    label("Apparent oral clearance CL/F at FFM 70 kg (L/h)") # Table S3 CL/F = 80.3 L/h (RSE 2.9%)
    lvc <- log(278)
    label("Apparent central volume of distribution V2/F at FFM 70 kg (L)") # Table S3 V2/F = 278 L (RSE 41.6%)
    lq <- log(88.9)
    label("Apparent intercompartmental clearance Q/F at FFM 70 kg (L/h)") # Table S3 Q/F = 88.9 L/h (RSE 12.3%)
    lvp <- log(707)
    label("Apparent peripheral volume of distribution V3/F at FFM 70 kg (L)") # Table S3 V3/F = 707 L (RSE 10.2%)
    lmtt <- log(1.55)
    label("Mean transit absorption time MTT (h)") # Table S3 MTT = 1.55 h (RSE 10.1%)
    ntr <- fixed(1)
    label("Number of absorption transit compartments (unitless)") # Table S3 'The number of transit comp.' = 1 fix; Results 'one-transit compartment'
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability (fraction)") # Table S3 F = 100% fix

    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on CL/F and Q/F (unitless)") # Methods Eq. 2
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on V2/F and V3/F (unitless)") # Methods Eq. 3

    # IIV: Table S3 prints 100*sqrt(omega^2) (Table 1 convention), so
    # omega^2 = (CV/100)^2.
    etalmtt ~ 0.373321 # Table S3 IIV MTT = 61.1%; 0.611^2
    etalcl ~ 0.036481 # Table S3 IIV CL/F = 19.1%; 0.191^2
    etalvc ~ 0.235225 # Table S3 IIV V2/F = 48.5%; 0.485^2

    # Residual error: additive on log-transformed concentrations; Table S3
    # 'RUV' is the variance (Table 1 convention); SD = sqrt(variance).
    expSd <- sqrt(0.153)
    label("Residual error SD on the log scale, plasma (unitless)") # Table S3 RUV = 0.153 (RSE 11.3%)
  })

  model({
    # 1. Individual parameters
    cl <- exp(lcl + etalcl) * (FFM / 70)^cov_ffm_cl
    vc <- exp(lvc + etalvc) * (FFM / 70)^cov_ffm_vc
    q <- exp(lq) * (FFM / 70)^cov_ffm_cl
    vp <- exp(lvp) * (FFM / 70)^cov_ffm_vc
    mtt <- exp(lmtt + etalmtt)
    ktr <- (ntr + 1) / mtt

    # 2. ODE system
    Cc <- central / vc
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(central) <- ktr * transit1 - cl / vc * central -
      q / vc * central + q / vp * peripheral1
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1

    # 3. Bioavailability
    f(depot) <- exp(lfdepot)

    # 4. Observation: additive error on log-transformed concentrations
    Cc ~ lnorm(expSd)
  })
}
