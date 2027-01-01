Ding_2020_levofloxacin <- function() {
  description <- "One-compartment population PK model for oral levofloxacin in plasma and cerebrospinal fluid (CSF) in Vietnamese adults with tuberculous meningitis given 20 mg/kg daily for the first 8 weeks of an intensified regimen (Ding 2020). Absorption through a dose compartment and two transit compartments sharing one rate constant ktr = 3/MTT; first-order elimination with CL/F rising linearly with Cockcroft-Gault creatinine clearance; a CSF compartment of fixed 0.15 L volume (scaled by fat-free mass) exchanges with central through Q/F, the central-to-CSF flux scaled by an estimated partition coefficient. Fixed allometric fat-free-mass scaling on CL/F (0.75), V/F and VCSF (1). IIV on F, MTT, V/F and Q/F; additive-on-log-scale residual error for plasma and CSF."
  reference <- paste(
    "Ding J, Thuy Thuong Thuong N, Pham TV, Heemskerk D, Pouplin T,",
    "Tran CTH, Nguyen MTH, Nguyen PH, Phan LP, Nguyen CVV, Thwaites G,",
    "Tarning J. (2020).",
    "Pharmacokinetics and pharmacodynamics of intensive antituberculosis",
    "treatment of tuberculous meningitis.",
    "Clin Pharmacol Ther 107(4):1023-1033. doi:10.1002/cpt.1783.",
    "Parameter values from Supplementary Table S2; structural form follows",
    "the published rifampicin and isoniazid control streams.",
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
      notes = "Janmahasatian fat-free mass from body weight, height and sex (Methods Eq. 2-3; the published control streams compute LBW = 9270*WT/(6680 + 216*BMI) for males and 9270*WT/(8780 + 244*BMI) for females). Allometric scaling (FFM/70)^0.75 on CL/F and (FFM/70)^1 on V/F and VCSF, Q/F unscaled, as in the published rifampicin and isoniazid control streams. Reference 70 kg (Table S2 footnote).",
      source_name = "LBW"
    ),
    CRCL = list(
      description = "Creatinine clearance by the Cockcroft-Gault equation",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Raw Cockcroft-Gault creatinine clearance from sex, age, body weight and serum creatinine (Methods 'Data collection'), NOT normalised to 1.73 m^2. Linear effect CL = CLTV*(1 + 0.0058*(CRCL - 106)) (Table S2 footnote; 'CrCl on CL (%)' = 0.58% per mL/min). Reference 106 mL/min.",
      source_name = "CrCl"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "levofloxacin", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "levofloxacin", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "levofloxacin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "levofloxacin", units = "mg", specimen = "plasma", verified = TRUE),
    csf = list(analyte = "levofloxacin", units = "mg", specimen = "CSF", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 115L,
    n_studies = 1L,
    age_range = "18-70 years (median 33.0)",
    weight_range = "31-77 kg (median 48.5)",
    sex_female_pct = 30.4,
    race_ethnicity = "Vietnamese",
    disease_state = "Adults with a clinical diagnosis of tuberculous meningitis randomised to the intensified arm; 43.5% HIV-coinfected. All received adjunctive dexamethasone for 6-8 weeks.",
    dose_range = "Levofloxacin 20 mg/kg/day orally for the first 8 weeks, with rifampicin 15 mg/kg/day, isoniazid, pyrazinamide and ethambutol",
    regions = "Vietnam (Hospital for Tropical Diseases, Ho Chi Minh City); PK/PD substudy of trial ISRCTN61649292",
    notes = "Intensified-arm demographics from Table S1. 500 plasma and 217 CSF levofloxacin concentrations; samples below the 20 ng/mL LLOQ (2.0% plasma, 2.3% CSF) omitted (M1)."
  )

  ini({
    # Supplementary Table S2 'NONMEM estimates'
    lcl <- log(12.8)
    label("Apparent oral clearance CL/F at FFM 70 kg and CrCl 106 mL/min (L/h)") # Table S2 CL/F = 12.8 L/h (RSE 4.6%)
    lvc <- log(153.0)
    label("Apparent central volume of distribution V/F at FFM 70 kg (L)") # Table S2 V/F = 153.0 L (RSE 13.6%)
    lmtt <- log(0.826)
    label("Mean transit absorption time MTT (h)") # Table S2 MTT = 0.826 h (RSE 14.5%)
    ntr <- fixed(2)
    label("Number of absorption transit compartments (unitless)") # Table S2 'The number of transit comp.' = 2 fix; Results 'two-transit compartments'
    lfdepot <- fixed(log(1))
    label("Relative oral bioavailability (fraction)") # Table S2 F = 100% fix

    lq <- log(0.0132)
    label("Apparent intercompartmental clearance between central and CSF Q/F (L/h)") # Table S2 Q/F = 0.0132 L/h (RSE 31.7%)
    lv_csf <- fixed(log(0.15))
    label("CSF volume VCSF at FFM 70 kg (L)") # Table S2 V csf = 0.15 L fix
    lkp_csf <- log(0.566)
    label("Partition coefficient PC on the central-to-CSF flux (unitless)") # Table S2 PC = 0.566 (RSE 3.7%)

    cov_crcl_cl <- 0.0058
    label("Linear fractional change in CL/F per mL/min of creatinine clearance above 106 mL/min (1/(mL/min))") # Table S2 'CrCl on CL (%)' = 0.58 (RSE 15.7%), i.e. 0.58% per mL/min

    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on CL/F (unitless)") # Methods Eq. 2
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on V/F and VCSF (unitless)") # Methods Eq. 3

    # IIV: Table S2 prints 100*sqrt(omega^2) (Table 1 convention, which the
    # Table S2 footnote refers to), so omega^2 = (CV/100)^2.
    etalfdepot ~ 0.119716 # Table S2 IIV F = 34.6%; 0.346^2
    etalmtt ~ 0.674041 # Table S2 IIV MTT = 82.1%; 0.821^2
    etalvc ~ 0.3969 # Table S2 IIV V/F = 63.0%; 0.630^2
    etalq ~ 0.315844 # Table S2 IIV Q/F = 56.2%; 0.562^2

    # Residual error: additive on log-transformed concentrations; Table S2
    # 'RUV' is the variance (Table 1 convention); SD = sqrt(variance).
    expSd <- sqrt(0.131)
    label("Residual error SD on the log scale, plasma (unitless)") # Table S2 RUV for plasma = 0.131 (RSE 5.7%)
    expSd_Ccsf <- sqrt(0.146)
    label("Residual error SD on the log scale, CSF (unitless)") # Table S2 RUV for CSF = 0.146 (RSE 12.0%)
  })

  model({
    # 1. Individual parameters
    cl <- exp(lcl) * (FFM / 70)^cov_ffm_cl * (1 + cov_crcl_cl * (CRCL - 106))
    vc <- exp(lvc + etalvc) * (FFM / 70)^cov_ffm_vc
    v_csf <- exp(lv_csf) * (FFM / 70)^cov_ffm_vc
    q <- exp(lq + etalq)
    kp_csf <- exp(lkp_csf)
    mtt <- exp(lmtt + etalmtt)
    ktr <- (ntr + 1) / mtt

    # 2. ODE system
    Cc <- central / vc
    Ccsf <- csf / v_csf
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(central) <- ktr * transit2 - cl / vc * central -
      q * kp_csf / vc * central + q / v_csf * csf
    d/dt(csf) <- q * kp_csf / vc * central - q / v_csf * csf

    # 3. Bioavailability
    f(depot) <- exp(lfdepot + etalfdepot)

    # 4. Observations: additive error on log-transformed concentrations
    Cc ~ lnorm(expSd)
    Ccsf ~ lnorm(expSd_Ccsf)
  })
}
