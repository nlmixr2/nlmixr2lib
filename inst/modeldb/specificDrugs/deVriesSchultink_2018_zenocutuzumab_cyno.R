deVriesSchultink_2018_zenocutuzumab_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey, allometrically scaled to 70 kg human and 0.02 kg mouse).",
    "Two-compartment IV population PK model with parallel linear and Michaelis-Menten",
    "nonlinear elimination from the central compartment for zenocutuzumab (MCLA-128),",
    "a HER2/HER3 bispecific IgG1 monoclonal antibody, developed from cynomolgus monkey",
    "single- and repeated-dose toxicity studies (n = 28) and parameterized at a 70 kg",
    "human reference weight via fixed allometric exponents (0.75 on CL, Q, Vmax; 1 on",
    "V1, V2; unscaled Km) to predict first-in-human exposures and receptor occupancies",
    "and to drive mouse xenograft tumor-growth simulations (de Vries Schultink 2018)."
  )
  reference <- paste(
    "de Vries Schultink AHM, Doornbos RP, Bakker ABH, Bol K, Throsby M, Geuijen C,",
    "Maussang D, Schellens JHM, Beijnen JH, Huitema ADR. Translational PK-PD modeling",
    "analysis of MCLA-128, a HER2/HER3 bispecific monoclonal antibody, to predict",
    "clinical efficacious exposure and dose. Invest New Drugs. 2018;36(6):1006-1015.",
    "doi:10.1007/s10637-018-0593-x."
  )
  vignette <- "deVriesSchultink_2018_zenocutuzumab"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used for allometric scaling relative to a 70 kg human reference weight:",
        "P_pop = theta_human_pop * (WT / 70)^factor with factor = 0.75 on CL, Q and",
        "Vmax and factor = 1 on V1 and V2 (Results 'PK model'). Set WT to individual",
        "cynomolgus monkey body weight (~3-5 kg) for preclinical PK, WT = 70 kg for",
        "first-in-human predictions (Table 3), or WT = 0.02 kg for mouse scaling (Table 1)."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "zenocutuzumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "zenocutuzumab",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "cynomolgus monkey (allometrically scaled to 70 kg human and 0.02 kg mouse)",
    n_subjects = 28L,
    n_studies = 2L,
    sex_female_pct = 50,
    disease_state = "Healthy cynomolgus monkeys in preclinical single-dose and 5-week repeated-dose toxicology studies",
    dose_range = paste(
      "IV 10, 30, or 100 mg/kg: single-dose study n = 6 (1 male, 1 female per dose;",
      "14 samples/animal over 0-1007 h) plus week 1 of repeated-dose study n = 22",
      "(10 mg/kg n = 6, 30 mg/kg n = 6, 100 mg/kg n = 10, balanced sex; 10 samples/animal",
      "over 0-168 h). NOAEL in repeated-dose study = 100 mg/kg (single-dose AUC0-inf = 193 g*h/L)."
    ),
    regions = "Charles River Laboratories Edinburgh (UK)",
    reference_subject = "70 kg human (allometric reference weight; Results 'PK model' and Table 1)",
    notes = paste(
      "MCLA-128 serum concentrations quantified by validated ECLIA (LLOQ = 78 ng/mL = 0.078 mg/L).",
      "First observation below LLOQ set to LLOQ/2 with additive error fixed to LLOQ/2 = 0.039 mg/L",
      "(Methods 'Data (1)' and 'Statistical model development'). Individual cynomolgus monkey",
      "body-weight range was not reported in the paper."
    )
  )

  ini({
    # Structural PK parameters parameterized at a 70 kg human reference weight
    # (de Vries Schultink 2018 Table 1, 'Estimates' column).
    lcl   <- log(0.0125);      label("Linear clearance for a 70 kg reference subject (L/h)")                    # Table 1: CL = 0.0125 L/h (RSE 9.4%)
    lvc   <- log(3.17);        label("Central volume of distribution V1 for a 70 kg reference subject (L)")     # Table 1: V1 = 3.17 L (RSE 2.9%)
    lq    <- log(0.0313);      label("Intercompartmental clearance Q for a 70 kg reference subject (L/h)")      # Table 1: Q = 0.0313 L/h (RSE 6.5%)
    lvp   <- log(3.51);        label("Peripheral volume of distribution V2 for a 70 kg reference subject (L)")  # Table 1: V2 = 3.51 L (RSE 14.7%)
    lvmax <- log(0.500);       label("Maximum nonlinear elimination rate Vmax for a 70 kg reference subject (mg/h)") # Table 1: Vmax = 0.500 mg/h (RSE 10.3%)
    lkm   <- fixed(log(0.219)); label("Michaelis-Menten constant Km, unscaled across species (mg/L)")           # Table 1: Km = 0.219 mg/L Fixed (RSE 74% in monkey estimation; Results 'Safe starting dose')

    # Allometric scaling exponents (Results 'PK model': 0.75 on CL, Q, Vmax; 1 on V1, V2).
    cov_wt_cl   <- fixed(0.75); label("Allometric body-weight exponent on CL (unitless)")    # Results 'PK model': factor = 0.75 on CL
    cov_wt_q    <- fixed(0.75); label("Allometric body-weight exponent on Q (unitless)")     # Results 'PK model': factor = 0.75 on Q
    cov_wt_vmax <- fixed(0.75); label("Allometric body-weight exponent on Vmax (unitless)")  # Results 'PK model': factor = 0.75 on Vmax
    cov_wt_vc   <- fixed(1);    label("Allometric body-weight exponent on V1 (unitless)")    # Results 'PK model': factor = 1 on V1
    cov_wt_vp   <- fixed(1);    label("Allometric body-weight exponent on V2 (unitless)")    # Results 'PK model': factor = 1 on V2

    # Between-subject variability (Table 1 reports %CV on log-normal parameters;
    # converted via omega^2 = log(1 + CV^2)).
    etalcl ~ log(1 + 0.132^2) # Table 1: BSV CL = 13.2% CV (shrinkage 12.6%)
    etalvc ~ log(1 + 0.146^2) # Table 1: BSV V1 = 14.6% CV (shrinkage 3.8%)

    # Residual unexplained variability (Methods 'Statistical model development' and Table 1).
    propSd <- 0.108;        label("Proportional residual error SD (fraction)") # Table 1: Prop SD = 0.108 (RSE 1%, shrinkage 10.6%)
    addSd  <- fixed(0.039); label("Additive residual error SD, LLOQ/2 (mg/L)") # Table 1: Add SD = 0.039 mg/L Fixed (= 78 ng/mL / 2)
  })

  model({
    # Allometrically scaled individual PK parameters (Results 'PK model')
    cl   <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc   <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q    <- exp(lq)           * (WT / 70)^cov_wt_q
    vp   <- exp(lvp)          * (WT / 70)^cov_wt_vp
    vmax <- exp(lvmax)        * (WT / 70)^cov_wt_vmax
    km   <- exp(lkm)

    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    Cc <- central / vc

    # Two-compartment IV model with parallel linear and Michaelis-Menten
    # elimination from central compartment (Equations 1 and 2).
    d/dt(central)     <- -kel * central - vmax * Cc / (km + Cc) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                                          k12 * central - k21 * peripheral1

    Cc ~ add(addSd) + prop(propSd)
  })
}
