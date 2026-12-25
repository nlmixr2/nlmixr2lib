Parsley_2019_voriconazole_penguin_mm <- function() {
  description <- paste(
    "Preclinical (Magellanic penguin). One-compartment oral population PK",
    "model with first-order absorption and saturable Michaelis-Menten",
    "elimination for voriconazole in healthy adult captive Magellanic penguins",
    "(Spheniscus magellanicus; n = 15, single oral doses of 2.5 or 5 mg/kg in",
    "a herring). Apparent central volume scales with body weight relative to",
    "the cohort mean of 4.69 kg via a power relationship (WT / 4.69)^1.25.",
    "Residual error follows a power model (SD = propSd * Cc^0.75). Doses are",
    "entered in ug so depot and central hold ug, V/F is in mL, Vmax/F is in",
    "ug/h, Km is in ug/mL, and Cc is in ug/mL. Companion to the linear",
    "first-order elimination model Parsley_2019_voriconazole_penguin from the",
    "same publication."
  )
  reference <- paste(
    "Parsley RA, Mutlow AG, Hansted J, Taverne FJ, Tell LA, Gehring R.",
    "Application of different pharmacokinetic models to describe and predict",
    "pharmacokinetics of voriconazole in magellanic penguins following oral",
    "administration. J Vet Pharmacol Ther. 2019;42(1):74-84.",
    "doi:10.1111/jvp.12709.",
    sep = " "
  )
  vignette <- "Parsley_2019_voriconazole_penguin"
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")

  compartmentData <- list(
    depot   = list(analyte = "voriconazole", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "voriconazole", units = "ug", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Total body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Centered at the study cohort mean body weight of 4.69 kg (Methods,",
        "Animals: mean 4.69 +/- 0.71 kg, range 3.70-6.69 kg). Enters V/F via",
        "the Phoenix NLME power form Vd_i = tvVd * (WT / 4.69)^dVdweight *",
        "exp(eta_Vd) (Equation 10 and Table 4 Final model; printed Equation 10",
        "typeset the exponent as multiplication, which would be non-identifiable",
        "with tvVd). Time-varying in the clinical aspergillosis validation case",
        "(Table 1, 3.55-4.20 kg)."
      ),
      source_name        = "Body weight"
    )
  )

  population <- list(
    species        = "Magellanic penguin (Spheniscus magellanicus)",
    n_subjects     = 15L,
    n_studies      = 3L,
    age_range      = "2-11 years (adult captive penguins)",
    weight_range   = "3.70-6.69 kg",
    weight_mean    = "4.69 +/- 0.71 kg (mean +/- SD)",
    sex_female_pct = 46.7,
    disease_state  = paste(
      "Healthy adult captive penguins (7 females, 8 males) for model",
      "development (Studies 1-3); externally evaluated against 1 adult male",
      "Magellanic penguin (8.5 years, 3.33 kg on presentation, 3.55-4.20 kg",
      "during treatment) with clinical Aspergillus fumigatus aspergillosis",
      "(Table 1)."
    ),
    dose_range     = paste(
      "Single oral dose of 2.5 mg/kg (Study 1) or 5 mg/kg (Studies 2-3)",
      "voriconazole 40 mg/mL oral suspension injected into a herring; 7-12",
      "months washout between periods. Sparse sampling: 5 penguins per time",
      "point (0.5-24 h in Studies 1-2; 0.5-96 h in Study 3)."
    ),
    regions        = "USA (San Francisco Zoo, California; UC Davis IACUC)",
    notes          = paste(
      "Methods (Animals, Treatment and sampling protocols) and Table 1.",
      "Bioanalytical assay: UPLC-UV at 263 nm, calibration 0.02-2.0 ug/mL,",
      "LOD 0.07 ug/mL, LOQ 0.18 ug/mL, interassay RSD 14.9%, intra-assay",
      "RSD 9.2%, mean recovery 85.4%. Fitted in Phoenix NLME (Certara).",
      "Final Michaelis-Menten model AIC = 139.19 (vs 158.14 initial model",
      "without weight covariate; Table 4). Described single-dose data well",
      "but overpredicted long-term multi-dose clinical concentrations due to",
      "suspected metabolic autoinduction."
    )
  )

  ini({
    # Structural PK parameters -- Table 4, Final model (apparent values,
    # confounded by unknown oral bioavailability F in fish).
    lka   <- log(2.68);     label("First-order oral absorption rate constant (1/h)")                     # Table 4 Final model: tvka = 2.68 1/hr (CV% 16.32)
    lvc   <- log(12325.70); label("Apparent central volume of distribution at 4.69 kg (mL)")             # Table 4 Final model: tvV = 12325.70 ml (CV% 4.00)
    lkm   <- log(0.27);     label("Michaelis-Menten half-saturation concentration (ug/mL)")              # Table 4 Final model: tvKm = 0.27 ug/ml (CV% 45.39)
    lvmax <- log(384.32);   label("Apparent maximal elimination rate (ug/h)")                            # Table 4 Final model: tvVmax = 384.32 ug/hr (CV% 16.36)

    # Body-weight power exponent on apparent central volume (Equation 10).
    e_wt_vc <- 1.25; label("Power exponent of body weight on apparent central volume (unitless)")        # Table 4 Final model & Eq 10: dVdweight = 1.25 (CV% 18.04)

    # Inter-individual variability (Table 4 Final model: variance of etas).
    etalka   ~ 3.20e-5 # Table 4 Final model: IIV tvka variance = 3.20e-5
    etalvc   ~ 0.0087  # Table 4 Final model: IIV tvV variance = 0.0087
    etalkm   ~ 3.23e-5 # Table 4 Final model: IIV tvKm variance = 3.23e-5
    etalvmax ~ 0.25    # Table 4 Final model: IIV tvVmax variance = 0.25

    # Power residual error: Methods specifies 'a Poisson (power = 0.75)
    # distribution for the residual error', i.e. SD(Y|Cc) = propSd * Cc^0.75.
    propSd <- 0.30;        label("Power residual error SD coefficient; SD = propSd * Cc^0.75 (fraction)") # Table 4 Final model: Residual error = 0.30 (CV% 8.28)
    powExp <- fixed(0.75); label("Power residual error exponent (unitless)")                              # Methods (First-order elimination model): power = 0.75
  })

  model({
    # 1. Individual parameters (Equations 7-10)
    ka   <- exp(lka + etalka)
    vc   <- exp(lvc + etalvc) * (WT / 4.69)^e_wt_vc
    km   <- exp(lkm + etalkm)
    vmax <- exp(lvmax + etalvmax)

    # 2. ODE system (Equation 6, corrected from printed dC/dt to amount dA/dt)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - vmax * (central / vc) / (km + central / vc)

    # 3. Observation and power residual error (Equation 2)
    Cc <- central / vc
    Cc ~ pow(propSd, powExp)
  })
}
