Parsley_2019_voriconazole_penguin <- function() {
  description <- paste(
    "Preclinical (Magellanic penguin). One-compartment oral population PK",
    "model with first-order absorption and first-order elimination for",
    "voriconazole in healthy adult captive Magellanic penguins (Spheniscus",
    "magellanicus; n = 15, single oral doses of 2.5 or 5 mg/kg in a herring).",
    "Apparent clearance includes a binary low-dose covariate (DOSE_LOW = 1 for",
    "2.5 mg/kg, 0 for 5 mg/kg), giving 3.64-fold higher apparent CL/F at",
    "2.5 mg/kg than at 5 mg/kg to account for dose-dependent nonlinearity.",
    "Residual error follows a power model (SD = propSd * Cc^0.75). Doses are",
    "entered in ug so depot and central hold ug, V/F is in mL, CL/F is in",
    "mL/h, and Cc is in ug/mL. Companion to the saturable Michaelis-Menten",
    "model Parsley_2019_voriconazole_penguin_mm from the same publication."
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
    DOSE_LOW = list(
      description        = "Low-dose voriconazole group indicator (1 = 2.5 mg/kg, 0 = 5 mg/kg)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (5 mg/kg high-dose group)",
      notes              = paste(
        "Categorical dose-level covariate on CL/F in Equation 5 and Table 3",
        "Final model: CL_i = tvCL * (1 + dCLdose * DOSE_LOW) * exp(eta_CL).",
        "DOSE_LOW = 1 for the 2.5 mg/kg single-dose group (Study 1) and",
        "DOSE_LOW = 0 for the 5 mg/kg group (Studies 2 and 3) as well as",
        "chronic >= 5 mg/kg clinical dosing (Table 1)."
      ),
      source_name        = "doselevel"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description        = "Total body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Explored as a covariate on CL/F and V/F (Methods, Compartmental",
        "analysis) but not retained in the final first-order elimination",
        "model (Table 3). Mean +/- SD 4.69 +/- 0.71 kg, range 3.70-6.69 kg",
        "across the 15 study penguins."
      ),
      source_name        = "Bodyweight"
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
      "Final first-order model AIC = 147.2 (vs 169.1 initial model without",
      "dose-level covariate; Table 3)."
    )
  )

  ini({
    # Structural PK parameters -- Table 3, Final model (apparent values,
    # confounded by unknown oral bioavailability F in fish).
    lka <- log(2.19);     label("First-order oral absorption rate constant (1/h)")                # Table 3 Final model: tvka = 2.19 1/hr (CV% 17.51)
    lvc <- log(11054.90); label("Apparent central volume of distribution (mL)")                   # Table 3 Final model: tvV = 11054.90 ml (CV% 4.86)
    lcl <- log(230.00);   label("Apparent clearance at high dose 5 mg/kg (mL/h)")                 # Table 3 Final model: tvCL = 230.00 ml/hr (CV% 10.15)

    # Categorical dose-level covariate effect on apparent clearance (Eq. 5).
    e_dose_low_cl <- 2.64; label("Fractional increase in apparent clearance at 2.5 mg/kg vs 5 mg/kg (unitless)") # Table 3 Final model & Eq 5: dCLdose = 2.64 (CV% 26.76)

    # Inter-individual variability (Table 3 Final model: variance of etas).
    etalka ~ 2.8e-6 # Table 3 Final model: IIV tvka variance = 2.8e-6
    etalvc ~ 5.6e-6 # Table 3 Final model: IIV tvV variance = 5.6e-6
    etalcl ~ 0.11   # Table 3 Final model: IIV tvCL variance = 0.11

    # Power residual error: Methods specifies 'a Poisson (power = 0.75)
    # distribution for the residual error', i.e. SD(Y|Cc) = propSd * Cc^0.75.
    propSd <- 0.36;        label("Power residual error SD coefficient; SD = propSd * Cc^0.75 (fraction)") # Table 3 Final model: Residual error = 0.36 (CV% 7.36)
    powExp <- fixed(0.75); label("Power residual error exponent (unitless)")                              # Methods (First-order elimination model): power = 0.75
  })

  model({
    # 1. Individual parameters (Equations 3-5)
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl) * (1 + e_dose_low_cl * DOSE_LOW)

    # 2. Micro-constant
    kel <- cl / vc

    # 3. ODE system (Equation 1, corrected from printed dC/dt to amount dA/dt)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 4. Observation and power residual error (Equation 2)
    Cc <- central / vc
    Cc ~ pow(propSd, powExp)
  })
}
