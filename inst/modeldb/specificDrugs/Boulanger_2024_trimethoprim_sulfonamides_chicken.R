Boulanger_2024_trimethoprim_sulfonamides_chicken <- function() {
  description <- paste(
    "Preclinical (chicken, broiler). Joint six-compartment population PK model",
    "for trimethoprim (TMP) co-administered with sulfadiazine (SDZ) or",
    "sulfamethoxazole (SMX) in broiler chickens, fitted simultaneously in",
    "Monolix to two IV / oral-gavage cross-over studies of the licensed 1:5",
    "TMP:sulfonamide combinations (Boulanger 2024). Each drug has its own",
    "one-compartment disposition with first-order absorption from the crop;",
    "the TMP parameters are shared between the two combination studies. Doses",
    "are expressed per kilogram, so clearances are in L/h/kg and volumes in",
    "L/kg and concentrations come out directly in ug/mL. Body weight acts as",
    "a power function normalised to the 1.91 kg median broiler on V of SDZ and",
    "SMX and on CL of SDZ and TMP. Inter-individual variability on ka, V and",
    "CL of all three drugs forms one full 9x9 correlated block, so the",
    "TMP:sulfonamide concentration ratio in the same bird carries the fitted",
    "cross-drug correlations. TMP uses the unsuffixed canonical compartment /",
    "parameter set; the sulfonamides carry the sibling-drug suffixes _sdz and",
    "_smx."
  )
  reference <- paste(
    "Boulanger M, Taillandier JF, Henri J, Devreese M, De Baere S, Ferran AA,",
    "Viel A. Pharmacokinetic modeling of sulfamethoxazole-trimethoprim and",
    "sulfadiazine-trimethoprim combinations in broilers. Poult Sci.",
    "2024;103(11):104200. doi:10.1016/j.psj.2024.104200.",
    "Fixed effects, random-effect standard deviations and residual error from",
    "Table 1; random-effect correlations from Supplementary Table 1; covariate",
    "model from Methods Equation 1.",
    sep = " "
  )
  vignette <- "Boulanger_2024_trimethoprim_sulfonamides_chicken"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")
  # Declared explicitly: buildModelDb()'s dosing heuristic only recognises the
  # literal names `depot` and `central`, which would hide the sibling-drug
  # dosing targets. IV doses go into the three central compartments and oral
  # gavage doses into the three depots (Methods, 'Experimental Study').
  dosing <- c(
    "depot",
    "central",
    "depot_sdz",
    "central_sdz",
    "depot_smx",
    "central_smx"
  )

  # Doses are administered per kilogram of body weight (Methods give every
  # regimen in mg/kg), so the states carry dose-normalised amounts in mg/kg and
  # dividing by the L/kg volumes yields ug/mL directly.
  compartmentData <- list(
    depot = list(analyte = "trimethoprim", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "trimethoprim", units = "mg/kg", specimen = "plasma", verified = TRUE),
    depot_sdz = list(analyte = "sulfadiazine", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central_sdz = list(analyte = "sulfadiazine", units = "mg/kg", specimen = "plasma", verified = TRUE),
    depot_smx = list(analyte = "sulfamethoxazole", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central_smx = list(analyte = "sulfamethoxazole", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight of the broiler",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as a power function normalised to the 1.91 kg median of all",
        "broilers (Methods Equation 1, beta_BW x log(BW/1.91) on the log",
        "scale) on V of SDZ and SMX and on CL of SDZ and TMP. Weights spanned",
        "1.07-2.98 kg (TMP/SDZ study) and 1.86-2.65 kg (TMP/SMX study) during",
        "the experiment (Methods, 'Experimental Study')."
      ),
      source_name = "BW"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "male (0)",
      notes = paste(
        "Tested on Cl, ka and Vd of every drug through the beta[sex = M] term",
        "of Methods Equation 1 (female the reference). Betas were kept only",
        "when significantly different from zero and Table 1 reports none for",
        "sex, so no sex effect is in the final model."
      ),
      source_name = "sex"
    )
  )

  population <- list(
    species = "chicken (broiler, Ross 308)",
    n_subjects = 39,
    n_studies = 2,
    age_range = "3-4 weeks at the start of the study",
    weight_range = "1.07-2.98 kg",
    weight_median = "1.91 kg",
    sex_female_pct = 43.6,
    disease_state = "healthy broilers",
    dose_range = paste(
      "single dose of licensed 1:5 TMP:S products, IV and oral gavage in a",
      "cross-over with a 5-day washout: TMP/SDZ 6.4+32 mg/kg IV, 5.8+29.2",
      "mg/kg oral; TMP/SMX 6.4+32 mg/kg IV, 7.5+37.5 mg/kg oral."
    ),
    regions = "France",
    notes = paste(
      "Two independent cross-over studies: 19 broilers (13 male, 6 female) on",
      "TMP/SDZ and 20 broilers (9 male, 11 female) on TMP/SMX (Methods,",
      "'Animals'). Sparse sampling, 7-8 samples per bird per period over",
      "32 h. BLQ data (LOQ 0.004 ug/mL TMP, 0.02 ug/mL SDZ/SMX) handled as",
      "left-censored; 132 of 1,142 concentrations excluded as outliers",
      "(Results). Unbound fractions used by the authors for the ratio",
      "simulations: 0.20 SDZ and 0.23 TMP (summary of product",
      "characteristics of Adjusol) and 0.38 SMX (cow and sheep value)",
      "(Methods, 'Simulations')."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Fixed effects - Table 1, 'Fixed effects'. Clearances are L/h/kg and
    # volumes L/kg because the doses are expressed per kilogram of body
    # weight. F was estimated on the logit scale in Monolix; with no random
    # effect on F the transform has no simulation consequence, so it is
    # carried on the canonical log scale here.
    # ------------------------------------------------------------------

    # --- Trimethoprim (unsuffixed parent) ---
    lka          <- log(0.59) ; label("Oral absorption rate constant, trimethoprim (1/h)")   # Table 1, ka_TMP
    lfdepot      <- log(0.99) ; label("Oral bioavailability, trimethoprim (fraction)")        # Table 1, F_TMP = 99%
    lcl          <- log(1.53) ; label("Clearance, trimethoprim (L/h/kg)")                     # Table 1, CL_TMP
    lvc          <- log(3.14) ; label("Volume of distribution, trimethoprim (L/kg)")          # Table 1, Vd_TMP

    # --- Sulfadiazine ---
    lka_sdz      <- log(0.71) ; label("Oral absorption rate constant, sulfadiazine (1/h)")    # Table 1, ka_SDZ
    lfdepot_sdz  <- log(0.99) ; label("Oral bioavailability, sulfadiazine (fraction)")         # Table 1, F_SDZ = 99%
    lcl_sdz      <- log(0.15) ; label("Clearance, sulfadiazine (L/h/kg)")                      # Table 1, CL_SDZ
    lvc_sdz      <- log(0.51) ; label("Volume of distribution, sulfadiazine (L/kg)")           # Table 1, Vd_SDZ

    # --- Sulfamethoxazole ---
    lka_smx      <- log(0.59) ; label("Oral absorption rate constant, sulfamethoxazole (1/h)") # Table 1, ka_SMX
    lfdepot_smx  <- log(0.99) ; label("Oral bioavailability, sulfamethoxazole (fraction)")      # Table 1, F_SMX = 99%
    lcl_smx      <- log(0.15) ; label("Clearance, sulfamethoxazole (L/h/kg)")                   # Table 1, CL_SMX
    lvc_smx      <- log(0.62) ; label("Volume of distribution, sulfamethoxazole (L/kg)")        # Table 1, Vd_SMX

    # ------------------------------------------------------------------
    # Covariate effects - Methods Equation 1, beta_BW x log(BW/1.91) on the
    # log scale, i.e. a power model normalised to the 1.91 kg median broiler.
    # ------------------------------------------------------------------
    cov_wt_cl      <- 0.42 ; label("Power exponent on (WT/1.91) for CL, trimethoprim (unitless)")     # Table 1, beta_CL_TMP_BW
    cov_wt_cl_sdz  <- 0.42 ; label("Power exponent on (WT/1.91) for CL, sulfadiazine (unitless)")     # Table 1, beta_CL_SDZ_BW
    cov_wt_vc_sdz  <- 0.65 ; label("Power exponent on (WT/1.91) for V, sulfadiazine (unitless)")      # Table 1, beta_Vd_SDZ_BW
    cov_wt_vc_smx  <- 0.36 ; label("Power exponent on (WT/1.91) for V, sulfamethoxazole (unitless)")  # Table 1, beta_Vd_SMX_BW

    # ------------------------------------------------------------------
    # Inter-individual variability - one full 9x9 block. Table 1 reports the
    # random-effect STANDARD DEVIATIONS (omega, Monolix SD scale): ka 0.93 /
    # 0.63 / 0.65, Vd 0.30 / 0.24 / 0.28, CL 0.25 / 0.23 / 0.27 for SDZ /
    # SMX / TMP. Supplementary Table 1 reports all 36 pairwise correlations
    # of the full variance-covariance matrix. Each diagonal entry below is
    # the squared SD and each off-diagonal entry is corr(i,j) * sd_i * sd_j.
    # The resulting matrix is positive definite (min eigenvalue 0.0064).
    #
    # Order within the block:
    #   1 ka_SDZ  2 ka_SMX  3 ka_TMP  4 Vd_SDZ  5 Vd_SMX  6 Vd_TMP
    #   7 CL_SDZ  8 CL_SMX  9 CL_TMP
    # ------------------------------------------------------------------
    etalka_sdz + etalka_smx + etalka + etalvc_sdz + etalvc_smx + etalvc +
      etalcl_sdz + etalcl_smx + etalcl ~ c(
        0.8649,
        0.433566, 0.3969,
        0.49569, 0.29484, 0.4225,
        0.20925, 0.10584, 0.15795, 0.09,
        0.04464, 0.08316, 0.06084, 0.03096, 0.0576,
        0.044268, 0.056448, 0.09282, 0.0504, 0.0504, 0.0784,
        -0.025575, 0.0567, 0.017875, 0.0105, 0.0444, 0.042, 0.0625,
        0.049197, 0.081144, 0.043355, 0.0207, 0.038088, 0.030268, 0.03335, 0.0529,
        -0.05022, 0.045927, -0.04563, -0.01539, 0.03564, 0.016632, 0.047925, 0.034155, 0.0729
      )

    # ------------------------------------------------------------------
    # Residual error - proportional for all three drugs (Methods,
    # 'Population PK Modeling').
    # ------------------------------------------------------------------
    propSd       <- 0.37 ; label("Proportional residual SD, trimethoprim (fraction)")      # Table 1, b_TMP
    propSd_sdz   <- 0.33 ; label("Proportional residual SD, sulfadiazine (fraction)")      # Table 1, b_SDZ
    propSd_smx   <- 0.36 ; label("Proportional residual SD, sulfamethoxazole (fraction)")  # Table 1, b_SMX
  })

  model({
    # 1. Individual parameters. Body weight enters as a power function
    #    normalised to the 1.91 kg median broiler (Methods Equation 1).
    ka     <- exp(lka + etalka)
    cl     <- exp(lcl + etalcl) * (WT / 1.91)^cov_wt_cl
    vc     <- exp(lvc + etalvc)

    ka_sdz <- exp(lka_sdz + etalka_sdz)
    cl_sdz <- exp(lcl_sdz + etalcl_sdz) * (WT / 1.91)^cov_wt_cl_sdz
    vc_sdz <- exp(lvc_sdz + etalvc_sdz) * (WT / 1.91)^cov_wt_vc_sdz

    ka_smx <- exp(lka_smx + etalka_smx)
    cl_smx <- exp(lcl_smx + etalcl_smx)
    vc_smx <- exp(lvc_smx + etalvc_smx) * (WT / 1.91)^cov_wt_vc_smx

    # 2. ODE system. One compartment per drug with first-order absorption
    #    from the crop (Results, 'Population PK Analysis').
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - (cl / vc) * central

    d/dt(depot_sdz)   <- -ka_sdz * depot_sdz
    d/dt(central_sdz) <-  ka_sdz * depot_sdz - (cl_sdz / vc_sdz) * central_sdz

    d/dt(depot_smx)   <- -ka_smx * depot_smx
    d/dt(central_smx) <-  ka_smx * depot_smx - (cl_smx / vc_smx) * central_smx

    # 3. Oral bioavailability. IV doses go straight to the central
    #    compartments and are complete by definition.
    f(depot)     <- exp(lfdepot)
    f(depot_sdz) <- exp(lfdepot_sdz)
    f(depot_smx) <- exp(lfdepot_smx)

    # 4. Observations. Volumes are L/kg and the dose amounts are mg/kg, so
    #    each ratio is already mg/L = ug/mL.
    Cc     <- central / vc
    Cc_sdz <- central_sdz / vc_sdz
    Cc_smx <- central_smx / vc_smx

    Cc     ~ prop(propSd)
    Cc_sdz ~ prop(propSd_sdz)
    Cc_smx ~ prop(propSd_smx)
  })
}
