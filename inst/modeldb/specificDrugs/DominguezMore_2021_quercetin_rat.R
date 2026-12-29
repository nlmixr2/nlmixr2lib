DominguezMore_2021_quercetin_rat <- function() {
  description <- paste(
    "Preclinical (rat). Double first-order absorption, two-compartment oral",
    "population PK model for quercetin conjugates (quercetin-3-O-glucuronide",
    "and quercetin-3-O-sulfate, assayed as quercetin after enzymatic",
    "deconjugation) in male Wistar rats administered pure rutin or a",
    "hydroethanolic extract of Physalis peruviana calyces (Dominguez More",
    "2021). Two parallel absorption depots reproduce the observed double-peak",
    "profiles: depot receives fraction F1 at rate ka1, and depot2 receives",
    "1 - F1 at rate ka2 after a lag time Tlag2. Treatment-dose arm indicators",
    "relative to pure rutin 100 mg/kg shift log(ka1), log(Tlag2), log(V), and",
    "log(k), capturing both the extract matrix effect and dose nonlinearity."
  )
  reference <- paste(
    "Dominguez More GP, Cardona MI, Sepulveda PM, Echeverry SM,",
    "Oliveira Simoes CM, Aragon DM, Sanjuan VM.",
    "Matrix Effects of the Hydroethanolic Extract of Calyces of",
    "Physalis peruviana L. on Rutin Pharmacokinetics in Wistar Rats",
    "Using Population Modeling. Pharmaceutics. 2021;13(4):535.",
    "doi:10.3390/pharmaceutics13040535",
    sep = " "
  )
  vignette <- "DominguezMore_2021_rutin_physalis"

  units <- list(time = "h", dosing = "ug/kg", concentration = "ng/mL")

  # Both absorption sites receive a dose record carrying the full rutin-equivalent
  # oral dose (ug/kg); f(depot) and f(depot2) split the dose, and alag(depot2)
  # delays emptying of the second site by Tlag2.
  dosing <- c("depot", "depot2")

  compartmentData <- list(
    depot       = list(analyte = "quercetin conjugates", units = "ug/kg", specimen = "administration site", verified = TRUE),
    depot2      = list(analyte = "quercetin conjugates", units = "ug/kg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "quercetin",            units = "ug/kg", specimen = "plasma",              verified = TRUE),
    peripheral1 = list(analyte = "quercetin",            units = "ug/kg", specimen = "plasma",              verified = TRUE)
  )

  covariateData <- list(
    TRT_RUTIN_75MGKG = list(
      description = "Indicator for oral pure rutin 75 mg/kg arm (Group 3)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pure rutin 100 mg/kg, Group 4)",
      notes = paste(
        "Time-fixed arm indicator (1 = pure rutin 75 mg/kg p.o., 0 = other",
        "arm). Reference arm is pure rutin 100 mg/kg (all four TRT_* flags",
        "equal to 0). Named D75 in Table 5 and Eqs. 11, 14-16, and G_D2 in",
        "Supplement Table S2."
      ),
      source_name = "D75"
    ),
    TRT_EXTRACT_500MGKG = list(
      description = "Indicator for oral P. peruviana calyx extract 500 mg/kg arm (7.4 mg/kg rutin equivalent; Group 8)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pure rutin 100 mg/kg, Group 4)",
      notes = paste(
        "Time-fixed arm indicator (1 = hydroethanolic extract of P. peruviana",
        "calyces 500 mg/kg p.o., equivalent to 7.4 mg/kg rutin based on",
        "14.80 +/- 0.3 ug rutin per mg extract; 0 = other arm). Named D500 in",
        "Table 5 and Eqs. 11, 14-16, and G_D4 in Supplement Table S2."
      ),
      source_name = "D500"
    ),
    TRT_EXTRACT_750MGKG = list(
      description = "Indicator for oral P. peruviana calyx extract 750 mg/kg arm (11.1 mg/kg rutin equivalent; Group 9)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pure rutin 100 mg/kg, Group 4)",
      notes = paste(
        "Time-fixed arm indicator (1 = hydroethanolic extract of P. peruviana",
        "calyces 750 mg/kg p.o., equivalent to 11.1 mg/kg rutin based on",
        "14.80 +/- 0.3 ug rutin per mg extract; 0 = other arm). Named D750 in",
        "Table 5 and Eqs. 11, 14-16, and G_D5 in Supplement Table S2."
      ),
      source_name = "D750"
    ),
    TRT_EXTRACT_1000MGKG = list(
      description = "Indicator for oral P. peruviana calyx extract 1000 mg/kg arm (14.8 mg/kg rutin equivalent; Group 10)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pure rutin 100 mg/kg, Group 4)",
      notes = paste(
        "Time-fixed arm indicator (1 = hydroethanolic extract of P. peruviana",
        "calyces 1000 mg/kg p.o., equivalent to 14.8 mg/kg rutin based on",
        "14.80 +/- 0.3 ug rutin per mg extract; 0 = other arm). Named D1000 in",
        "Table 5 and Eqs. 11, 14-16, and G_D6 in Supplement Table S2."
      ),
      source_name = "D1000"
    )
  )

  population <- list(
    species = "rat (Wistar, male)",
    n_subjects = 25L,
    n_studies = 1L,
    age_range = "7-11 weeks",
    weight_range = "250-300 g",
    sex_female_pct = 0,
    race_ethnicity = "not applicable",
    disease_state = "healthy (fasted 12 h prior to dosing)",
    dose_range = paste(
      "Single oral gavage suspension in water: pure rutin 75 or 100 mg/kg,",
      "or P. peruviana calyx extract 500, 750, or 1000 mg/kg equivalent to",
      "7.4, 11.1, or 14.8 mg/kg rutin (14.80 +/- 0.3 ug rutin per mg extract)"
    ),
    regions = "Colombia (Universidad Nacional de Colombia, Bogota)",
    notes = paste(
      "Fifty male Wistar rats in total were randomly assigned to 10 groups",
      "(n = 5 per group; Table 1). The five oral arms (Groups 3-4 pure rutin,",
      "Groups 8-10 extract; n = 25 rats) informed this model; the five",
      "intravenous arms (n = 25 rats) informed the companion parent model",
      "DominguezMore_2021_rutin_rat. Plasma was sampled at 0, 0.083, 0.25,",
      "0.30, 0.75, 1, 2, 3, 4, 6, 8, 10, 12, and 24 h. Neither intact rutin",
      "nor free quercetin was quantifiable after oral dosing; plasma aliquots",
      "were treated with beta-glucuronidase/arylsulfatase (120 Fishman units,",
      "pH 5.5, 37 C, 30 min) to quantify total quercetin released from",
      "quercetin-3-O-glucuronide (Q3OG) and quercetin-3-O-sulfate (Q3OS) by",
      "UHPLC-UV (260 nm, 100-10,000 ng/mL). Doses entered into the model are",
      "rutin-equivalent oral doses (ug/kg), and V is the apparent central",
      "volume (V/F, L/kg) so central / vc reproduces plasma quercetin in",
      "ng/mL. Fitted in Monolix 2019R1 (AIC 2648; validated by VPC with 1000",
      "simulations; see Sections 2.3-2.6, 3.4, Table 1, Table 3, Table 5, and",
      "Supplement Table S2)."
    )
  )

  ini({
    # ----------------------------------------------------------------------
    # Structural absorption and disposition -- Table 5, 'Fixed Effects' block
    # (reference arm: pure rutin 100 mg/kg p.o.).
    #
    # Two parallel first-order absorption sites (Figure 3b, Eqs. 9-10):
    #   depot  -> central at ka1 (lka), receiving fraction F1 (logitfrel)
    #   depot2 -> central at ka2 (lka_depot2), receiving 1 - F1 after Tlag2
    #             (ltlag, implemented via alag(depot2)).
    # Using lka / lka_depot2 rather than lka_fast / lka_slow because ka1_pop
    # (0.104 1/h) is slower than ka2_pop (0.411 1/h) in the reference arm
    # while faster in the extract arms.
    # ----------------------------------------------------------------------
    lka        <- log(0.104);              label("First-site absorption rate constant ka1 (1/h)")                 # Table 5: ka1_pop = 0.104 1/h (SE 0.0129, RSE 12.5%)
    lka_depot2 <- log(0.411);              label("Second-site absorption rate constant ka2 (1/h)")                # Table 5: ka2_pop = 0.411 1/h (SE 0.0686, RSE 16.7%)
    logitfrel  <- log(0.565 / (1 - 0.565)); label("Logit of first-site absorbed fraction F1 (unitless)")         # Table 5: F1_pop = 0.565 (SE 0.0275, RSE 4.87%); Eq. 13 logit-normal
    ltlag      <- log(3.91);               label("Delay before second absorption site starts, Tlag2 (h)")         # Table 5: Tlag2_pop = 3.91 h (SE 0.021, RSE 0.538%)

    lvc        <- log(13.2);               label("Apparent central volume of distribution V/F (L/kg)")            # Table 5: Vpop = 13.2 L/kg (SE 1.14, RSE 8.68%)
    lkel       <- log(1.42);               label("Elimination rate constant k (1/h)")                             # Table 5: kpop = 1.42 1/h (SE 0.119, RSE 8.35%)
    lk12       <- log(0.279);              label("Central-to-peripheral distribution rate constant k12 (1/h)")    # Table 5: k12_pop = 0.279 1/h (SE 0.0802, RSE 28.8%)
    lk21       <- log(0.268);              label("Peripheral-to-central distribution rate constant k21 (1/h)")    # Table 5: k21_pop = 0.268 1/h (SE 0.107, RSE 39.9%)

    # ----------------------------------------------------------------------
    # Categorical treatment-dose arm covariate effects (Table 5; Eqs. 11,
    # 14-16). All betas act additively on the log scale relative to pure
    # rutin 100 mg/kg.
    # ----------------------------------------------------------------------
    # Effects on log(ka1) -- Eq. 11
    cov_trt_rutin_75mgkg_ka    <- 0.281;   label("Pure rutin 75 mg/kg shift on log(ka1) (unitless)")    # Table 5: beta_ka1D75 = 0.281 (SE 0.167, RSE 59.6%)
    cov_trt_extract_500mgkg_ka <- 1.94;    label("Extract 500 mg/kg shift on log(ka1) (unitless)")      # Table 5: beta_ka1D500 = 1.94 (SE 0.166, RSE 8.54%)
    cov_trt_extract_750mgkg_ka <- 3.15;    label("Extract 750 mg/kg shift on log(ka1) (unitless)")      # Table 5: beta_ka1D750 = 3.15 (SE 0.176, RSE 5.59%)
    cov_trt_extract_1000mgkg_ka <- 3.77;   label("Extract 1000 mg/kg shift on log(ka1) (unitless)")     # Table 5: beta_ka1D1000 = 3.77 (SE 0.175, RSE 4.64%)

    # Effects on log(Tlag2) -- Eq. 14
    cov_trt_rutin_75mgkg_tlag    <- -0.0177; label("Pure rutin 75 mg/kg shift on log(Tlag2) (unitless)")  # Table 5: beta_Tlag2D75 = -0.0177 (SE 0.00556, RSE 31.3%)
    cov_trt_extract_500mgkg_tlag <-  0.149;  label("Extract 500 mg/kg shift on log(Tlag2) (unitless)")    # Table 5: beta_Tlag2D500 = 0.149 (SE 0.0936, RSE 63%)
    cov_trt_extract_750mgkg_tlag <- -0.695;  label("Extract 750 mg/kg shift on log(Tlag2) (unitless)")    # Table 5: beta_Tlag2D750 = -0.695 (SE 0.0595, RSE 8.56%)
    cov_trt_extract_1000mgkg_tlag <- -1.17;  label("Extract 1000 mg/kg shift on log(Tlag2) (unitless)")   # Table 5: beta_Tlag2D1000 = -1.17 (SE 0.254, RSE 21.7%)

    # Effects on log(V) -- Eq. 15
    cov_trt_rutin_75mgkg_vc    <-  0.251; label("Pure rutin 75 mg/kg shift on log(V) (unitless)")       # Table 5: beta_VD75 = 0.251 (SE 0.0951, RSE 37.8%)
    cov_trt_extract_500mgkg_vc <- -0.645; label("Extract 500 mg/kg shift on log(V) (unitless)")         # Table 5: beta_VD500 = -0.645 (SE 0.105, RSE 16.4%)
    cov_trt_extract_750mgkg_vc <-  0.245; label("Extract 750 mg/kg shift on log(V) (unitless)")         # Table 5: beta_VD750 = 0.245 (SE 0.118, RSE 48.2%)
    cov_trt_extract_1000mgkg_vc <- 1.09;  label("Extract 1000 mg/kg shift on log(V) (unitless)")        # Table 5: beta_VD1000 = 1.09 (SE 0.101, RSE 9.25%)

    # Effects on log(k) -- Eq. 16
    cov_trt_rutin_75mgkg_kel    <- -0.225; label("Pure rutin 75 mg/kg shift on log(k) (unitless)")      # Table 5: beta_kD75 = -0.225 (SE 0.0824, RSE 36.6%)
    cov_trt_extract_500mgkg_kel <- -1.3;   label("Extract 500 mg/kg shift on log(k) (unitless)")        # Table 5: beta_kD500 = -1.3 (SE 0.144, RSE 11.2%)
    cov_trt_extract_750mgkg_kel <- -2.13;  label("Extract 750 mg/kg shift on log(k) (unitless)")        # Table 5: beta_kD750 = -2.13 (SE 0.181, RSE 8.49%)
    cov_trt_extract_1000mgkg_kel <- -3.57; label("Extract 1000 mg/kg shift on log(k) (unitless)")       # Table 5: beta_kD1000 = -3.57 (SE 0.231, RSE 6.47%)

    # ----------------------------------------------------------------------
    # Inter-individual variability -- Table 5 'Standard Deviation of the
    # Random Effects' block. Tabulated Omega values are SDs and are squared
    # to variances. Although printed Eqs. 14 and 16 retain eta_Tlag2 and
    # eta_k notation, Table 5 estimates random effects only on ka1, ka2, F1,
    # and V (no Omega_Tlag2 or Omega_k was retained in the final fit; see
    # vignette Assumptions and deviations). No random-effect correlations.
    # ----------------------------------------------------------------------
    etalka        ~ 0.035721    # Table 5: 'Omega ka1' = 0.189 (SD, RSE 22.7%) -> 0.189^2
    etalka_depot2 ~ 0.055696    # Table 5: 'Omega ka2' = 0.236 (SD, RSE 23.8%) -> 0.236^2
    etalogitfrel  ~ 0.045796    # Table 5: 'Omega F1' = 0.214 (SD, RSE 36%) -> 0.214^2
    etalvc        ~ 0.00670761  # Table 5: 'Omega V' = 0.0819 (SD, RSE 18.1%) -> 0.0819^2

    # ----------------------------------------------------------------------
    # Residual error -- Table 5 'Error Model Parameters' (combined additive
    # and proportional model, Section 3.4).
    # ----------------------------------------------------------------------
    addSd  <- 8.87;   label("Additive residual error (ng/mL)")        # Table 5: a = 8.87 ng/mL (SE 2.49, RSE 28.1%)
    propSd <- 0.0457; label("Proportional residual error (fraction)") # Table 5: b = 0.0457 (SE 0.0143, RSE 31.3%)
  })

  model({
    # 1. Individual parameters (Eqs. 11-18, with final random effects per Table 5)
    ka <- exp(
      lka +
        cov_trt_rutin_75mgkg_ka    * TRT_RUTIN_75MGKG +
        cov_trt_extract_500mgkg_ka * TRT_EXTRACT_500MGKG +
        cov_trt_extract_750mgkg_ka * TRT_EXTRACT_750MGKG +
        cov_trt_extract_1000mgkg_ka * TRT_EXTRACT_1000MGKG +
        etalka
    )
    ka_depot2 <- exp(lka_depot2 + etalka_depot2)

    logitfrel_ind <- logitfrel + etalogitfrel
    frel <- expit(logitfrel_ind)

    tlag <- exp(
      ltlag +
        cov_trt_rutin_75mgkg_tlag    * TRT_RUTIN_75MGKG +
        cov_trt_extract_500mgkg_tlag * TRT_EXTRACT_500MGKG +
        cov_trt_extract_750mgkg_tlag * TRT_EXTRACT_750MGKG +
        cov_trt_extract_1000mgkg_tlag * TRT_EXTRACT_1000MGKG
    )

    vc <- exp(
      lvc +
        cov_trt_rutin_75mgkg_vc    * TRT_RUTIN_75MGKG +
        cov_trt_extract_500mgkg_vc * TRT_EXTRACT_500MGKG +
        cov_trt_extract_750mgkg_vc * TRT_EXTRACT_750MGKG +
        cov_trt_extract_1000mgkg_vc * TRT_EXTRACT_1000MGKG +
        etalvc
    )

    kel <- exp(
      lkel +
        cov_trt_rutin_75mgkg_kel    * TRT_RUTIN_75MGKG +
        cov_trt_extract_500mgkg_kel * TRT_EXTRACT_500MGKG +
        cov_trt_extract_750mgkg_kel * TRT_EXTRACT_750MGKG +
        cov_trt_extract_1000mgkg_kel * TRT_EXTRACT_1000MGKG
    )

    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # 2. Double first-order absorption + two-compartment disposition (Eqs. 9-10, Figure 3b).
    #    alag(depot2) <- tlag is mathematically identical to gating depot2 emptying
    #    with the step function delta(t - Tlag2) in Eq. 9.
    d/dt(depot)       <- -ka * depot
    d/dt(depot2)      <- -ka_depot2 * depot2
    d/dt(central)     <-  ka * depot + ka_depot2 * depot2 -
      (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    f(depot)     <- frel
    f(depot2)    <- 1 - frel
    alag(depot2) <- tlag

    # 3. Observation: rutin-equivalent oral dose in ug/kg and apparent vc in L/kg
    #    yield plasma quercetin (from deconjugated Q3OG + Q3OS) in ug/L = ng/mL.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
