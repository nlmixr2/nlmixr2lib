Otto_2023_copeptin <- function() {
  description <- "Semimechanistic one-compartment turnover model of plasma copeptin (surrogate for arginine vasopressin) in children with type 1 diabetes during intravenous rehydration for diabetic ketoacidosis (Otto 2023, Copeptin Model 3). Copeptin secretion is stimulated exponentially by the difference between the linearly interpolated observed plasma osmolality and an individual reference osmolality; the stimulation slope switches to zero once the calculated fluid deficit (derived from body weight, DKA severity and the protocol rehydration regimen) reaches 0%. Distribution volume is the individual extracellular fluid volume from weight and height; the turnover half-life is fixed to 0.1 h. Solve with covsInterpolation = 'linear' so OSMOLALITY is interpolated between samples as in the published model."
  reference <- paste(
    "Otto ME, Burckhardt MA, Szinnai G, Pfister M, Gotta V.",
    "Semimechanistic modeling of copeptin and aldosterone kinetics and dynamics",
    "in response to rehydration treatment for diabetic ketoacidosis in children.",
    "CPT Pharmacometrics Syst Pharmacol. 2023;12(2):207-220.",
    "doi:10.1002/psp4.12891.",
    sep = " "
  )
  vignette <- "Otto_2023_dka_water_hormones"
  units <- list(time = "h", dosing = "none", concentration = "pmol/L")

  # The exponential osmolality slope is this paper's own driver coefficient.
  paper_specific_parameters <- c("lbeta_osmolality")

  compartmentData <- list(
    central = list(
      analyte = "copeptin",
      units = "pmol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at admission",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Scales the extracellular-fluid distribution volume (Eq. 6) and sets the protocol rehydration volumes used to calculate the fluid deficit (Eq. 1; Appendix S1 $PK).",
      source_name = "WGHT"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Enters the extracellular-fluid volume ECF = 0.0215 * WT^0.647 * HT^0.724 (Eq. 6). One missing height was imputed from WHO growth charts in the source analysis.",
      source_name = "HGHT"
    ),
    OSMOLALITY = list(
      description = "Observed plasma osmolality",
      units = "mOsm/kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. The published model interpolates observed osmolality linearly between samples (an ODE with slope (OSM_i - OSM_(i-1)) / (t_i - t_(i-1)) in Appendix S1); reproduce that with rxSolve(..., covsInterpolation = 'linear'). The value on the time-zero record is the first observed osmolality (source column OSMf) and sets the initial steady state.",
      source_name = "OSM"
    ),
    DIS_DKA_MOD = list(
      description = "Moderate diabetic ketoacidosis at presentation (pH 7.1-7.2)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (mild DKA when DIS_DKA_SEV is also 0)",
      notes = "Source column DKA = 2. Sets the starting fluid deficit to 6% (Appendix S1 code; the Methods text says 6.5%).",
      source_name = "DKA"
    ),
    DIS_DKA_SEV = list(
      description = "Severe diabetic ketoacidosis at presentation (pH < 7.1)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (mild DKA when DIS_DKA_MOD is also 0)",
      notes = "Source column DKA = 3. Sets the starting fluid deficit to 8.5%; mild DKA (both indicators 0) starts at 5%.",
      source_name = "DKA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 28L,
    n_studies = 1L,
    n_observations = 299L,
    age_range = "1-18 years (inclusion criterion)",
    age_median = "11.5 years (IQR 8-14)",
    weight_median = "35.5 kg (IQR 32.0-50.5)",
    disease_state = "Type 1 diabetes treated with intravenous rehydration and insulin for diabetic ketoacidosis (mild / moderate / severe: 3 / 13 / 12 patients); 20 of 28 (71.4%) newly diagnosed.",
    dose_range = "No drug administered; intravenous rehydration per hospital DKA protocol (10 mL/kg over the first hour, then maintenance plus deficit over 48 h).",
    regions = "Switzerland (University Children's Hospital Basel), Australia (Perth Children's Hospital)",
    notes = "Prospective observational multicentre study 2015-2019; copeptin and osmolality sampled 0-72 h after start of rehydration (Otto 2023 Results, 'Patient characteristics and measurements')."
  )

  ini({
    lthalf <- fixed(log(0.1)); label("Copeptin turnover half-life (h)") # Table 1 CM3 't1/2 = 0.1 FIX'; Appendix S1 THETA(1) (0.1) FIX
    lkin <- log(783); label("Copeptin secretion rate at reference osmolality (pmol/h)") # Table 1 CM3 'kin = 783 [12]'; Appendix S1 THETA(2)
    lbeta_osmolality <- log(0.0461); label("Exponential slope of osmolality on copeptin secretion ((mosm/kg)^-1)") # Table 1 CM3 'beta = 0.0461 [16]'; Appendix S1 THETA(3)
    losmolality_ref <- log(285); label("Individual reference plasma osmolality (mosm/kg)") # Table 1 CM3 'Osmref = 285 [1]'; Appendix S1 THETA(4)

    etalkin ~ 0.304 # Appendix S1 $OMEGA 2 = 0.304 (Table 1 CM3 IIV 60% CV)
    etalbeta_osmolality ~ 0.446 # Appendix S1 $OMEGA 3 = 0.446 (Table 1 CM3 IIV 75% CV)
    etalosmolality_ref ~ 0.00095 # Appendix S1 $OMEGA 4 = 0.00095 (Table 1 CM3 IIV 3% CV)

    propSd <- 0.38; label("Proportional residual error (fraction)") # Table 1 CM3 'Residual error 38% CV' (square root of the residual variance)
  })
  model({
    # Calculated fluid deficit (%), Eq. 1 as coded in Appendix S1 $PK.
    # Starting deficit by DKA severity: 5 (mild), 6 (moderate), 8.5 (severe).
    deficit_start <- 5 + 1 * DIS_DKA_MOD + 3.5 * DIS_DKA_SEV
    # Holliday-Segar daily maintenance fluid (mL/day), capped at 2500 mL/day.
    if (WT <= 10) {
      maintenance_day <- 100 * WT
    } else if (WT <= 20) {
      maintenance_day <- 1000 + 50 * (WT - 10)
    } else if (WT <= 50) {
      maintenance_day <- 1500 + 20 * (WT - 20)
    } else {
      maintenance_day <- 2500
    }
    # 10 mL/kg in the first hour, then two days of maintenance plus the
    # deficit (less the first-hour volume) evenly over the next 48 h (mL).
    volume_first_hour <- 10 * WT
    volume_next_48h <- 2 * maintenance_day + deficit_start / 100 * WT * 1000 - volume_first_hour
    if (t <= 1) {
      fluid_infused <- volume_first_hour * t
    } else {
      fluid_infused <- volume_first_hour + volume_next_48h / 48 * (t - 1)
    }
    fluid_deficit <- deficit_start - fluid_infused / 1000 / WT * 100
    if (fluid_deficit < 0) {
      fluid_deficit <- 0
    }

    kout <- log(2) / exp(lthalf)
    kin <- exp(lkin + etalkin)
    beta_osmolality <- exp(lbeta_osmolality + etalbeta_osmolality)
    osmolality_ref <- exp(losmolality_ref + etalosmolality_ref)
    # Extracellular fluid volume (L), Eq. 6.
    vc <- 0.0215 * WT^0.647 * HT^0.724

    # CM3: the osmolality slope is zero once the fluid deficit is corrected.
    beta_active <- beta_osmolality * (fluid_deficit > 0)
    kin_t <- kin * exp(beta_active * (OSMOLALITY - osmolality_ref))

    central(0) <- kin_t / kout
    d/dt(central) <- kin_t - kout * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
