Otto_2023_aldosterone <- function() {
  description <- "Semimechanistic extended turnover model of plasma aldosterone in children with type 1 diabetes during intravenous rehydration for diabetic ketoacidosis (Otto 2023, Aldosterone Model 2). The calculated fluid deficit (derived from body weight, DKA severity and the protocol rehydration regimen) stimulates exponentially the production of a unitless upstream signal with slow turnover (estimated half-life 15.7 h, possibly CYP11B2 expression); aldosterone secretion is proportional to the relative signal amount. Aldosterone half-life (1.4 h), reference secretion rate (5049.1 pmol/h) and volume (1.11 L/kg) are fixed; both pools start at the steady state implied by the starting fluid deficit."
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

  # `signal` is the latent upstream turnover pool of Figure 2b (relative to
  # its normovolaemic level of 1); the two parameters below are this paper's
  # own coefficients for it.
  paper_specific_compartments <- c("signal")
  paper_specific_parameters <- c("lthalf_signal", "lbeta_fluid_deficit")

  compartmentData <- list(
    signal = list(
      analyte = "upstream aldosterone-secretion signal (relative amount)",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    ),
    central = list(
      analyte = "aldosterone",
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
      notes = "Time-fixed. Scales the aldosterone volume (1.11 L/kg) and sets the protocol rehydration volumes used to calculate the fluid deficit (Eq. 1; Appendix S1 $PK).",
      source_name = "WGHT"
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
    n_subjects = 20L,
    n_studies = 1L,
    n_observations = 92L,
    age_range = "1-18 years (inclusion criterion)",
    age_median = "12 years (IQR 9.8-14)",
    weight_median = "36 kg (IQR 33-49)",
    disease_state = "Type 1 diabetes treated with intravenous rehydration and insulin for diabetic ketoacidosis (mild / moderate / severe: 1 / 9 / 10 patients); 14 of 20 (70%) newly diagnosed.",
    dose_range = "No drug administered; intravenous rehydration per hospital DKA protocol (10 mL/kg over the first hour, then maintenance plus deficit over 48 h).",
    regions = "Switzerland (University Children's Hospital Basel), Australia (Perth Children's Hospital)",
    notes = "Subset of the 28-patient copeptin cohort with aldosterone measurements (5-6 per patient, 0-72 h after start of rehydration; Otto 2023 Results, 'Patient characteristics and measurements')."
  )

  ini({
    lthalf_signal <- log(15.7); label("Upstream signal turnover half-life (h)") # Table 2 AM2 'Signal t1/2 = 15.7 [13]'; Appendix S1 THETA(1)
    lbeta_fluid_deficit <- log(0.441); label("Exponential slope of fluid deficit on signal production (%^-1)") # Table 2 AM2 'beta = 0.441 [5]'; Appendix S1 THETA(2)
    lthalf <- fixed(log(1.4)); label("Aldosterone turnover half-life (h)") # Table 2 AM2 'Aldosterone t1/2 = 1.4 FIX'; Appendix S1 THETA(3)
    lkin <- fixed(log(5049.1)); label("Reference aldosterone secretion rate (pmol/h)") # Table 2 AM2 'Aldosterone kin = 5049.1 FIX'
    lvc <- fixed(log(1.11)); label("Aldosterone volume of distribution per kg body weight (L/kg)") # Table 2 AM2 'Vd = 1.11 FIX'; Appendix S1 THETA(5)

    etalthalf_signal ~ 0.2476 # Table 2 AM2 IIV 53% CV; log(1 + 0.53^2)
    etalbeta_fluid_deficit ~ 0.03189 # Table 2 AM2 IIV 18% CV; log(1 + 0.18^2)

    propSd <- 0.36; label("Proportional residual error (fraction)") # Table 2 AM2 'Residual error 36% CV' (square root of the residual variance)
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

    thalf_signal <- exp(lthalf_signal + etalthalf_signal)
    beta_fluid_deficit <- exp(lbeta_fluid_deficit + etalbeta_fluid_deficit)
    kout_signal <- log(2) / thalf_signal
    kout <- log(2) / exp(lthalf)
    kin <- exp(lkin)
    vc <- exp(lvc) * WT

    # Signal production equals its loss in the normovolaemic state (signal = 1).
    signal(0) <- exp(beta_fluid_deficit * deficit_start)
    d/dt(signal) <- kout_signal * exp(beta_fluid_deficit * fluid_deficit) - kout_signal * signal
    central(0) <- kin * exp(beta_fluid_deficit * deficit_start) / kout
    d/dt(central) <- kin * signal - kout * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
