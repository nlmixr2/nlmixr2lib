RoshanNS_2024_vancomycin <- function() {
  description <- "One-compartment IV-infusion population PK model for vancomycin in critically ill children aged 2 months to 15 years (Roshan N.S. 2024), fitted in Monolix to day-3 trough and peak concentrations from a randomized trial of continuous versus intermittent infusion of 60 mg/kg/day. Clearance and volume are per kilogram of body weight (applied linearly to WT), and typical clearance is exp(0.48) = 1.62-fold higher under intermittent (6-hourly 1 h) infusion than under continuous infusion."
  reference <- "Roshan N.S. B, Mirrahimi B, Najmeddin F, Ahmadizadeh SN, Behzad A, Hashemi SM, Alemzadeh M, Taherpour N. Comparison of the Areas Under the Curve of Vancomycin Continuous vs. Intermittent Infusion in Critically Ill Pediatrics: A Randomized Clinical Trial. Iran J Pharm Res. 2024;23(1):e145933. doi:10.5812/ijpr-145933"
  vignette <- "RoshanNS_2024_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 3 reports V-pop in L/kg and Cl-pop in L/h/kg, and Methods 3.10 defines the dose as 'per kilogram', so both parameters are multiplied by WT with an exponent of 1 (a normalisation, not an estimated covariate effect). Weight was also screened by SAMBA as a covariate on top of this normalisation and not retained (Results 4.5; Figure 2 shows no trend of log(Cl) in L/h/kg with weight). Table 1: mean 13.19 +/- 10.50 kg; inclusion required < 67 kg.",
      source_name = "weight"
    ),
    REGIMEN_CONTINF = list(
      description = "Continuous intravenous infusion (1) versus intermittent 1 h infusion every 6 h (0)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "The paper's covariate is the reverse indicator '[route = IIV]' (intermittent infusion of vancomycin), so [route = IIV] = 1 - REGIMEN_CONTINF and the typical-value Cl-pop = 0.11 L/h/kg is that of continuous infusion (Table 3 footnote: log(Cl) = log(Cl-pop) + beta-Cl-route-IIV*[route = IIV] + eta-Cl; Figure 2 route panel: median log(Cl) about -2.23 for CIV and -1.68 for IIV). Randomised per subject and time-fixed. Continuous arm: 15 mg/kg loading dose over 1 h then 60 mg/kg/day by continuous infusion; intermittent arm: 15 mg/kg every 6 h, each over 1 h (Methods 3.5).",
      source_name = "route"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age - screened but not retained",
      units = "years",
      type = "continuous",
      notes = "Screened by SAMBA automatic covariate building on Cl and V and not retained (Results 4.5; Figure 2). Table 1: mean 38.96 +/- 43.85 months."
    ),
    CRCL = list(
      description = "Glomerular filtration rate (Schwartz, Jaffe creatinine) - screened but not retained",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Screened by SAMBA on Cl and V and not retained (Results 4.5; Figure 2). Inclusion required GFR >= 50 mL/min/1.73 m^2 by the Schwartz (Jaffe) equation (Methods 3.2); Table 2: mean 96.02 +/- 39.52."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 68L,
    n_studies = 1L,
    age_range = "2 months to 15 years (inclusion criterion)",
    age_mean = "38.96 +/- 43.85 months (26 of 68 younger than one year)",
    weight_range = "< 67 kg (inclusion criterion)",
    weight_mean = "13.19 +/- 10.50 kg",
    sex_female_pct = 36.76,
    race_ethnicity = "Not reported (single centre, Tehran, Iran)",
    disease_state = "Critically ill children in a paediatric intensive care unit receiving vancomycin for proven or suspected MRSA infection, with GFR >= 50 mL/min/1.73 m^2 and central venous access; 64.7% mechanically ventilated, 29.9% in-hospital mortality",
    dose_range = "60 mg/kg/day IV: continuous arm 15 mg/kg loading dose over 1 h then 60 mg/kg/day by continuous infusion (n = 33); intermittent arm 15 mg/kg every 6 h infused over 1 h (n = 35)",
    regions = "Iran (Mofid Children's Hospital PICU, Tehran)",
    renal_function = "Schwartz GFR 96.02 +/- 39.52 mL/min/1.73 m^2",
    n_concentrations = 136L,
    notes = "Double-blind randomized trial, August 2022 to March 2023 (IRCT20120415009475N12). Demographics from Table 1; GFR from Table 2. Two samples per patient on day 3 (48-72 h): a trough 30 min before an infusion and a sample 1.5 h after the infusion start. Monolix 2023R1 SAEM; covariates selected by SAMBA on BICc."
  )

  ini({
    # Table 3 'Estimates of Pharmacokinetic Parameters of the Final Model'.
    # Per-kilogram typical values for continuous infusion (the reference
    # level of the route covariate).
    lvc <- log(0.88); label("Central volume per kg body weight (L/kg)") # Table 3: V-pop = 0.88 L/kg (SE 0.096, RSE 10.8%)
    lcl <- log(0.11); label("Clearance per kg body weight, continuous infusion (L/h/kg)") # Table 3: Cl-pop = 0.11 L/h/kg (SE 0.0074, RSE 7.04%)
    cov_intinf_cl <- 0.48; label("Shift in log(CL) for intermittent vs continuous infusion (unitless)") # Table 3: Beta-Cl-route-IIV = 0.48 (SE 0.097, RSE 20.4%)

    # Table 3 reports the SD of the random effects on the log scale
    # (omega 0.33 -> CV 33.96% and 34.31%); variance = 0.33^2.
    etalvc ~ 0.1089 # Table 3: Omega-V = 0.33 (CV 33.96%)
    etalcl ~ 0.1089 # Table 3: Omega-Cl = 0.33 (CV 34.31%)

    # Monolix proportional error model y = f + b*f*e.
    propSd <- 0.28; label("Proportional residual error (fraction)") # Table 3: error model parameter b = 0.28 (SE 0.032, RSE 11.5%)
  })
  model({
    # Paper's covariate coding: [route = IIV] = 1 for intermittent infusion.
    intinf <- 1 - REGIMEN_CONTINF

    # Table 3 footnote: log(V) = log(V-pop) + eta-V;
    # log(Cl) = log(Cl-pop) + beta-Cl-route-IIV*[route = IIV] + eta-Cl.
    # Per-kg parameters are scaled to the individual by body weight.
    vc <- exp(lvc + etalvc) * WT
    cl <- exp(lcl + cov_intinf_cl * intinf + etalcl) * WT

    kel <- cl / vc

    d/dt(central) <- -kel * central

    # Dose in mg, vc in L -> mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
