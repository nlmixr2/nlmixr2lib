Sato_2025_dexmedetomidine_rat <- function() {
  description <- paste(
    "Preclinical (rat). Two-compartment population PK model for intravenous",
    "bolus dexmedetomidine in anaesthetised male Sprague-Dawley rats with or",
    "without extracorporeal membrane oxygenation (ECMO) (Sato 2025). The only",
    "retained covariate is a binary ECMO indicator that multiplies clearance",
    "by 0.29 (approximately 71% lower clearance on ECMO); central volume,",
    "peripheral volume, and intercompartmental clearance are shared by both",
    "groups. Parameters are absolute (L, L/h) for 400-450 g rats, not per",
    "kilogram."
  )
  reference <- paste(
    "Sato Y, Mothoishi E, Kakuba R, Nagatsuka Y, Abe T, Fujii Y.",
    "Pharmacokinetics of Dexmedetomidine in an In Vitro Circuit Model and",
    "In Vivo Extracorporeal Membrane Oxygenation Rat Model.",
    "Cureus. 2025;17(4):e82165. doi:10.7759/cureus.82165.",
    sep = " "
  )
  vignette <- "Sato_2025_dexmedetomidine_rat"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  covariateData <- list(
    ECMO_STATUS = list(
      description = "Binary indicator: 1 = rat on veno-arterial ECMO, 0 = sham-operated control",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Source covariate 'dic (ECMO)' (Methods, Pharmacokinetics analysis): a",
        "dichotomous 0/1 subject-level indicator. The ECMO circuit drained the",
        "right external jugular vein and returned blood via the left common",
        "carotid artery (veno-arterial configuration) through a polyvinyl",
        "chloride circuit, polypropylene small animal membrane oxygenator",
        "(0.033 m^2), and roller pump primed with 7 mL saline plus 1 mL",
        "(1000 IU) heparin at a target flow of 60-70 mL/kg/min (Methods,",
        "Anesthesia, surgical preparation, and ECMO; Experimental design).",
        "Dexmedetomidine (20 ug/kg IV bolus) was given 2 min before ECMO",
        "initiation and the first sample (2 min) was drawn before ECMO started;",
        "the paper treats the indicator as constant per rat, and so does this",
        "model. Effect: CL = theta_CL * 0.29^ECMO_STATUS."
      ),
      source_name = "dic (ECMO)"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "dexmedetomidine",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "dexmedetomidine",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "14-16 weeks",
    weight_range = "400-450 g",
    sex_female_pct = 0,
    disease_state = paste(
      "Healthy adult male rats under isoflurane anaesthesia and mechanical",
      "ventilation; 3 on veno-arterial ECMO and 3 sham-operated controls"
    ),
    dose_range = "Dexmedetomidine 20 ug/kg single IV bolus",
    regions = "Japan (Fukuyama University; Niigata University of Health and Welfare)",
    notes = paste(
      "Methods, Experimental design and Results, Pharmacokinetic analysis: 6",
      "male Sprague-Dawley rats (3 ECMO, 3 sham) contributed 48 plasma samples",
      "at 8 time points: 2 min after DEX bolus before ECMO initiation and 5,",
      "15, 30, 45, 60, 120, and 180 min after ECMO initiation (Figure 1).",
      "LC-MS/MS assay, linear range 1-100 ng/mL, intra-/inter-day variability",
      "<10%. Fitted in NONMEM 7.5.1. Haemodynamics (PaO2, PaCO2, BP, HR, pH,",
      "Hb) before and during ECMO are reported in Table 1."
    )
  )

  ini({
    # Typical values, Table 3 (final model, 'Mean' column). Absolute volumes
    # and clearances for 400-450 g rats; no body-weight scaling.
    lcl <- log(1.15); label("Clearance CL in sham rats (L/h)") # Table 3: theta CL Sham = 1.15 L/hr (RSE 54.0%)
    lvc <- log(0.93); label("Central volume V1 (L)") # Table 3: theta V1 = 0.93 L (RSE 22.8%)
    lvp <- log(2.33); label("Peripheral volume V2 (L)") # Table 3: theta V2 = 2.33 L (RSE 20.8%)
    lq <- log(5.32); label("Intercompartmental clearance Q (L/h)") # Table 3: theta Q = 5.32 L/hr (RSE 15.4%)

    # Power-of-indicator ECMO multiplier on CL: the printed equation
    # theta_i = theta_pop * dic * exp(eta) is read as theta_pop * dic^ECMO.
    # Table 3 also prints theta CL ECMO = 0.34 L/hr (RSE 201.8%), vs
    # 1.15 * 0.29 = 0.3335 L/h (1.9% rounding difference).
    cov_ecmo_status_cl <- 0.29; label("Multiplicative factor on CL for ECMO_STATUS = 1 (unitless)") # Table 3: ECMO = 0.29 (RSE 262.9%)

    # IIV reported as CV%; omega^2 = log(CV^2 + 1) for the exponential model.
    etalcl ~ 0.035464 # Table 3: omega CL = 19.0 CV% (RSE 71.8%) -> log(0.19^2 + 1)
    etalvc ~ 0.000676 # Table 3: omega V1 = 2.6 CV% (RSE 65.6%) -> log(0.026^2 + 1)

    # Combined additive + proportional residual error per Table 3 (both terms
    # estimated with RSEs; Results prose says 'proportional error').
    addSd <- 0.15; label("Additive residual error (ng/mL)") # Table 3: Additive = 0.15 ng/mL (RSE 53.2%)
    propSd <- 0.129; label("Proportional residual error (fraction)") # Table 3: Proportional = 12.9% (RSE 74.1%)
  })
  model({
    cl <- exp(lcl + etalcl) * cov_ecmo_status_cl^ECMO_STATUS
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in ug, volumes in L -> ug/L = ng/mL.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
