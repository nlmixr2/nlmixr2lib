Gilliot_2022_tranexamicAcid <- function() {
  description <- "Two-compartment population PK model for intravenous tranexamic acid in parturients with active postpartum hemorrhage during cesarean delivery, with parallel first-order urinary and non-urinary elimination from the central compartment, an exponential effect of Cockcroft-Gault creatinine clearance on clearance, a power effect of pre-pregnancy body weight on central volume, and a cumulative urine compartment for the urinary concentrations"
  reference <- paste(
    "Gilliot S, Ducloy-Bouthors AS, Loingeville F, Hennart B, Allorge D,",
    "Lebuffe G, Odou P. Pharmacokinetics of Curative Tranexamic Acid in",
    "Parturients Undergoing Cesarean Delivery. Pharmaceutics.",
    "2022;14(3):578. doi:10.3390/pharmaceutics14030578",
    sep = " "
  )
  vignette <- "Gilliot_2022_tranexamicAcid"
  units <- list(time = "min", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "tranexamic acid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tranexamic acid", units = "mg", specimen = "plasma", verified = TRUE),
    urine = list(analyte = "tranexamic acid", units = "mg", specimen = "urine", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight BEFORE pregnancy (pre-pregnancy body weight), not the weight at delivery",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Gilliot 2022 'BWbef'. Enters V1 as (WT / 70)^1.41 (Table 3 model C,",
        "Table 4, Section 3.4 final equations). The pre-pregnancy weight beat",
        "the weight measured at delivery ('BW') on BICc and condition index",
        "(Table 3), so supply the pre-pregnancy value here; the weight at",
        "delivery averaged about 11 kg higher in this cohort (Table 1: 84.3",
        "versus 73.2 kg in the 0.5 g arm, 83.0 versus 72 kg in the 1 g arm).",
        "Same convention as Chou_2021_pfos_human_gestational_pbpk.R, where WT",
        "also carries the pre-pregnancy weight."
      ),
      source_name = "BWbef"
    ),
    CRCL = list(
      description = "Cockcroft-Gault estimated creatinine clearance computed with the pre-pregnancy body weight, raw mL/min (not BSA-normalised)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Gilliot 2022 'eClcr'. Appendix A Table A1: eClcr = 0.85 x (140 - Age)",
        "x BWbef / (SCr x 72), SCr in mg/dL. Enters CL UNCENTRED as",
        "exp(0.0039 x CRCL) (Table 3 model B, Table 4); the 150 mL/min typical",
        "value in the Abstract is only a reporting anchor. Table 1 means 150.5",
        "(SD 64.5) and 143.4 (SD 53.2) mL/min in the 0.5 g and 1 g arms."
      ),
      source_name = "eClcr"
    ),
    URINE_VOL_INTERVAL = list(
      description = "Urine volume collected in the urine collection interval containing the current urinary observation",
      units = "mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Observation-equation divisor only (Curine = urine amount in the",
        "collection interval / collected volume). Gilliot 2022 fitted urinary",
        "concentrations (Figure 5 E-F, mg/L) from two urine collections within",
        "6 h of the dose but does not print how the predicted concentration",
        "was formed; the amount / volume form follows",
        "ButraguenoLaiseca_2024_meropenem.R and Trang_2021_vaborbactam.R.",
        "Reset the urine state at each collection boundary (evid = 5, amt = 0,",
        "cmt = 'urine'). Not needed for plasma-only simulation; any positive",
        "value may then be supplied."
      ),
      source_name = "urine volume"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 79L,
    n_studies = 1L,
    age_range = "Table 1 mean (SD) 34 (5) years in the 0.5 g arm and 33 (4) years in the 1 g arm",
    weight_range = "Pre-pregnancy body weight mean (SD) 73.2 (21.1) kg (0.5 g arm) and 72 (17) kg (1 g arm); weight at delivery 84.3 (18.6) and 83.0 (15.2) kg",
    sex_female_pct = 100,
    disease_state = paste(
      "Parturients undergoing cesarean delivery (before or during labour)",
      "with active postpartum hemorrhage above 800 mL at inclusion (mean",
      "bleeding volume 1091 and 1163 mL in the two arms), enrolled in the",
      "PK sub-study of the TRACES randomised trial (NCT02797119)."
    ),
    dose_range = paste(
      "Single intravenous tranexamic acid dose of 0.5 g (n = 34) or 1 g",
      "(n = 45) injected over 1 min; a rescue dose of 0.5 g or 1 g was given",
      "to 8 patients when total blood loss exceeded 1500 mL (Appendix C)."
    ),
    regions = "France (Lille, Paris Louis Mourier and Paris Trousseau centres)",
    renal_function = "Cockcroft-Gault eClcr with pre-pregnancy weight mean (SD) 150.5 (64.5) and 143.4 (53.2) mL/min",
    notes = paste(
      "Final covariate model built on 315 plasma and 147 urine concentrations",
      "from 79 of the 84 PK sub-study patients (the 5 excluded lacked weight",
      "or serum creatinine). Plasma sampled at 15, 30, 60, 120, 180 and 360",
      "min; two urine collections within 6 h. LC-MS/MS assay, 5-200 mg/L.",
      "Monolix 2020R1 SAEM; 500-run bootstrap."
    )
  )

  ini({
    # Structural parameters -- Gilliot 2022 Table 4 (final model C, original
    # dataset, Monolix estimates). Time in minutes.
    lcl <- log(0.077)
    label("Clearance at CRCL = 0 (uncentred intercept of the exponential CRCL effect) (L/min)") # Table 4, 'thetaCL (L/min)' = 0.077 (RSE 7.3%)
    lvc <- log(9.25)
    label("Central volume of distribution at a 70 kg pre-pregnancy weight (L)") # Table 4, 'thetaV1 (L)' = 9.25 (RSE 12.0%)
    lq <- log(0.32)
    label("Intercompartmental clearance (L/min)") # Table 4, 'thetaQ (L/min)' = 0.32 (RSE 15.3%)
    lvp <- log(9.49)
    label("Peripheral volume of distribution (L)") # Table 4, 'thetaV2 (L)' = 9.49 (RSE 5.1%)
    lfe <- log(0.54)
    label("Fraction of clearance excreted unchanged in urine, purine (fraction)") # Table 4, 'thetapurine' = 0.54 (RSE 7.0%)

    # Covariate effects -- Table 3 model C and Table 4.
    cov_crcl_cl <- 0.0039
    label("Exponential coefficient of CRCL on CL, log(CL) += cov_crcl_cl * CRCL (1/(mL/min))") # Table 4, 'betaCL' = 0.0039 (RSE 11.8%)
    cov_wt_vc <- 1.41
    label("Power exponent of pre-pregnancy body weight (WT/70) on V1 (unitless)") # Table 4, 'betaV1' = 1.41 (RSE 25.8%)

    # IIV -- Table 4 'omega (%)' rows. Monolix reports omega as the SD of the
    # log-normal random effect (the bootstrap column prints the same quantity
    # as a fraction, e.g. omegaCL 20% vs 0.19), so variance = (omega/100)^2.
    etalcl ~ 0.04 # Table 4, 'omegaCL (%)' = 20 (RSE 11.2%); 0.20^2
    etalvc ~ 0.3481 # Table 4, 'omegaV1 (%)' = 59 (RSE 14.1%); 0.59^2
    etalq ~ 0.4489 # Table 4, 'omegaQ (%)' = 67 (RSE 18.8%); 0.67^2
    etalvp ~ 0.0169 # Table 4, 'omegaV2 (%)' = 13 (RSE 31.9%); 0.13^2
    etalfe ~ 0.2116 # Table 4, 'omegapurine (%)' = 46 (RSE 11.9%); 0.46^2

    # Residual error -- Section 3.3 Eq. (3) (plasma, combined
    # sqrt(a1^2 + b1^2 f^2)) and Eq. (4) (urine, proportional b2 f).
    addSd <- 0.44
    label("Plasma additive residual SD, a1 (mg/L)") # Table 4, 'a1' = 0.44 (RSE 33.0%)
    propSd <- 0.15
    label("Plasma proportional residual SD, b1 (fraction)") # Table 4, 'b1' = 0.15 (RSE 6.8%)
    propSd_Curine <- 0.52
    label("Urine proportional residual SD, b2 (fraction)") # Table 4, 'b2' = 0.52 (RSE 7.9%)
  })

  model({
    # Individual PK parameters (Section 3.4 final equations):
    #   CL_i = 0.077 * exp(0.0039 * eClcr), V1_i = 9.25 * (BWbef / 70)^1.41
    cl <- exp(lcl + cov_crcl_cl * CRCL + etalcl)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    # Log-normal on purine, as the Methods state for every parameter; this
    # lets a small share of simulated subjects exceed 1 (see vignette).
    fe <- exp(lfe + etalfe)

    # Micro-constants. Total elimination from V1 is CL/V1; the urinary arm
    # is k_urine = purine * CL / V1 (Section 2.5) and the rest is non-urinary.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(urine) <- fe * kel * central

    # Observations. Urine concentration = amount excreted in the collection
    # interval / collected volume (mL to L; guarded against a zero volume).
    Cc <- central / vc
    urine_volume <- max(URINE_VOL_INTERVAL / 1000, 0.001)
    Curine <- urine / urine_volume

    Cc ~ add(addSd) + prop(propSd) + combined2()
    Curine ~ prop(propSd_Curine)
  })
}
