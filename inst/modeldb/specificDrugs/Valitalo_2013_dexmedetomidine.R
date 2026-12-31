Valitalo_2013_dexmedetomidine <- function() {
  description <- "One-compartment population PK model for prolonged intravenous dexmedetomidine infusion (up to 14 days) in mechanically ventilated adult ICU patients (Valitalo 2013), pooled from three Orion Pharma phase III sedation trials (527 patients, 2,144 sparse samples). Covariates (weight, age, creatinine clearance, AST, ALT, bilirubin, albumin) were handled with a full random-effects covariate model (FREM) whose covariate variances and between-covariate correlations are not published, so no covariate effect is encoded; the IIV is the FREM marginal variability on CL and V with their reported correlation. Combined additive and proportional residual error. Final model fitted with outlier concentrations (> 30 ng/mL) excluded."
  reference <- paste(
    "Valitalo PAJ, Ahtola-Satila T, Wighton A, Sarapohja T, Pohjanjousi P, Garratt C.",
    "Population pharmacokinetics of dexmedetomidine in critically ill patients.",
    "Clin Drug Investig. 2013;33(8):579-587.",
    "doi:10.1007/s40261-013-0101-1.",
    sep = " "
  )
  vignette <- "Valitalo_2013_dexmedetomidine"
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ng/mL"
  )

  compartmentData <- list(
    central = list(analyte = "dexmedetomidine", units = "ug", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  # Valitalo 2013 quantified the covariates with a full random-effects
  # covariate model (FREM; Methods, Karlsson PAGE 2012): each covariate was a
  # log-normally distributed observation with its own random effect, and the
  # parameter-covariate relationships live in the full covariance matrix.
  # Only the parameter-covariate correlations (Table 3) are published -- the
  # covariate variances and the between-covariate correlations are not -- so
  # the conditional covariate effects cannot be rebuilt and none is encoded.
  # The one-at-a-time power-model fits of Table 4 were a verification step
  # (QRPEM, base model without IIV covariances), not the final model; they
  # are recorded in the notes below.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "FREM correlation with eta(CL) 31% (95% CI 13 to 48), the strongest relationship; with eta(V) 13% (-20 to 47) (Table 3). One-at-a-time power fit: CL = 36.6 x (WT/70)^0.76 L/h (p < 0.001), IIV on CL 55.9% after inclusion; 2.5th-97.5th percentile 48-130 kg -> CL 27-59 L/h (Table 4). Mean (SD) 80.1 (20) kg (Table 1)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "FREM correlation with eta(CL) -7.7% (95% CI -22 to 6.3); with eta(V) 9.5% (-44 to 63) (Table 3). Mean (SD) 62.2 (15) years (Table 1)."
    ),
    CRCL = list(
      description = "Baseline creatinine clearance by Cockcroft-Gault (raw mL/min, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Cockcroft-Gault (Methods ref. 18), absolute mL/min. FREM correlation with eta(CL) 8.2% (95% CI -13 to 29); with eta(V) -8.1% (-39 to 23) (Table 3). Mean (SD) 58.5 (38) mL/min (Table 1)."
    ),
    AST = list(
      description = "Baseline aspartate aminotransferase",
      units = "IU/L",
      type = "continuous",
      reference_category = NULL,
      notes = "FREM correlation with eta(CL) -12% (95% CI -25 to -0.15); with eta(V) -0.13% (-19 to 19) (Table 3). One-at-a-time power fit: CL = 40.3 x (AST/41)^-0.067 L/h (p < 0.01), IIV on CL 58.4% after inclusion; 11-1020 IU/L -> CL 32-44 L/h (Table 4). Mean (SD) 163.5 (572) IU/L (Table 1)."
    ),
    ALT = list(
      description = "Baseline alanine aminotransferase",
      units = "IU/L",
      type = "continuous",
      reference_category = NULL,
      notes = "FREM correlation with eta(CL) -8.5% (95% CI -22 to 5.4); with eta(V) -5.1% (-27 to 17) (Table 3). Mean (SD) 101.0 (303) IU/L (Table 1)."
    ),
    TBILI = list(
      description = "Baseline total bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "FREM correlation with eta(CL) -11% (95% CI -33 to 10); with eta(V) 12% (-18 to 41) (Table 3). One-at-a-time power fit: CL = 39.8 x (BIL/9)^-0.091 L/h (p < 0.05), IIV on CL 58.4% after inclusion; 2-55 umol/L -> CL 34-46 L/h (Table 4). Mean (SD) 13.1 (13) umol/L (Table 1)."
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "FREM correlation with eta(CL) -8.5% (95% CI -26 to 9.4); with eta(V) -13% (-31 to 5.7), the only V correlation with RSE < 100% (Table 3, Results). One-at-a-time power fit: V = 91 x (ALB/23)^-0.49 L (p < 0.001), IIV on V 52.7% after inclusion; 11-36 g/L -> V 130-73 L (Table 4). Mean (SD) 23.4 (6.4) g/L (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 527L,
    n_studies = 3L,
    age_range = "adults; mean (SD) 62.2 (15) years",
    weight_range = "mean (SD) 80.1 (20) kg; 2.5th-97.5th percentile 48-130 kg",
    sex_female_pct = 35,
    race_ethnicity = "96% Caucasian",
    disease_state = "Critically ill adults, initially intubated and mechanically ventilated, expected to need light to moderate sedation for at least a further 24 h. ICU admission surgical 27%, medical 63%, post-operative/trauma 10%; inotropes or vasopressors 63%; SAPS II mean 46.8 (SD 15). Severe hepatic impairment (bilirubin > 101 umol/L), uncompensated circulatory failure, severe bradycardia and acute severe neurological disorders excluded.",
    dose_range = "Continuous IV infusion: 0.7 ug/kg/h for 1 h, then titrated to a RASS of 0 to -3 at fixed levels of 0.2-1.4 ug/kg/h; maximum 14 days (mean duration 2 days 14 h).",
    regions = "Europe (multinational; MIDEX, PRODEX and a third Orion Pharma phase III trial)",
    notes = "Pooled analysis of three phase III trials (NCT00226785, NCT00481312, NCT00479661). Sampling at baseline, 1 h after start, daily during infusion and 24 and 48 h after the end of infusion; 2,144 concentrations above the LLOQ of 0.02 ng/mL (BLQ samples excluded, Beal M1). Five concentrations > 30 ng/mL excluded as outliers. NONMEM 7.2, SAEM with importance sampling. A two-compartment model was not identifiable from the sparse data."
  )

  ini({
    # Valitalo 2013 Table 2, 'outlier concentrations excluded' column (the
    # final model; Results: "The typical CL of dexmedetomidine was 39 L/h and
    # Vd 104 L").
    lcl <- log(39); label("Clearance (L/h)") # Table 2: CL 39 (37-41) L/h
    lvc <- log(104); label("Volume of distribution (L)") # Table 2: Vd 104 (93-115) L

    # Table 2 reports IIV as a percentage with no stated formula; converted
    # with the exact log-normal CV, omega^2 = log(1 + CV^2). The eta(CL)-eta(V)
    # correlation of 15% is the FREM estimate in Table 3.
    etalcl + etalvc ~ c(
      log(1 + 0.62^2),
      0.15 * sqrt(log(1 + 0.62^2) * log(1 + 0.57^2)),
      log(1 + 0.57^2)
    ) # Table 2: BSV CL 62%, BSV Vd 57%; Table 3: corr(CL, Vd) 15%

    addSd <- 0.086; label("Additive residual error (ng/mL)") # Table 2: additive 0.086 (0.067-0.10) ng/mL
    propSd <- 0.326; label("Proportional residual error (fraction)") # Table 2: proportional 32.6 (32.0-33.2)%
  })

  model({
    # Eq. 1: P_i = theta_pop * exp(eta)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    # One-compartment model with first-order elimination; the IV infusion
    # enters central through the dose record's rate.
    d/dt(central) <- -kel * central

    # ug / L = ng/mL
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
