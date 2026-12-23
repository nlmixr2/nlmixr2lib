Behrens_2026_isavuconazole <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous isavuconazole in critically",
    "ill adults undergoing continuous renal replacement therapy with and without",
    "acute-on-chronic liver failure (Behrens 2026). Linear elimination from the",
    "central compartment, log-normal IIV on CL, and proportional residual error.",
    "Serum albumin, total bilirubin, and liver disease status (ACLF vs no liver",
    "failure) were screened as covariates but none was retained; dialysis clearance",
    "and hemofilter adsorption were negligible (<1% of dose).",
    sep = " "
  )
  reference <- paste(
    "Behrens E, Konig C, Jarczak D, Martens-Lobenhoffer J, Bode-Boger SM, Kluge S,",
    "Wicha SG, Fuhrmann V, Grensemann J. Prospective study of pharmacokinetics of",
    "isavuconazole in critically ill patients undergoing continuous hemodialysis with",
    "and without acute-on-chronic liver failure. Ann Intensive Care. 2026;16:100082.",
    "doi:10.1016/j.aicoj.2026.100082. PMID 42212005. PMCID PMC13214333.",
    sep = " "
  )
  vignette <- "Behrens_2026_isavuconazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "isavuconazole",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = paste(
        "Methods ('Sampling and storage', 'Population pharmacokinetic analysis') and",
        "Supplement Fig. S3 describe pre-filter plasma concentrations (centrifuged",
        "pre-filter blood supernatant; total isavuconazole quantified by HPLC with",
        "fluorescence detection); Results and Discussion also refer to these samples",
        "as serum. Doses are 60-min IV infusions into central (Methods 'Medication').",
        sep = " "
      )
    ),
    peripheral1 = list(
      analyte = "isavuconazole",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Peripheral distribution compartment (V2 = 293 L, Q = 91.2 L/h; Table 2)."
    )
  )

  covariateData <- list()

  # Methods ('Population pharmacokinetic analysis'): albumin, bilirubin, and
  # liver disease status (ACLF/NLF) were tested on the PK parameters.
  # Results ('Population pharmacokinetic analysis'): none resulted in a
  # statistically significant drop in objective function value (delta OFV > -3.526).
  covariatesDataExcluded <- list(
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened on PK parameters (Methods), not retained (Results, delta OFV > -3.526). Median 18.3 g/L (IQR 16.5-19.7) in NLF and 25.6 g/L (IQR 19.4-31.4) in ACLF (Table 1)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened on PK parameters (Methods), not retained (Results, delta OFV > -3.526). Median 1.2 mg/dL (IQR 0.7-1.4) in NLF and 11.7 mg/dL (IQR 5.9-18.4) in ACLF (Table 1)."
    ),
    HEPIMP_SEV = list(
      description = "Acute-on-chronic liver failure (1 = ACLF grade 3 / Child-Pugh C, 0 = no liver failure)",
      units = "(binary)",
      type = "binary",
      notes = "Screened as liver disease status (ACLF vs NLF; Methods), not retained (Results, delta OFV > -3.526; subgroup CL medians 4.2 L/h ACLF vs 4.8 L/h NLF, two-sided t-test p = 0.92, Fig. 2). All 4 ACLF patients met EASL ACLF grade 3 and Child-Pugh Grade C criteria (Table 1).",
      source_name = "ACLF"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 13L,
    n_studies = 1L,
    n_observations = 122L,
    age_median = "NLF: 62 years (IQR 61-69); ACLF: 65 years (IQR 62-67)",
    weight_median = "NLF: 73 kg (IQR 65-76); ACLF: 80 kg (IQR 77-85)",
    height_median = "NLF: 176 cm (IQR 8); ACLF: 179 cm (IQR 176-180)",
    sex_female_pct = 30.8,
    race_ethnicity = "not reported in the source paper",
    disease_state = paste(
      "Critically ill mechanically ventilated adults in ICU receiving intravenous",
      "isavuconazole and undergoing continuous renal replacement therapy (CVVHD or",
      "post-dilution CVVH with Ultraflux AV1000S 1.8 m^2 hemofilter); 9 without",
      "liver failure (NLF; median SAPS II 52, SOFA 15, ICU mortality 44%) and 4",
      "with EASL grade 3 acute-on-chronic liver failure due to cirrhosis (ACLF;",
      "100% Child-Pugh Grade C, median Child-Pugh 11, CLIF-C ACLF 64, SAPS II 57,",
      "SOFA 20, ICU mortality 75%).",
      sep = " "
    ),
    dose_range = paste(
      "200 mg IV over 60 min every 8 h for 48 h (loading), then 200 mg IV over",
      "60 min once daily (maintenance); steady-state PTA simulations evaluated",
      "200, 300, and 400 mg once daily.",
      sep = " "
    ),
    regions = "Germany (Department of Intensive Care, University Medical Center Hamburg-Eppendorf; 12 ICUs, 140 beds)",
    renal_function = paste(
      "All 13 patients underwent continuous RRT (CVVHD with regional citrate-calcium",
      "anticoagulation or post-dilution CVVH; targeted effluent dose 30 mL/kg/h",
      "actual body weight).",
      sep = " "
    ),
    hepatic_function = paste(
      "NLF (n = 9): bilirubin median 1.2 mg/dL (IQR 0.7-1.4), albumin median 18.3 g/L",
      "(IQR 16.5-19.7), PT median 100% (IQR 80-106). ACLF (n = 4, all EASL grade 3 /",
      "Child-Pugh C): bilirubin median 11.7 mg/dL (IQR 5.9-18.4), albumin median",
      "25.6 g/L (IQR 19.4-31.4), PT median 44% (IQR 30-65), Child-Pugh median 11",
      "(IQR 10-12).",
      sep = " "
    ),
    notes = paste(
      "Prospective single-center open-label observational cohort study. A total of",
      "239 pre-/post-filter serum/plasma samples (122 pre-filter, 117 post-filter)",
      "and 117 ultrafiltrate samples were collected over 48 h (T0, 0.5, 1, 2, 6, 12,",
      "24, 25, 48, 49 h). Final 2-compartment model fitted to the 122 pre-filter",
      "concentrations in NONMEM 7.5.0 (FOCE-I). Demographics from Table 1.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters: Table 2 ('Parameter estimates of final model for
    # pre-filter concentrations').
    lcl <- log(4.13); label("Clearance (L/h)")                       # Table 2, CL = 4.13 L/h (RSE 25.4%)
    lvc <- log(7.99); label("Central volume of distribution (L)")    # Table 2, V1 = 7.99 L (RSE 13.4%)
    lq  <- log(91.2); label("Intercompartmental clearance (L/h)")    # Table 2, Q = 91.2 L/h (RSE 7.4%)
    lvp <- log(293);  label("Peripheral volume of distribution (L)") # Table 2, V2 = 293 L (RSE 19.2%)

    # Inter-individual variability: Table 2, log-normal IIV on CL = 78.8% CV
    # (RSE 26.5%); omega^2 = log(0.788^2 + 1) = 0.483009.
    etalcl ~ 0.483009 # Table 2, IIV on CL = 78.8% CV (RSE 26.5%); log(0.788^2 + 1)

    # Residual unexplained variability: Table 2, proportional error = 24.3% CV
    # (RSE 23.1%).
    propSd <- 0.243; label("Proportional residual error (fraction)") # Table 2, Prop. error = 24.3% CV (RSE 23.1%)
  })

  model({
    # Individual parameters (no covariates retained; Results).
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q  <- exp(lq)
    vp <- exp(lvp)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment ODE system; IV infusion into central (dur or rate on dose record).
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Observation and residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
