Isono_2021_methotrexate <- function() {
  description <- paste(
    "Two-compartment population PK model for high-dose intravenous",
    "methotrexate (3500 mg/m^2 as a 4-h infusion) in Japanese adults with",
    "primary central nervous system lymphoma (Isono 2021; 16 patients, 49",
    "courses). Linear first-order elimination from the central compartment.",
    "Cockcroft-Gault creatinine clearance and the ratio of daily urine volume",
    "to daily intravenous hydration volume raise clearance through power",
    "terms. Correlated exponential between-subject variability on CL and the",
    "peripheral volume, and a combined proportional + additive residual error.",
    sep = " "
  )
  reference <- paste(
    "Isono T, Hira D, Morikochi A, Fukami T, Ueshima S, Nozaki K, Terada T,",
    "Morita S (2021). Urine volume to hydration volume ratio is associated",
    "with pharmacokinetics of high-dose methotrexate in patients with primary",
    "central nervous system lymphoma. Pharmacol Res Perspect 9(6):e00883.",
    "doi:10.1002/prp2.883.",
    sep = " "
  )
  vignette <- "Isono_2021_methotrexate"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  # Two-compartment ADVAN3 TRANS4 model (Methods, 'Population pharmacokinetic
  # analysis'). Amounts are in umol so that Cc is in umol/L, the unit of every
  # concentration, the LOQ (0.04 uM) and the additive residual error (0.050 uM)
  # in the paper; convert a dose in mg with the methotrexate molecular weight
  # 454.44 g/mol (umol = mg / 454.44 * 1000). The assay is run on serum
  # (Methods, 'Sampling and assays').
  compartmentData <- list(
    central = list(analyte = "methotrexate", units = "umol", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "methotrexate", units = "umol", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance by the Cockcroft-Gault equation (raw, not BSA-normalised)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source column Ccr. Methods, 'Data collection': 'Creatinine clearance",
        "(Ccr) in each patient was calculated using the Cockcroft-Gault",
        "formula (CG formula) based on gender, age, body weight (BW), and",
        "Scr.' Raw mL/min, NOT normalised to 1.73 m^2 (the register's",
        "Cockcroft-Gault source-alias convention, as in",
        "Joerger_2006_methotrexate.R). No truncation of high values is",
        "described; the cohort spans 51.6-257.0 mL/min (Table 1, median 91.3).",
        "Power-form effect on clearance normalised to 94.5 mL/min (Table 2",
        "model 3 and the final-model equation 'CL = 4.90 (Ccr/94.5)^0.456",
        "(UV/HV)^0.458'); 94.5 is the paper's covariate median and differs",
        "from the Table 1 per-patient median 91.3. Serum creatinine was",
        "re-measured every 2 days, so the value may be supplied per record."
      ),
      source_name = "Ccr"
    ),
    URINE_HYDRATION_RATIO = list(
      description = "Ratio of daily urine volume to daily intravenous hydration volume",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source column UV/HV. Methods, 'Data collection': 'UV in 1 day was",
        "measured by clamping the indwelling bladder catheter in all patients.",
        "Saline volume for the dilution of drugs or oral water intake was not",
        "included in HV ... The ratio of UV to HV was shown as UV/HV.' Hydration",
        "was saline with sodium bicarbonate at 3000 mL/day (1500-21500 mL,",
        "Table 1); urine volume 4760 mL (1226-8166). Power-form effect on",
        "clearance on the UNCENTRED ratio (reference 1; Table 2 model 9 and",
        "the final-model equation), so a patient whose daily urine output",
        "equals the infused hydration volume has CL = 4.90 L/h at Ccr 94.5",
        "mL/min. The paper groups patients as UV/HV < 1, 1-2 and > 2; the",
        "inter- and intra-individual variation in UV/HV (Discussion) makes it",
        "a time-varying covariate, supplied per record."
      ),
      source_name = "UV/HV"
    )
  )

  covariatesDataExcluded <- list(
    SCR = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Table 2 model 1, (Scr/0.65)^theta on CL: dOFV -13.722; superseded by Ccr and not retained in the full model."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Table 2 model 2, (Age/66)^theta on CL: dOFV -11.94; not retained because age enters the Cockcroft-Gault Ccr (Discussion)."
    ),
    EGFR = list(
      description = "Estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Table 2 model 4, (eGFR/87.7)^theta on CL: dOFV -19.549; superseded by Ccr. The estimating equation is not stated."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Table 2 model 5, (BSA/1.68)^theta on CL: dOFV -4.073; not retained because body size enters the Cockcroft-Gault Ccr (Discussion)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Table 2 model 6, (BW/61.5)^theta on CL: not significant (dOFV -0.962)."
    ),
    URINE_VOL_24H = list(
      description = "Daily urine volume",
      units = "mL/24h",
      type = "continuous",
      notes = "Table 2 model 7, (UV/4760)^theta on CL: dOFV -293.443; the UV/HV ratio (model 9) fitted better and was retained instead."
    ),
    CONMED_PPI = list(
      description = "Concomitant proton pump inhibitor",
      units = "(binary)",
      type = "binary",
      notes = "Table 2 model 11, theta^PPI on CL: not significant (dOFV -0.116). Concomitant levetiracetam (model 12) and calcium channel blockers (model 13) and the number of methotrexate cycles (model 10) were likewise not significant; NSAIDs could not be assessed because no patient received one."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    n_observations = 193L,
    n_courses = 49L,
    age_range = "49 to 85 years",
    age_median = "66 years",
    weight_range = "48.4 to 77.4 kg",
    weight_median = "61.5 kg",
    height_range = "1.48 to 1.76 m (median 1.66)",
    bsa_range = "1.42 to 1.89 m^2 (median 1.68)",
    sex_female_pct = 25,
    race_ethnicity = "Japanese (single-centre cohort, Shiga University of Medical Science Hospital).",
    disease_state = "Primary central nervous system lymphoma receiving high-dose methotrexate with hydration, urine alkalinisation and calcium folinate rescue.",
    renal_function = "Serum creatinine 0.20-0.81 mg/dL (median 0.65); Cockcroft-Gault creatinine clearance 51.6-257.0 mL/min (median 91.3).",
    dose_range = "3500 mg/m^2 as a 4-h IV infusion (actual doses 4970-6612 mg, median 5768).",
    hydration = "Saline with sodium bicarbonate 3000 mL/day (1500-21500 mL/day); daily urine volume 1226-8166 mL (median 4760).",
    co_medication = "Proton pump inhibitor 9, levetiracetam 6, calcium channel blocker 8 patients; acetazolamide 250 mg every 12 h for urine alkalinisation.",
    regions = "Japan (July 2015 to June 2020).",
    notes = paste(
      "Demographics from Table 1 (12 male / 4 female; 1-7 courses per",
      "patient, median 3). Serum methotrexate was sampled mainly at 4, 24,",
      "48 and 72 h (3-6 samples per course); 18 of 193 samples below the",
      "0.04 uM LOQ were set to 0.02 uM (LOQ/2) and kept in the fit."
    )
  )

  ini({
    # Structural parameters -- Table 3, 'Final model' estimates.
    lcl <- log(4.90); label("Clearance at Ccr 94.5 mL/min and UV/HV 1 (L/h)") # Table 3 theta1 CL = 4.900 L/h (95% CI 4.02-5.78)
    lvc <- log(9.01); label("Central volume of distribution (L)") # Table 3 theta2 V1 = 9.010 L (95% CI 5.76-12.26)
    lvp <- log(5.73); label("Peripheral volume of distribution (L)") # Table 3 theta3 V2 = 5.730 L (95% CI 3.83-7.63)
    lq <- log(0.669); label("Intercompartmental clearance (L/h)") # Table 3 theta4 Q = 0.669 L/h (95% CI 0.42-0.69)

    # Covariate exponents on CL (Table 3; final-model equation
    # 'CL = 4.90 (Ccr/94.5)^0.456 (UV/HV)^0.458').
    cov_crcl_cl <- 0.456; label("Power exponent of creatinine clearance on CL (unitless)") # Table 3 theta5 'Ccr on CL' = 0.456 (95% CI 0.22-0.69)
    cov_urine_hydration_ratio_cl <- 0.458; label("Power exponent of the urine/hydration volume ratio on CL (unitless)") # Table 3 theta6 'UV/HV on CL' = 0.458 (95% CI 0.39-0.53)

    # Between-subject variability, exponential. Table 3 reports IIV as CV%
    # (CL 23.5%, V2 16.1%), converted with omega^2 = log(1 + CV^2). Results:
    # 'Covariance between inter-individual variability for CL and that for V2
    # was 27.0%' -- read as the eta correlation 0.27, the only feasible
    # reading (a covariance of 0.27 exceeds sqrt(0.0538 * 0.0256) = 0.037);
    # covariance = 0.27 * sqrt(0.053755 * 0.025590) = 0.010014. V1 and Q
    # carry no IIV (Table 3 '-').
    etalcl + etalvp ~ c(0.053755, 0.010014, 0.025590) # Table 3 IIV CL 23.5%, V2 16.1%; Results correlation 27.0%

    # Residual error -- combined proportional + additive (Results: 'a
    # combined error model was selected'; Table 3 sigma rows).
    propSd <- 0.25259; label("Proportional residual error (fraction)") # Table 3 sigma 'Proportional (%)' = 25.259
    addSd <- 0.050; label("Additive residual error (umol/L)") # Table 3 sigma 'Additive (uM)' = 0.050
  })

  model({
    # Individual PK parameters (final-model equation, Results). Both
    # covariates may change between records (serum creatinine and daily urine
    # volume were re-measured during each course).
    cl <- exp(lcl + etalcl) * (CRCL / 94.5)^cov_crcl_cl * URINE_HYDRATION_RATIO^cov_urine_hydration_ratio_cl
    vc <- exp(lvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4-h intravenous infusion into the central compartment.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Serum methotrexate concentration in umol/L (amounts umol, volumes L).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
