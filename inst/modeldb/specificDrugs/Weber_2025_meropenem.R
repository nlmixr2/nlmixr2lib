Weber_2025_meropenem <- function() {
  description <- "One-compartment IV population PK model for meropenem in 13 critically ill adults receiving slow extended daily dialysis (SLEDD) (Weber 2025). Total clearance is the sum of a renal arm, allometrically scaled on total body weight and linear in urine-collected creatinine clearance, and a SLEDD arm switched on only while a session is running, with inter-occasion variability per on-SLEDD period; volume scales linearly with body weight."
  reference <- "Weber F, Scharf C, Aulin LBS, Weinelt F, Paal M, Mikus G, Vogeser M, Habler K, Huisinga W, Zoller M, Michelet R, Kloft C, Liebchen U. Model-informed identification of optimised dosing strategies for meropenem in critically ill patients receiving SLEDD: an observational study. Infection. 2025;53(5):1819-1831. doi:10.1007/s15010-025-02504-0"
  vignette <- "Weber_2025_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "meropenem", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Weber 2025 Fig. 2 caption and Supplementary Eqs. S1-S2: allometric scaling of total body weight (TBW)",
        "centred on 70 kg, exponent 0.75 on the renal clearance arm and 1 on V; neither exponent is estimated.",
        "Table 1: median 78 kg (5th-95th percentile 50.5-98.0)."
      ),
      source_name = "TBW"
    ),
    CRCL = list(
      description = "Creatinine clearance measured from an 8-hour urine collection (raw mL/min, NOT BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Weber 2025 Eq. 1: CLCRurine = C_urine_creatinine * V_urine / (C_serum_creatinine * T_collection), with",
        "T_collection = 8 h (urine collected 21:00-05:00, serum creatinine once each morning), recalculated every",
        "24 h, so the column is time-varying within a subject. Not BSA-normalized. Enters the renal clearance arm",
        "as the centred linear term (1 + 0.0251 * (CRCL - 4.13)); 4.13 mL/min is the median of the model-weighted",
        "individual mean values (Table 2 footnote c, Supplementary Eq. S3), whereas the Table 1 median of 101",
        "measurements is 1.00 mL/min (5th-95th percentile 0-56). The paper simulated 0-40 mL/min and advises",
        "against substituting an estimating-equation eGFR; supply 0 for a patient with no residual diuresis."
      ),
      source_name = "CLCRurine"
    ),
    RRT_CRRT_ACTIVE = list(
      description = "Slow extended daily dialysis (SLEDD) session currently running",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (off-SLEDD)",
      notes = paste(
        "Per-time-point gate on the SLEDD clearance arm: 1 during an on-SLEDD period, 0 otherwise (Weber 2025",
        "Methods, 'To investigate the impact of on-SLEDD and off-SLEDD periods on CL ... the elimination was",
        "dissected into renal (CLREN) and nonrenal (CLSLEDD) pathways'). SLEDD is a prolonged-intermittent",
        "modality, which this register places in the RRT_CRRT_* family (as in Braune_2018_meropenem.R). Genius",
        "batch system with a GENIUS sleddFlux filter (0.7 m2); median session 6.75 h, blood and dialysate flow",
        "165 mL/min, ultrafiltration 305 mL/h (Table 1). The paper's simulations used a 7-h session every 24 h."
      ),
      source_name = "SLEDD"
    ),
    OCC = list(
      description = "Occasion index: one occasion per on-SLEDD period",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by 'etaiov_lcl_crrt ~ ... | OCC' in ini(), not by a model() expression. Weber 2025 Table 2",
        "footnote d: 'Occasion defined as start of respective on-SLEDD period', so OCC increments at the start of",
        "each SLEDD session and every session draws its own SLEDD-clearance deviation. Because the SLEDD arm is",
        "gated by RRT_CRRT_ACTIVE, the occasion effect has no influence between sessions. rxode2 draws an",
        "occasion effect per subject and level only when at least one subject has two or more OCC levels."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    URINE_VOL_24H = list(
      description = "Residual diuresis",
      units = "mL/24h",
      type = "continuous",
      notes = "Screened in the stepwise covariate search (Supplementary Section 3); not retained. Table 1: median 325 mL/d (5th-95th percentile 0-3263)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened as a time-varying covariate (Supplementary Section 3); not retained. Table 1: median 2.60 mg/dL (1.07-4.77)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened as a time-varying covariate (Supplementary Section 3); not retained. Table 1: median 2.60 g/dL (1.90-3.00), i.e. 26.0 g/L."
    ),
    RRT_CRRT_EFFLUENT_FLOW = list(
      description = "SLEDD ultrafiltration rate",
      units = "mL/h",
      type = "continuous",
      notes = "Screened on CLSLEDD together with blood flow, dialysate flow, processed blood volume and time on SLEDD (Results; Figs. S4-S5); none was significant in forward inclusion (dOFV < 3.84). Table 1: median 305 mL/h (107-565)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 13L,
    n_studies = 1L,
    age_range = "23.3-78.6 years (5th-95th percentile)",
    age_median = "66 years",
    weight_range = "50.5-98.0 kg (5th-95th percentile)",
    weight_median = "78 kg",
    sex_female_pct = 23,
    race_ethnicity = "Not reported (single-centre German ICU cohort)",
    disease_state = paste(
      "Critically ill adults on slow extended daily dialysis (SLEDD); median SOFA 11 (IQR 10-14), SAPS II 53",
      "(44-84). Admission diagnoses: pneumonia 4, sepsis 2, lung transplantation 2, liver transplantation 1,",
      "polytrauma 1, ruptured abdominal aortic aneurysm 1, cerebral haemorrhage 1, pulmonary embolism 1."
    ),
    dose_range = paste(
      "Meropenem 0.5-2 g per short-term (< 2 h) or prolonged (2-8 h) infusion, or 2-6 g/24 h as continuous",
      "infusion, at the treating physician's discretion (Methods; Supplementary Table S1)."
    ),
    regions = "Germany (two ICUs, University Hospital Munich, LMU). ClinicalTrials.gov NCT03985605.",
    renal_function = paste(
      "Severe renal impairment: urine-collected creatinine clearance median 1.00 mL/min (5th-95th percentile",
      "0-56) over 101 measurements; serum creatinine 2.60 mg/dL (1.07-4.77); residual diuresis 325 mL/d (0-3263)."
    ),
    n_concentrations = 178L,
    notes = paste(
      "Weber 2025 Table 1 (values are median and 5th-95th percentile). 178 total-meropenem serum TDM samples",
      "(median 14 per patient, 58 on-SLEDD) across 28 on-SLEDD periods (median 2 per patient, 6.75 h each),",
      "measured by LC-MS/MS. NONMEM 7.5 FOCE-I; parameter uncertainty by sampling importance resampling."
    )
  )

  ini({
    # Weber 2025 Table 2 (final model). Typical values are for a 70 kg patient
    # with CLCRurine = 4.13 mL/min (Table 2 footnotes a-c).
    lcl_renal <- log(2.87)
    label("Renal clearance at 70 kg and CLCRurine 4.13 mL/min (L/h)") # Table 2 'CLREN (L/h)' = 2.87
    lvc <- log(33.8)
    label("Volume of distribution at 70 kg (L)") # Table 2 'V (L)' = 33.8
    lcl_crrt <- log(3.49)
    label("Additional clearance while a SLEDD session runs (L/h)") # Table 2 'CLSLEDD (L/h)' = 3.49

    cov_wt_cl_renal <- fixed(0.75)
    label("Allometric exponent of body weight on renal clearance (unitless)") # Table 2 footnote a; Supplementary Eq. S1
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on volume (unitless)") # Table 2 footnote b; Supplementary Eq. S2
    cov_crcl_cl_renal <- 0.0251
    label("Linear slope of CLCRurine on renal clearance (1/(mL/min))") # Table 2 'Covariate effect of CLCRurine on CLREN' = 0.0251

    # %CV converted as omega^2 = log(CV^2 + 1)
    etalcl_renal ~ 0.043558 # Table 2 'Interindividual variability on CLREN, %CV' = 21.1
    etaiov_lcl_crrt ~ 0.783034 | OCC # Table 2 'Interoccasion variability on CLSLEDD, %CV' = 109; occasion = on-SLEDD period

    propSd <- 0.342
    label("Proportional residual error (fraction)") # Table 2 'Residual variability (proportional), %CV' = 34.2
  })
  model({
    # Supplementary Eq. S1 (= Fig. 2 caption): renal arm, allometric on total
    # body weight and linear in urine-collected creatinine clearance centred
    # on the model-weighted median 4.13 mL/min.
    crcl_ref <- 4.13
    cl_renal <- exp(lcl_renal + etalcl_renal) *
      (WT / 70)^cov_wt_cl_renal *
      (1 + cov_crcl_cl_renal * (CRCL - crcl_ref))
    # SLEDD arm: its own deviation for every on-SLEDD period (IOV).
    cl_crrt <- exp(lcl_crrt + etaiov_lcl_crrt)
    # Supplementary Eq. S2.
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    # Total clearance as a single gated assignment (see the RRT_CRRT_ACTIVE
    # entry of data-raw/registers/covariates/): the SLEDD arm adds to the renal arm
    # only while a session runs.
    cl <- cl_renal + RRT_CRRT_ACTIVE * cl_crrt
    kel <- cl / vc

    d/dt(central) <- -kel * central

    # Dose in mg, V in L -> mg/L total meropenem in serum.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
