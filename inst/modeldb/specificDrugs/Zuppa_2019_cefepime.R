Zuppa_2019_cefepime <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model with first-order",
    "elimination for cefepime in critically ill infants (30 days to <2 years)",
    "receiving extracorporeal membrane oxygenation (ECMO) across six CPCCRN",
    "sites (Zuppa 2019; 16 modeled of 17 enrolled subjects, 196 plasma",
    "concentrations across 22 doses). Body weight is allometrically scaled to",
    "the cohort reference weight of 5.8 kg with exponents fixed at 0.75 for CL",
    "and Q and 1 for V1 and V2. Clearance decreases with renal replacement",
    "therapy (RRT_STATUS, multiplier 0.60) and serum creatinine (CREAT^-0.22).",
    "Central volume increases with blood transfusion during the sampling period",
    "(TRANSF_ACTIVE, multiplier 2.86) and coated ECMO circuit tubing",
    "(CIRCUIT_COATING, multiplier 1.37), and decreases with oxygenator age in",
    "days (T_OXYGENATOR^-0.29). Log-normal interindividual variability on CL,",
    "V1, and V2; proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Zuppa AF, Zane N, Moorthy G, Dalton HJ, Abraham A, Reeder RW,",
    "Carcillo JA, Yates AR, Meert KL, Berg RA, Sapru A, Mourani P,",
    "Notterman DA, Dean JM, Gastonguay MR.",
    "A Population Pharmacokinetic Analysis to Study the Effect of",
    "Extracorporeal Membrane Oxygenation on Cefepime Disposition in Children.",
    "Pediatr Crit Care Med. 2019;20(1):62-70.",
    "doi:10.1097/PCC.0000000000001786. PMID 30431557; PMCID PMC6323642.",
    sep = " "
  )
  vignette <- "Zuppa_2019_cefepime"
  units <- list(time = "min", dosing = "mg", concentration = "mg/L")

  # Total plasma cefepime concentrations were quantified by LC-MS/MS
  # (Materials and Methods, 'Plasma Sample Analysis'). Free fraction was
  # assumed to be 0.80 (20% protein binding) outside the PK model for
  # fT>MIC target attainment calculations.
  compartmentData <- list(
    central = list(analyte = "cefepime", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cefepime", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling with fixed exponents 0.75 on CL and Q and 1 on V1",
        "and V2, normalized to the paper's reference weight of 5.8 kg",
        "(Materials and Methods; Table 3). The Table 3 legend V1 equation",
        "prints '(WT/5.58)' twice as a typographical error, whereas Methods,",
        "the Table 3 row header 'V1 (mL/5.8kg)', and the CL, Q, and V2",
        "equations all use 5.8 kg; 5.8 kg is used here for V1. Table 1",
        "individual weights span 3.3-10.0 kg (median 5.4 kg in the 16 modeled",
        "infants; 5.3 kg in all 17 enrolled).",
        sep = " "
      ),
      source_name = "WT"
    ),
    RRT_STATUS = list(
      description = "Subject-level indicator for renal replacement therapy (modality unspecified)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no renal replacement therapy)",
      notes = paste(
        "1 = receiving renal replacement therapy (RRT), 0 = no RRT.",
        "Two of 17 enrolled infants received RRT (Results); the source never",
        "names the RRT modality. Enters CL multiplicatively as 0.60^RRT_STATUS",
        "(Table 3 and legend).",
        sep = " "
      ),
      source_name = "RRT"
    ),
    CREAT = list(
      description = "Serum creatinine concentration at the time of PK sampling",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying serum creatinine measured at PK sampling; cohort range",
        "0.1-0.9 mg/dL (Results). Enters CL as an uncentered power term",
        "CREAT^(-0.22) (Materials and Methods; Table 3 legend), so reference",
        "value is 1 mg/dL (multiplier = 1). Must be strictly positive.",
        sep = " "
      ),
      source_name = "SCr"
    ),
    TRANSF_ACTIVE = list(
      description = "Per-occasion indicator for blood product transfusion during the PK sampling period",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no blood transfusion during the sampling period)",
      notes = paste(
        "Time-varying per dosing occasion: 1 = blood product transfusion",
        "administered during the dose's PK sampling period, 0 = none.",
        "Eleven of 17 enrolled subjects received a blood transfusion during a",
        "sampling period (Results). Enters V1 multiplicatively as",
        "2.86^TRANSF_ACTIVE (Table 3 and legend).",
        sep = " "
      ),
      source_name = "BT"
    ),
    CIRCUIT_COATING = list(
      description = "Indicator for coated vs uncoated ECMO circuit tubing (any coating chemistry)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (uncoated ECMO circuit tubing)",
      notes = paste(
        "1 = coated ECMO circuit tubing (chemistry not specified in source),",
        "0 = uncoated tubing. Fourteen of 17 enrolled infants were treated",
        "with coated circuits (Results). Enters V1 multiplicatively as",
        "1.37^CIRCUIT_COATING (Table 3 and legend).",
        sep = " "
      ),
      source_name = "TC"
    ),
    T_OXYGENATOR = list(
      description = "Age of the ECMO circuit oxygenator at the time of PK sampling",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying across dosing occasions (resets on circuit/oxygenator",
        "change); cohort range 1-6 days during PK sampling (Results). Enters",
        "V1 as an uncentered power term T_OXYGENATOR^(-0.29) (Materials and",
        "Methods; Table 3 legend), so multiplier = 1 at 1 day (Table 3",
        "footnote loosely writes '0 oxygenator days' for no oxygenator-age",
        "effect, whereas 0^(-0.29) is undefined). Must be strictly positive.",
        sep = " "
      ),
      source_name = "OXYDAY"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_enrolled = 17L,
    n_studies = 1L,
    n_sites = 6L,
    n_concentrations = 196L,
    n_doses_modeled = 22L,
    age_range = "1.3-22.2 months (inclusion criteria: >= 30 days to < 2 years; Table 1)",
    age_median = "5.25 months in 16 modeled subjects (5.2 months in all 17 enrolled; Table 1)",
    weight_range = "3.3-10.0 kg (Table 1)",
    weight_median = "5.4 kg in 16 modeled subjects (5.3 kg in 17 enrolled; paper sets WTref = 5.8 kg)",
    sex_female_pct = 43.8,
    race_ethnicity = c("Not Hispanic/Latino" = 81.2, "Hispanic/Latino" = 12.5, "Unknown" = 6.2),
    disease_state = paste(
      "Critically ill infants on ECMO (15 VA, 1 VV in modeled n=16; 16 VA,",
      "1 VV in enrolled n=17; 8 roller and 8 centrifugal pumps in modeled",
      "n=16; 9 roller and 8 centrifugal in enrolled n=17) receiving IV",
      "cefepime for suspected/rule-out sepsis (n=3), surgery/ECMO",
      "prophylaxis (n=9), active infection (n=3), acute respiratory failure",
      "in a burn patient (n=1), or unknown (n=1). Primary diagnoses (n=17,",
      "Table 1): congenital CV (n=12), cardiac arrest (n=2, one excluded),",
      "respiratory failure (n=1), acquired CV (n=1), 73% BSA burn (n=1).",
      sep = " "
    ),
    renal_function = "Serum creatinine 0.1-0.9 mg/dL (Results); 2 of 17 enrolled subjects received RRT (modality not specified).",
    ecmo_characteristics = "14/17 coated ECMO circuits, 11/17 blood transfusion during a sampling period, oxygenator age 1-6 days during PK sampling (Results).",
    dose_range = "50 mg/kg IV q8h (n=3), q12h (n=12 modeled; n=13 enrolled), or q24h (n=1) as standard of care (Table 1). Infusion duration not specified in paper.",
    protein_binding = "Not fitted. Total plasma cefepime measured by LC-MS/MS (LLOQ 5 ng/mL, assay range 5-10,000 ng/mL). Ultrafiltration failed due to cefepime dissociation; unbound fraction assumed 0.80 (20% protein binding) for fT>MIC = 16 mg/L targets.",
    exclusions = "Subject 6 (3.3 kg, 2.9 mo female, cardiac arrest, VA ECMO) had undetectable cefepime concentrations and was excluded from popPK modeling, leaving n=16 (196 samples, 22 doses).",
    regions = "United States (6 PICU/CICU sites of the Collaborative Pediatric Critical Care Research Network, CPCCRN)",
    notes = "Demographics from Table 1 (enrolled Jan 4, 2014 to Aug 24, 2015). NONMEM 7.2 FOCE-I. Six of 16 modeled subjects were sampled across two doses separated by >= 24 h; 10 were sampled across one dose."
  )

  ini({
    # -----------------------------------------------------------------
    # Structural PK parameters (Table 3 and Table 3 legend equations).
    # Reference individual: WT = 5.8 kg, no RRT, SCr = 1 mg/dL, no
    # blood transfusion, uncoated circuit tubing, 1 oxygenator day.
    # -----------------------------------------------------------------

    lcl <- log(7.05)
    label("Typical clearance at WT = 5.8 kg, SCr = 1 mg/dL, no RRT (mL/min)")
    # Zuppa 2019 Table 3 legend: 'CL (mL/min) = 7.05*(WT/5.8)^0.75 * 0.60 (if receiving RRT) * (SCr)^-0.22';
    # Table 3 row 'CL (mL/min) for a 5.8kg individual' rounds to 7.1 (RSE 24.3%).

    lvc <- log(1170)
    label("Typical central volume of distribution at WT = 5.8 kg, uncoated tubing, no transfusion, 1 oxygenator day (mL)")
    # Zuppa 2019 Table 3, 'V1 (mL/5.8kg)' = 1170 (RSE 46.3%); Table 3 legend.

    lq <- log(12.5)
    label("Typical intercompartmental clearance at WT = 5.8 kg (mL/min)")
    # Zuppa 2019 Table 3, 'Q (mL/min/5.8kg)' = 12.5 (RSE 19.8%); Table 3 legend.

    lvp <- log(1130)
    label("Typical peripheral volume of distribution at WT = 5.8 kg (mL)")
    # Zuppa 2019 Table 3, 'V2 (mL/5.8kg)' = 1130 (RSE 26.8%); Table 3 legend.

    # -----------------------------------------------------------------
    # Fixed allometric exponents (Materials and Methods, 'Pharmacokinetic Analysis').
    # -----------------------------------------------------------------

    cov_wt_cl_q <- fixed(0.75)
    label("Allometric exponent of body weight on CL and Q (unitless)")
    # Zuppa 2019 Materials and Methods: 'fixed at 0.75 for CL and Q'; Table 3 legend.

    cov_wt_vc_vp <- fixed(1)
    label("Allometric exponent of body weight on V1 and V2 (unitless)")
    # Zuppa 2019 Materials and Methods: 'and 1 for volumes'; Table 3 legend.

    # -----------------------------------------------------------------
    # Estimated covariate effects (Table 3 and Table 3 legend).
    # -----------------------------------------------------------------

    cov_rrt_status_cl <- 0.60
    label("Multiplicative factor on CL when receiving RRT (unitless)")
    # Zuppa 2019 Table 3, 'RRT CL' = 0.60 (RSE 25.6%); Table 3 legend '*0.60 (if receiving RRT)'.

    cov_creat_cl <- -0.22
    label("Power exponent of serum creatinine on CL (unitless)")
    # Zuppa 2019 Table 3, 'SCr CL' = -0.22** (RSE 78.7%, 95% CI crosses null); Table 3 legend '(SCr)^-0.22'.

    cov_transf_active_vc <- 2.86
    label("Multiplicative factor on V1 during blood transfusion (unitless)")
    # Zuppa 2019 Table 3, 'BT OXYDAY V1' = 2.86 (RSE 25.0%); Table 3 legend '* 2.86'.

    cov_circuit_coating_vc <- 1.37
    label("Multiplicative factor on V1 with coated ECMO circuit tubing (unitless)")
    # Zuppa 2019 Table 3, 'TC V1' = 1.37** (RSE 56.9%, 95% CI crosses null); Table 3 legend '*1.37 (if tubing is coated)'.

    cov_t_oxygenator_vc <- -0.29
    label("Power exponent of ECMO oxygenator age on V1 (unitless)")
    # Zuppa 2019 Table 3, 'OXYDAY V1' = -0.29 (RSE 66.0%); Table 3 legend '(oxygenator day)^-0.29'.

    # -----------------------------------------------------------------
    # Interindividual variability (Table 3).
    # Table 3 footnote: 'Interindividual and residual variability are
    # presented as percent coefficient of variation calculated by the
    # square root of the variance x 100.' Therefore omega^2 = (CV%/100)^2:
    #   CL: 54.5% -> 0.545^2 = 0.297025
    #   V1: 73.8% -> 0.738^2 = 0.544644
    #   V2: 47.3% -> 0.473^2 = 0.223729
    # IIV on Q was removed during model development (Results).
    # -----------------------------------------------------------------

    etalcl ~ 0.297025 # Zuppa 2019 Table 3 IIV 'CL' = 54.5% (RSE 51.5%); variance = 0.545^2
    etalvc ~ 0.544644 # Zuppa 2019 Table 3 IIV 'V1' = 73.8% (RSE 38.4%); variance = 0.738^2
    etalvp ~ 0.223729 # Zuppa 2019 Table 3 IIV 'V2' = 47.3% (RSE 86.2%); variance = 0.473^2

    # -----------------------------------------------------------------
    # Residual unexplained variability (Table 3).
    # -----------------------------------------------------------------

    propSd <- 0.304
    label("Proportional residual error (fraction)")
    # Zuppa 2019 Table 3, 'Proportional' = 30.4% (RSE 17.9%); footnote: sqrt(variance) * 100, so SD = 0.304.
  })

  model({
    # Reference body weight (cohort median, Materials and Methods & Table 3).
    wt_ref <- 5.8

    # Individual PK parameters (Table 3 legend; 5.8 kg used for V1 per
    # Methods and Table 3 row header, correcting the '5.58' typo in the
    # Table 3 legend).
    cl <- exp(lcl + etalcl) *
      (WT / wt_ref)^cov_wt_cl_q *
      (cov_rrt_status_cl^RRT_STATUS) *
      (CREAT^cov_creat_cl)

    vc <- exp(lvc + etalvc) *
      (WT / wt_ref)^cov_wt_vc_vp *
      (cov_circuit_coating_vc^CIRCUIT_COATING) *
      (T_OXYGENATOR^cov_t_oxygenator_vc) *
      (cov_transf_active_vc^TRANSF_ACTIVE)

    q <- exp(lq) * (WT / wt_ref)^cov_wt_cl_q
    vp <- exp(lvp + etalvp) * (WT / wt_ref)^cov_wt_vc_vp

    # First-order transfer rate constants (1/min).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment ODEs (amounts in mg, time in min).
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Total plasma cefepime concentration in mg/L (= ug/mL):
    # central (mg) / vc (mL) * 1000 (mL/L) = mg/L.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
