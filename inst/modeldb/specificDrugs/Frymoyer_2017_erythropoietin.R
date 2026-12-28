Frymoyer_2017_erythropoietin <- function() {
  description <- paste(
    "Two-compartment IV population PK model with linear elimination for",
    "high-dose recombinant human erythropoietin (Epo) in 47 term neonates",
    "(>= 36 weeks gestational age) with moderate-to-severe hypoxic-ischemic",
    "encephalopathy (HIE) receiving therapeutic hypothermia (Frymoyer 2017),",
    "with allometric birth-weight scaling (exponent 0.75 on CL and Q,",
    "exponent 1 on Vc and Vp, reference 3.4 kg), log-normal IIV on CL",
    "(20.1% CV), and proportional residual error (35.1% CV).",
    sep = " "
  )
  reference <- paste(
    "Frymoyer A, Juul SE, Massaro AN, Bammler TK, Wu YW.",
    "High-dose erythropoietin population pharmacokinetics in neonates with",
    "hypoxic-ischemic encephalopathy receiving hypothermia.",
    "Pediatr Res. 2017;81(6):865-872.",
    "doi:10.1038/pr.2017.15.",
    sep = " "
  )
  vignette <- "Frymoyer_2017_erythropoietin"
  units <- list(
    time = "h",
    dosing = "U",
    concentration = "mU/mL"
  )

  # Plasma exogenous Epo was measured by immunoassay in mU/mL (numerically
  # identical to U/L) after subtracting median endogenous placebo-group Epo;
  # doses were administered IV in U/kg (absolute amount in U) and volumes are
  # in L, so central / vc gives U/L = mU/mL directly.
  compartmentData <- list(
    central = list(
      analyte = "erythropoietin",
      units = "U",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "erythropoietin",
      units = "U",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT_BIRTH = list(
      description = "Birth weight (time-fixed per subject)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling with reference birth weight 3.4 kg (typical study",
        "neonate per Table 2 caption and footnotes 1-4; cohort median 3.47 kg",
        "in Phase I and 3.39 kg in Phase II per Table 1). Fixed exponents of",
        "0.75 on CL and Q and 1 on Vc and Vp (Methods 'Population",
        "Pharmacokinetic Analysis'; Delta OFV -53.8, p < 0.001)."
      ),
      source_name = "Weight"
    )
  )

  covariatesDataExcluded <- list(
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      notes = paste(
        "Screened as a power function on CL and Vc; not retained (Methods and",
        "Results 'Population Pharmacokinetic Analysis'). Narrow range by",
        "hypothermia eligibility (>= 36 weeks): Phase I median 39 (range",
        "36-42) weeks, Phase II median 39 (range 36-41) weeks (Table 1)."
      )
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      notes = paste(
        "Screened as a power function on CL and Vc; not retained (Methods and",
        "Results 'Population Pharmacokinetic Analysis')."
      )
    ),
    PNA = list(
      description = "Postnatal age",
      units = "days",
      type = "continuous",
      notes = paste(
        "Entered during forward stepwise addition on CL (Delta OFV -8.8,",
        "p < 0.05) but removed during backward elimination (did not meet",
        "p < 0.001, Delta OFV > 10.83; exponent 95% CI crossed 0; Results",
        "'Population Pharmacokinetic Analysis')."
      )
    ),
    CREAT = list(
      description = "Highest serum creatinine during treatment (Crmax)",
      units = "mg/dL",
      type = "continuous",
      notes = paste(
        "Screened; not retained. Table 1: Phase I median 0.9 (range 0.6-2.8)",
        "mg/dL, Phase II median 1.0 (range 0.6-3.5) mg/dL."
      )
    ),
    ALT = list(
      description = "Highest alanine aminotransferase during treatment (ALTmax)",
      units = "U/L",
      type = "continuous",
      notes = paste(
        "Screened; not retained. Table 1: Phase I median 65 (range 13-692)",
        "U/L, Phase II median 62 (range 14-926) U/L."
      )
    ),
    PHA = list(
      description = "Lowest arterial or capillary blood pH",
      units = "unitless",
      type = "continuous",
      notes = paste(
        "Screened as a biomarker of hypoxic-ischemic injury severity; not",
        "retained. Table 1 first arterial/capillary pH: Phase I median 6.90",
        "(range 6.72-7.23), Phase II median 6.91 (range 6.70-7.29)."
      )
    ),
    BASE_DEFICIT = list(
      description = "Highest blood base deficit",
      units = "mmol/L",
      type = "continuous",
      notes = paste(
        "Screened as a biomarker of hypoxic-ischemic injury severity; not",
        "retained. Table 1: Phase I median -16 (range -27 to -10) mmol/L,",
        "Phase II median -17 (range -33 to -2) mmol/L."
      )
    ),
    APGAR5 = list(
      description = "APGAR score at 5 minutes",
      units = "(score)",
      type = "continuous",
      notes = paste(
        "Screened as a biomarker of hypoxic-ischemic injury severity; not",
        "retained. Table 1: Phase I median 3 (range 0-8), Phase II median 3",
        "(range 0-7)."
      )
    ),
    SGA = list(
      description = "Small for gestational age status",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened as a categorical covariate; not retained (Methods and",
        "Results 'Population Pharmacokinetic Analysis')."
      )
    ),
    STUDY_PHASE2 = list(
      description = "Study enrolled indicator (Phase II vs Phase I)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened as a categorical covariate (Phase I NCT00719407 vs Phase II",
        "NCT01913340, which also used different Epo immunoassays); not",
        "retained (Methods and Results 'Population Pharmacokinetic Analysis')."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 47L,
    n_studies = 2L,
    n_observations = 265L,
    age_range = "GA 36-42 weeks at birth (Phase I: 36-42 weeks; Phase II: 36-41 weeks); first Epo dose within 24 hours of birth",
    age_median = "GA 39 weeks at birth (Phase I and Phase II)",
    weight_range = "1.92-4.71 kg birth weight (Phase I: 1.92-4.08 kg; Phase II: 2.68-4.71 kg)",
    weight_median = "3.47 kg (Phase I), 3.39 kg (Phase II); typical reference 3.4 kg",
    sex_female_pct = 54.2,
    race_ethnicity = "Not reported (US multicenter clinical trials).",
    disease_state = paste(
      "Term neonates (>= 36 weeks GA, birth weight >= 1800 g) diagnosed with",
      "moderate-to-severe perinatal hypoxic-ischemic encephalopathy (HIE)",
      "treated with therapeutic hypothermia (target temperature 33.5 degC,",
      "planned duration 72 h). Table 1 (n = 48 enrolled, 47 with PK data):",
      "5-min APGAR median 3 (Phase I 0-8, Phase II 0-7), 10-min APGAR median",
      "4 (Phase I 0-8) and 5 (Phase II 1-8), first pH median 6.90 and 6.91,",
      "base deficit median -16 and -17 mmol/L, intubation > 12 h in 67% and",
      "71%, clinical seizures in 38% and 33%, hypotension requiring inotrope",
      "in 42% and 38%, death during hospitalization in 0% and 8%."
    ),
    dose_range = paste(
      "IV infusion over 5 minutes followed by normal saline flush; first dose",
      "within 24 h of birth. Phase I (NCT00719407, n = 24): 250 (n = 3),",
      "500 (n = 6), 1000 (n = 7), or 2500 (n = 8) U/kg every 48 h for up to",
      "6 doses (median 5, range 2-6 doses). Phase II (NCT01913340, n = 24",
      "enrolled, n = 23 with PK): 1000 U/kg every 24 h for 3 doses followed",
      "by every 48 h for 2 doses (22 received all 5 doses, 1 received 4",
      "doses, 1 received 1 dose without PK sampling due to redirection of care)."
    ),
    regions = "Multicenter US clinical trials (NCT00719407 and NCT01913340; US FDA IND 102138).",
    notes = paste(
      "Baseline demographics in Table 1; final PK estimates and 1000-sample",
      "bootstrap in Table 2; individual exposure metrics in Table 3. Phase I",
      "intensive sampling: 0, 0.5, 1, 3, 6, 12, 24, 48 h after dose 1, plus",
      "0.5 h after dose 2, 48 h after dose 5, and 0.5 h after dose 6",
      "(Quantikine IVD Human Epo Immunoassay, LLOQ 2.5 mU/mL). Phase II sparse",
      "sampling: 0 and 0.5 h after dose 1 and 48 h after dose 3 (MSD Human Epo",
      "base kit, LLOQ 1 mU/mL). 265 concentrations analyzed (0 BLQ; 1 outlier",
      "of 6699 mU/mL recorded at the exact time of dose 4 excluded). Each",
      "concentration was baseline-corrected by subtracting the median placebo",
      "endogenous Epo concentration at the closest sampling time (overall",
      "placebo median 12.2 U/L, IQR 8.9-42.6 U/L); fitting raw concentrations",
      "yielded essentially identical parameters. Fit in NONMEM VII (FOCE-I),",
      "bootstrap in PsN 3.6.2 (1000 replicates), NPDE from 5000 simulations."
    )
  )

  ini({
    # Structural PK parameters for a typical 3.4 kg neonate (Frymoyer 2017 Table 2)
    lcl <- log(0.0289)
    label("Clearance at reference birth weight 3.4 kg (L/h)") # Frymoyer 2017 Table 2: CL = 0.0289 L/h (SE 4.5%; bootstrap median 0.0288, 95% CI 0.0263-0.0317)

    lvc <- log(0.250)
    label("Central volume of distribution at reference birth weight 3.4 kg (L)") # Frymoyer 2017 Table 2: V1 = 0.250 L (SE 4.1%; bootstrap median 0.250, 95% CI 0.230-0.270)

    lvp <- log(0.326)
    label("Peripheral volume of distribution at reference birth weight 3.4 kg (L)") # Frymoyer 2017 Table 2: V2 = 0.326 L (SE 10.9%; bootstrap median 0.328, 95% CI 0.266-0.408)

    lq <- log(0.0308)
    label("Intercompartmental clearance at reference birth weight 3.4 kg (L/h)") # Frymoyer 2017 Table 2: Q = 0.0308 L/h (SE 13.5%; bootstrap median 0.0315, 95% CI 0.0218-0.0398)

    # Allometric birth-weight exponents (Frymoyer 2017 Methods and Table 2 footnotes 1-4)
    cov_wt_birth_cl_q <- fixed(0.75)
    label("Allometric birth-weight exponent on CL and Q (unitless)") # Frymoyer 2017 Methods 'Population Pharmacokinetic Analysis' and Table 2 footnotes 1 and 4: exponent set to 0.75

    cov_wt_birth_vc_vp <- fixed(1)
    label("Allometric birth-weight exponent on Vc and Vp (unitless)") # Frymoyer 2017 Methods 'Population Pharmacokinetic Analysis' and Table 2 footnotes 2 and 3: exponent set to 1

    # Inter-individual variability (Frymoyer 2017 Table 2: CL 20.1% CV, SE 32.4%;
    # bootstrap median 19.5%, 95% CI 9.6%-25.1%). Exponential error model:
    # omega^2 = log(1 + 0.201^2) = 0.039606. IIV on V1 approached zero and was
    # removed from the final model (Results 'Population Pharmacokinetic Analysis').
    etalcl ~ 0.03961 # Frymoyer 2017 Table 2: IIV on CL = 20.1% CV -> log(1 + 0.201^2) = 0.03961

    # Residual variability (Frymoyer 2017 Table 2: proportional error 35.1% CV,
    # SE 13.4%; bootstrap median 35.0%, 95% CI 30.2%-39.4%)
    propSd <- 0.351
    label("Proportional residual error (fraction)") # Frymoyer 2017 Table 2: proportional residual variability = 35.1% CV
  })

  model({
    # 1. Derived allometric birth-weight scaling terms (reference 3.4 kg, Table 2)
    allom_cl <- (WT_BIRTH / 3.4)^cov_wt_birth_cl_q
    allom_v <- (WT_BIRTH / 3.4)^cov_wt_birth_vc_vp

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) * allom_cl
    vc <- exp(lvc) * allom_v
    vp <- exp(lvp) * allom_v
    q <- exp(lq) * allom_cl

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system: two-compartment IV PK with first-order elimination
    # Epo was administered as a 5-minute IV infusion in the source studies;
    # infusion duration is not hard-coded so users specify dur/rate in events.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation and error
    # Dose in U and central volume in L give Cc in U/L = mU/mL numerically.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
