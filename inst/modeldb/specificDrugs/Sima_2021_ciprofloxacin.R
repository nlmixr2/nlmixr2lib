Sima_2021_ciprofloxacin <- function() {
  description <- "One-compartment population PK model for intravenous ciprofloxacin in 30 critically ill adults (Sima 2021). Clearance is the sum of a creatinine-clearance-independent intercept and a term linear in measured creatinine clearance centred at 1.25 mL/s (75 mL/min); log-normal IIV on CL and V; combined additive and proportional residual error."
  reference <- "Sima M, Michalickova D, Rysanek P, Cihlarova P, Kuchar M, Lzicarova D, Berousek J, Hartinger JM, Vymazal T, Slanar O. No Time Dependence of Ciprofloxacin Pharmacokinetics in Critically Ill Adults: Comparison of Individual and Population Analyses. Pharmaceutics. 2021;13(8):1156. doi:10.3390/pharmaceutics13081156"
  vignette <- "Sima_2021_ciprofloxacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    CRCL = list(
      description = "Measured creatinine clearance from a 24-h urine collection, NOT normalized to body surface area",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sima 2021 Methods 2.1: CLCR = UCR x V / SCR, with UCR the urine creatinine (umol/L), V the",
        "urinary flow rate (mL/s) and SCR the enzymatic serum creatinine (umol/L). The paper reports",
        "CLCR in mL/s (the Czech SI convention): Table 1 median 1.16 mL/s (range 0.12-3.32) in the",
        "early phase and 1.36 mL/s (0.66-2.49) in the delayed phase, i.e. about 70 and 82 mL/min.",
        "All clinical covariates were re-measured on each sampling day, so CLCR may differ between",
        "the two sampling occasions of a patient. This column carries mL/min and model() divides it",
        "by 60 before applying the published reference of 1.25 mL/s (Table 3). A user who supplies",
        "mL/s here will understate the renal arm of clearance 60-fold."
      ),
      source_name = "CLCR"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight. Tested as a continuous covariate; not retained.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1: median 90 kg (range 56-140), early phase. Methods 2.4 covariate list; Results 3.3 'None of the other covariates were statistically significant'."
    ),
    HT = list(
      description = "Height. Tested as a continuous covariate; not retained.",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1: median 175 cm (range 150-196), early phase. Associated with individual Vd and CL in the two-stage analysis (Results 3.2) but not significant in the population model."
    ),
    LBM = list(
      description = "Lean body mass (Boer formula). Tested as a continuous covariate; not retained.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1: median 63 kg (range 44-81), early phase."
    ),
    BSA = list(
      description = "Body surface area (DuBois formula). Tested as a continuous covariate; not retained.",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1: median 2.09 m^2 (range 1.60-2.65), early phase."
    ),
    TBILI = list(
      description = "Serum total bilirubin. Tested as a continuous covariate; not retained.",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1: median 11.3 umol/L (range 3.5-90.3), early phase."
    ),
    AGE = list(
      description = "Age. Tested as a continuous covariate; not retained.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1: median 58 years (range 35-85), early phase. Results 3.2 attributes the age association of the individual PK parameters to the decline of CLCR with age."
    ),
    SMOKE = list(
      description = "Current smoker. Tested as a categorical covariate; not retained.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-smoker)",
      notes = "Table 1: smokers / non-smokers / not available = 15 / 6 / 8, early phase."
    ),
    SEXF = list(
      description = "Female sex. Tested as a categorical covariate; not retained.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Table 1: 21 men and 8 women, early phase."
    ),
    RRT_CVVHD_STATUS = list(
      description = "On continuous veno-venous haemodialysis. Tested as a categorical covariate; not retained.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (off CVVHD)",
      notes = "Results 3.1: only one of the 30 analysed patients received CVVHD."
    )
  )

  compartmentData <- list(
    central = list(analyte = "ciprofloxacin", units = "mg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    n_observations = 132L,
    age_range = "35-85 years",
    age_median = "58 years",
    weight_range = "56-140 kg",
    weight_median = "90 kg",
    sex_female_pct = 27.6,
    race_ethnicity = NULL,
    disease_state = "Critically ill adult ICU patients receiving intravenous ciprofloxacin as part of routine care (most often for acute exacerbation of COPD, lower respiratory tract infection or soft tissue infection)",
    dose_range = "400 mg every 12 h, 400 mg every 8 h or 600 mg every 12 h as 30-min intravenous infusions (800-1200 mg/day, clinician's choice)",
    regions = "Czechia (single centre: Department of Anesthesiology and Intensive Care Medicine, Motol University Hospital, Prague)",
    renal_function = "Measured (24-h urine) creatinine clearance median 1.16 mL/s (range 0.12-3.32) in the early phase and 1.36 mL/s (0.66-2.49) in the delayed phase (Table 1).",
    notes = paste(
      "Prospective open-label PK study, February 2019 to June 2020 (EudraCT 2019-003732-24).",
      "Serum samples at 1 h, 4 h and trough (7.5 or 11.5 h) after the end of an infusion, collected",
      "twice: within 36 h of starting ciprofloxacin (early phase) and 72-96 h after starting it",
      "(delayed phase). Complete profiles in the early phase, delayed phase and both phases from 29,",
      "15 and 14 patients; 132 concentrations in total (Results 3.1). Age, weight and sex in this",
      "entry are the early-phase (n = 29) values of Table 1. Daily fluid balance (median -490",
      "mL/day), norepinephrine dose (median 17 mg/day) and furosemide dose (median 5 mg/day) were",
      "also screened and not retained. NONMEM 7.3, FOCE-I. Inter-occasion variability between",
      "the two phases was tested and not significant.",
      collapse = " "
    )
  )

  ini({
    # Structural parameters -- Sima 2021 Table 3 'Fixed effects':
    #   CL (L/h) = CLp + thetaCLCR x (CLCR / 1.25),  Vd (L) = Vdp
    # CLCR in mL/s. thetaCLCR is the renal arm of CL at the reference CLCR of
    # 1.25 mL/s (the footnote's 'increase in CL per L/s CLCR' is a typo for the
    # ratio form printed in the equation); Results 3.3 confirms the typical CL
    # at CLCR 1.25 mL/s is 5.4 + 16.1 = 21.5 L/h.
    lcl_nonrenal <- log(5.4); label("CLCR-independent clearance intercept CLp (L/h)") # Table 3, CLp = 5.4 L/h (RSE 28%); bootstrap 5.33 (2.21-8.50)
    lcl_renal <- log(16.1); label("Creatinine-clearance-proportional arm of CL at CLCR 1.25 mL/s (L/h)") # Table 3, thetaCLCR = 16.1 (RSE 16%); bootstrap 16 (11.3-21.8)
    lvc <- log(143); label("Volume of distribution Vd (L)") # Table 3, Vdp = 143 L (RSE 9%); bootstrap 142 (112-168)

    # IIV -- Table 3 reports %CV for log-normal IIV (Results 3.3 'log-normally
    # distributed'); omega^2 = log(1 + CV^2), as in the same group's NONMEM
    # vancomycin model (Hartinger 2023). Applied multiplicatively to total CL.
    etalcl ~ 0.1836497 # log(1 + 0.449^2); Table 3, IIV CL = 44.9% (RSE 3%); bootstrap 43.6% (34.9-52.4)
    etalvc ~ 0.1143031 # log(1 + 0.348^2); Table 3, IIV Vd = 34.8% (RSE 17%)

    # Residual error -- Table 3 prints 'Additive (%) 0.981' and 'Proportional
    # (%) 4.78'. Read as NONMEM $SIGMA variances x 100: an additive SD of
    # 0.981 mg/L (or a variance of 0.981 mg^2/L^2) is ruled out by Figure 2B,
    # where observations at 0.1-0.3 mg/L lie within about 0.1 mg/L of IPRED,
    # and by Figure S2, whose 10th-percentile band never falls below about
    # -0.05 mg/L at trough; a proportional SD of 4.78% is ruled out by Figure
    # 2B, where observations at 3-5 mg/L lie 20-40% off IPRED.
    addSd <- 0.09904544; label("Additive residual error SD (mg/L)") # sqrt(0.981 / 100); Table 3, Additive = 0.981 (RSE 34%); bootstrap 1.05 (0.6-2.1)
    propSd <- 0.2186321; label("Proportional residual error SD (fraction)") # sqrt(4.78 / 100); Table 3, Proportional = 4.78 (RSE 26%); bootstrap 4.5 (2.3-7.5)
  })

  model({
    # CRCL is supplied in mL/min; the published reference 1.25 is in mL/s.
    crclSi <- CRCL / 60

    cl <- (exp(lcl_nonrenal) + exp(lcl_renal) * (crclSi / 1.25)) * exp(etalcl)
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    # One-compartment disposition; the dose is a 30-min intravenous infusion
    # into central (Methods 2.1).
    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
