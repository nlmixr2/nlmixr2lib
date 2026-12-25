Padari_2016_vancomycin <- function() {
  description <- paste(
    "Two-compartment IV population PK model for vancomycin in 76 neonates and",
    "infants (<90 days postnatal age) treated at Tartu University Hospital,",
    "fitted to routine therapeutic drug monitoring trough concentrations using",
    "Pmetrics NPAG (Padari 2016). Parameterised by weight-normalised clearance",
    "(CL), central volume (Vc), inter-compartmental clearance (Q) and",
    "peripheral volume (Vp) with linear current body-weight scaling and",
    "zero-order 1-h IV infusion input. The NPAG posterior parameter",
    "distribution (reported as mean +/- SD) is approximated by independent",
    "log-normal marginals; the residual error model was not reported and is",
    "carried as fixed zero.",
    sep = " "
  )
  reference <- paste(
    "Padari H, Oselin K, Tasa T, Metsvaht T, Loivukene K, Lutsar I.",
    "Coagulase negative staphylococcal sepsis in neonates: do we need to adapt",
    "vancomycin dose or target?",
    "BMC Pediatr. 2016;16:206. doi:10.1186/s12887-016-0753-0",
    sep = " "
  )
  vignette <- "Padari_2016_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central     = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Current body weight at TDM sampling",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Source column 'CW' (reported in grams in Table 2: mean +/- SD 1316.8 +/- 843.1 g for all 76 patients; 1104.2 +/- 580.8 g for the 46 patients with culture-proven sepsis). Convert grams to kg before passing to WT. Scales CL, Vc, Q and Vp linearly (exponent 1) because Results report all four parameters per kg of body weight (L/h/kg and L/kg).",
      source_name        = "CW"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 76L,
    n_studies = 1L,
    n_concentrations = 186L,
    age_range = "Neonates and infants <90 days postnatal age; PNA at first TDM 12 +/- 11 days (culture-proven sepsis: 11 +/- 11 days)",
    ga_range = "Gestational age 28.9 +/- 4.2 weeks (culture-proven sepsis: 27.4 +/- 3.3 weeks)",
    pma_range = "Postmenstrual age at first TDM 30.9 +/- 4.8 weeks (culture-proven sepsis: 29.3 +/- 4.1 weeks)",
    weight_range = "Current weight at TDM 1.317 +/- 0.843 kg (birth weight 1.347 +/- 0.811 kg); culture-proven sepsis CW 1.104 +/- 0.581 kg (BW 1.100 +/- 0.605 kg)",
    sex_female_pct = 42.1,
    race_ethnicity = "Not reported (single-centre Estonian neonatal ICU cohort)",
    disease_state = paste(
      "Hospitalised neonates and infants (<90 days PNA) receiving vancomycin",
      "with TDM: 88 treatment episodes (83 lasting >72 h), including 57",
      "culture-proven late-onset Gram-positive sepsis episodes in 46 patients",
      "(99/104 blood isolates coagulase-negative staphylococci, 4 E. faecalis,",
      "1 S. parasanguis). CPAP 25%, mechanical ventilation 58%, vasoactive",
      "treatment 46%; 3 deaths overall (1 in culture-proven sepsis)."
    ),
    renal_function = "Serum creatinine (kinetic Jaffe method, within +/-72 h of TDM): 51 +/- 22 umol/L overall (53 +/- 23 umol/L in culture-proven sepsis; Table 2).",
    dose_range = paste(
      "NeoFax 2010 empirical 1-h IV infusion regimen stratified by PMA and PNA",
      "(Table 1): 13 mg/kg/24 h q18h (PMA <=29 wk, PNA 0-14 d) up to 40",
      "mg/kg/24 h q6h (PMA >=45 wk); treatment duration 11 +/- 4 days.",
      "TDM samples taken after the 1st-44th dose (median 5, IQR 3-8),",
      "4.5-24 h post-infusion start; median 2 samples/patient (range 1-9)."
    ),
    regions = "Estonia (Tartu University Hospital, January 2010 - December 2012)",
    notes = paste(
      "Demographics from Padari 2016 Table 2 (Male/female 44/32 -> 42.1%",
      "female). Results prose reports 186 TDM data points across 88 episodes",
      "in 76 patients, while Table 2 lists 76/187 patients/TDM samples.",
      "Vancomycin assayed by commercial fluorescence polarization immunoassay",
      "(Cobas Integra 400/800 Analyzer, Roche). Fitted in R 2.15.2 with",
      "Pmetrics NPAG; the external comparator model of Anderson et al. (2006)",
      "used alongside this TDM model in the paper is not re-implemented here."
    )
  )

  ini({
    # Structural PK parameters: Results 'PK characteristics of the study
    # population' (mean +/- SD from the Pmetrics NPAG two-compartment TDM
    # population PK model; medians are not reported). All four parameters are
    # reported per kg of body weight and multiplied by WT (kg) in model().
    lcl <- log(0.06); label("Weight-normalised clearance CL (L/h/kg)")                     # Results 'PK characteristics of the study population': Cl = 0.06 +/- 0.02 L/h*kg
    lvc <- log(0.13); label("Weight-normalised central volume of distribution Vc (L/kg)")  # Results 'PK characteristics of the study population': Vc = 0.13 +/- 0.06 L/kg
    lq  <- log(0.36); label("Weight-normalised inter-compartmental clearance Q (L/h/kg)")  # Results 'PK characteristics of the study population': Q = 0.36 +/- 0.10 L/h*kg
    lvp <- log(0.76); label("Weight-normalised peripheral volume of distribution Vp (L/kg)") # Results 'PK characteristics of the study population': Vp = 0.76 +/- 0.22 L/kg

    # Between-subject variability: derived from the reported NPAG mean +/- SD
    # via CV = SD / mean and omega^2 = log(1 + CV^2). The discrete NPAG joint
    # density and parameter correlations are not reported, so the etas are
    # encoded as independent log-normal marginals.
    #   CL : CV = 0.02 / 0.06 = 33.3% -> omega^2 = 0.105361
    #   Vc : CV = 0.06 / 0.13 = 46.2% -> omega^2 = 0.193112
    #   Q  : CV = 0.10 / 0.36 = 27.8% -> omega^2 = 0.074329
    #   Vp : CV = 0.22 / 0.76 = 28.9% -> omega^2 = 0.080464
    etalcl ~ log(1 + (0.02 / 0.06)^2)  # Results 'PK characteristics': Cl SD 0.02 / mean 0.06 L/h*kg (CV 33.3%)
    etalvc ~ log(1 + (0.06 / 0.13)^2)  # Results 'PK characteristics': Vc SD 0.06 / mean 0.13 L/kg (CV 46.2%)
    etalq  ~ log(1 + (0.10 / 0.36)^2)  # Results 'PK characteristics': Q SD 0.10 / mean 0.36 L/h*kg (CV 27.8%)
    etalvp ~ log(1 + (0.22 / 0.76)^2)  # Results 'PK characteristics': Vp SD 0.22 / mean 0.76 L/kg (CV 28.9%)

    # Residual error: Methods 'TDM population model' does not report the
    # Pmetrics assay-error polynomial or gamma/lambda error model, and there
    # is no supplementary material. Both terms are carried as fixed(0) rather
    # than invented.
    propSd <- fixed(0); label("Proportional residual SD; not reported in the source (fraction)") # Methods 'TDM population model': residual error not reported
    addSd  <- fixed(0); label("Additive residual SD; not reported in the source (mg/L)")         # Methods 'TDM population model': residual error not reported
  })

  model({
    # Individual PK parameters: per-kg estimates scaled linearly by current
    # body weight WT (kg).
    cl <- exp(lcl + etalcl) * WT
    vc <- exp(lvc + etalvc) * WT
    q  <- exp(lq  + etalq)  * WT
    vp <- exp(lvp + etalvp) * WT

    # Micro-constants (1/h)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment linear IV disposition; vancomycin administered as a
    # 60-min (1-h) zero-order IV infusion into central (Methods 'Vancomycin
    # dosing and TDM').
    d/dt(central)     <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Dose in mg, vc in L -> Cc in mg/L (total vancomycin plasma concentration)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
