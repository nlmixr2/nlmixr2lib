Ebner_2022_butorphanol_donkey <- function() {
  description <- paste(
    "Preclinical (donkey). Two-compartment intravenous pharmacokinetic model",
    "for butorphanol in healthy adult gelded donkeys (Equus asinus) after a",
    "single 0.1 mg/kg (100,000 ng/kg) intravenous dose (Ebner 2022). Ebner 2022",
    "fitted each donkey's plasma concentration-time profile individually in",
    "Phoenix 64 WinNonlin using the biexponential equation Cp = A*exp(-alpha*t)",
    "+ B*exp(-beta*t) with 1/Yhat reciprocal residual weighting and reported",
    "the arithmetic mean macroconstants across n = 5 donkeys (Table 1: A = 662",
    "ng/mL, B = 267 ng/mL, alpha = 23 1/h, beta = 1.05 1/h). The clearance and",
    "volume parameters encoded here (cl, vc, q, vp) are the exact algebraic",
    "micro-constant mapping of those mean macroconstants and reproduce the",
    "published biexponential profile identically. All states and parameters are",
    "expressed per kg body weight (amounts in ng/kg, volumes in mL/kg,",
    "clearances in mL/h/kg, plasma concentration Cc in ng/mL). Because Ebner",
    "2022 used a two-stage individual-fit design without nonlinear mixed-effects",
    "modeling and reported no residual-error magnitude, no between-subject",
    "variability (eta) terms are present and addSd is held at 0 (typical-value",
    "simulation). Intramuscular butorphanol (0.1 mg/kg) was also studied in",
    "crossover but analyzed by noncompartmental analysis only (no compartmental",
    "absorption model or ka was reported)."
  )
  reference <- paste(
    "Ebner L, O O, Simon B, Lizarraga I, Smith J, Cox S (2022).",
    "Pharmacokinetics of butorphanol following intravenous and intramuscular",
    "administration in donkeys: A preliminary study.",
    "Front Vet Sci 9:979794.",
    "doi:10.3389/fvets.2022.979794.",
    "PMID: 36213418. PMCID: PMC9539103.",
    "Model equation: Materials and Methods, 'Pharmacokinetic analysis'.",
    "Biexponential macroconstants and NCA summary: Table 1 (IV, n = 5).",
    "Concentration-time profiles: Figures 1 and 2."
  )
  vignette <- "Ebner_2022_butorphanol_donkey"
  units <- list(time = "h", dosing = "ng/kg", concentration = "ng/mL")
  dosing <- c("central")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "butorphanol",
      units = "ng/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "butorphanol",
      units = "ng/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "donkey (Equus asinus)",
    n_subjects = 5L,
    n_studies = 1L,
    age_range = "6-12 years (8.2 +/- 1.6 years mean +/- SD for n = 8 enrolled)",
    weight_range = "146.7 +/- 12.9 kg (mean +/- SD for n = 8 enrolled; individual weights of the 5 analyzed donkeys not reported)",
    sex_female_pct = 0,
    disease_state = "healthy adult castrated male (gelded) donkeys",
    dose_range = "0.1 mg/kg (100,000 ng/kg) IV administered slowly over 1 min (and 0.1 mg/kg IM in crossover, NCA only), >= 7-day washout",
    regions = "Basseterre, Saint Kitts and Nevis (Ross University School of Veterinary Medicine)",
    notes = paste(
      "Ebner 2022 Materials and Methods ('Animals', 'Study protocol',",
      "'Sample collection', 'Sample analysis') and Results ('Animal health',",
      "Table 1): eight healthy adult male-castrated university-owned donkeys",
      "(body condition score 3.8 +/- 0.5 out of 5) were enrolled in a",
      "randomized two-period crossover receiving 0.1 mg/kg IV (Torbugesic",
      "Injection, administered slowly over 1 min via right jugular catheter)",
      "and 0.1 mg/kg IM (neck base) with at least 7 days of washout; usable",
      "plasma samples from n = 5 donkeys were available for pharmacokinetic",
      "analysis after sample loss during international shipment. IV blood",
      "samples were collected from the left jugular catheter at 0, 3, 5, 10,",
      "15, 30, and 45 min and at 1, 2, 4, 8, 12, and 24 h (HPLC-fluorescence,",
      "LLOQ 5 ng/mL, linear range 5-1,500 ng/mL). Plasma butorphanol remained",
      "above LLOQ through 2 h after IV dosing and through 4 h after IM dosing.",
      "No covariates were fitted in the compartmental model."
    )
  )

  ini({
    # Two-compartment IV disposition from Ebner 2022 Table 1 (IV, n = 5,
    # mean +/- SE):
    #   A     = 662 +/- 313 ng/mL     (distribution intercept)
    #   B     = 267 +/- 59 ng/mL      (elimination intercept)
    #   alpha = 23 +/- 9.3 1/h        (distribution rate constant)
    #   beta  = 1.05 +/- 0.21 1/h     (elimination rate constant)
    # Dose = 0.1 mg/kg = 100,000 ng/kg.
    # Exact macro-to-micro conversion for Cp(t) = A*exp(-alpha*t) + B*exp(-beta*t):
    #   vc  = Dose / (A + B)                     = 100000 / 929         = 107.6426 mL/kg
    #   k21 = (A*beta + B*alpha) / (A + B)       = 6836.1 / 929         = 7.358558 1/h
    #   k10 = alpha * beta / k21                 = 24.15 / 7.358558     = 3.281893 1/h
    #   k12 = alpha + beta - k21 - k10           = 24.05 - 10.640451    = 13.409549 1/h
    #   cl  = k10 * vc                           = 353.2716 mL/h/kg
    #   q   = k12 * vc                           = 1443.439 mL/h/kg
    #   vp  = q / k21                            = 196.1579 mL/kg
    # Derived secondary metrics: Vss = vc + vp = 303.80 mL/kg (Table 1 NCA Vss = 260 +/- 45),
    # Vdarea = cl / beta = 336.45 mL/kg (Table 1 NCA Vdarea = 322 +/- 50),
    # CL = 353.27 mL/h/kg (Table 1 NCA Cl = 400 +/- 114),
    # MRT = 0.860 h (Table 1 NCA MRT = 0.83 +/- 0.2),
    # AUC0-inf = A/alpha + B/beta = 283.07 h*ng/mL (Table 1 NCA AUC0-inf = 370 +/- 131).
    lcl <- log(353.2716); label("Elimination clearance (mL/h/kg)") # derived from Ebner 2022 Table 1 IV mean A = 662 ng/mL, B = 267 ng/mL, alpha = 23 1/h, beta = 1.05 1/h at 0.1 mg/kg (100,000 ng/kg)
    lvc <- log(107.6426); label("Central volume of distribution (mL/kg)") # derived from Ebner 2022 Table 1 IV mean A = 662 ng/mL, B = 267 ng/mL: Dose / (A + B)
    lq  <- log(1443.439); label("Intercompartmental clearance (mL/h/kg)") # derived from Ebner 2022 Table 1 IV mean A, B, alpha, beta: k12 * vc
    lvp <- log(196.1579); label("Peripheral volume of distribution (mL/kg)") # derived from Ebner 2022 Table 1 IV mean A, B, alpha, beta: q / k21

    # Residual error: Ebner 2022 used 1/Yhat reciprocal weighting in Phoenix 64
    # WinNonlin individual fits and reported no residual SD or variance.
    addSd <- fixed(0); label("Additive residual SD on plasma butorphanol concentration; not reported (ng/mL)") # Ebner 2022 Materials and Methods 'Pharmacokinetic analysis' reports 1/Yhat weighting only, no residual SD
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    q  <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central)     <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
