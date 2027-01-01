Ohashi_2018_insulinCpeptideClearance <- function() {
  description <- paste(
    "Mechanistic model of serum insulin and C-peptide concentrations during a consecutive",
    "hyperglycemic clamp (0-90 min) and hyperinsulinemic-euglycemic clamp (100-220 min),",
    "selected by Ohashi 2018 as the best of six candidate structures (their Model VI) and fit",
    "individually to 111 adults spanning normal glucose tolerance, borderline type and type 2",
    "diabetes. Plasma glucose G(t) is an error-free time-varying input; the insulin provision",
    "rate Y rises toward beta*(G-h) while glucose exceeds the threshold h and relaxes with rate",
    "alpha, feeding a stored insulin/C-peptide pool X that is secreted at rate m when G>h. The",
    "secretion flux m*X enters serum C-peptide directly and serum insulin scaled by kratio, the",
    "molar ratio of post-hepatic insulin to C-peptide, so that (1-kratio) is hepatic insulin",
    "clearance; kIout and kCPout are the peripheral degradation (clearance) rate constants of",
    "serum insulin and C-peptide. Exogenous insulin infusion during the euglycemic clamp enters",
    "serum insulin as a decaying-plus-constant forcing function. The paper's headline result is",
    "that hepatic insulin clearance (1-kratio) increases and peripheral insulin clearance kIout",
    "decreases from normal to borderline type to type 2 diabetes; the default typical values",
    "below are the normal-glucose-tolerance group medians, and the vignette simulates all three",
    "groups. The model is deterministic (each subject fit by least squares; no population random",
    "effects or residual-error model were reported).",
    sep = " "
  )
  reference <- paste(
    "Ohashi K, Fujii M, Uda S, Kubota H, Komada H, Sakaguchi K, Ogawa W, Kuroda S. (2018).",
    "Increase in hepatic and decrease in peripheral insulin clearance characterize abnormal",
    "temporal patterns of serum insulin in diabetic subjects.",
    "NPJ Syst Biol Appl 4:14. doi:10.1038/s41540-018-0051-6. PMID 29560274; PMCID PMC5852153.",
    sep = " "
  )
  vignette <- "Ohashi_2018_insulinCpeptideClearance"

  # X (stored insulin/C-peptide pool) and Y (insulin provision rate) are the beta-cell states
  # of the Magni 2004 / Toffolo 1995 insulin minimal model, registered as paper-specific in the
  # sibling Larizza_2018_insulinMinimalModel.R; cpeptide is the single serum C-peptide
  # compartment of this paper's Model VI.
  paper_specific_compartments <- c("betacell", "provision", "cpeptide")
  paper_specific_residual_sds <- c("addSd_Ic", "addSd_CPc")
  # Constants of the published insulin / C-peptide clearance equations and of the
  # insulin-infusion forcing function, under the symbols of the paper.
  paper_specific_parameters <- c(
    "kratio",
    "kIout",
    "kCPout",
    "amplitude_insulin_infusion",
    "coef_time_insulin_infusion",
    "plateau_insulin_infusion"
  )

  units <- list(
    time = "min",
    dosing = paste(
      "n/a as a drug input; the insulin infusion of the euglycemic clamp enters serum insulin",
      "through the forcing function influx = (ii1*exp(ii2*(t-100)) + ii3) / BV for t > 100 min"
    ),
    concentration = "pmol/L (serum insulin and serum C-peptide); plasma glucose input in mmol/L"
  )

  compartmentData <- list(
    insulin = list(analyte = "Insulin", units = "pmol/L", specimen = "serum", verified = TRUE),
    cpeptide = list(analyte = "C-peptide", units = "pmol/L", specimen = "serum", verified = TRUE),
    betacell = list(
      analyte = "Insulin and C-peptide (stored pool)",
      units = "pmol/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    provision = list(
      analyte = "Insulin provision rate",
      units = "pmol/L/min",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    GLU = list(
      description = "Plasma glucose concentration time course (error-free forcing function)",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying regressor supplied at every row and linearly interpolated between rows",
        "(linear(GLU)), matching Ohashi 2018 Materials and methods: 'We used plasma glucose",
        "concentration G (mM) as input in the models, which was determined by stepwise",
        "interpolation of the measured plasma glucose data'. The source reduced each 5-min-",
        "averaged glucose sampling time by 2 min before interpolating; the vignette applies the",
        "same 2-min shift. Supply GLU in mmol/L (= mM); the threshold gthresh is on the same",
        "scale (the normal-group median h is 4.22 mM ~ 76 mg/dL). The measured plasma glucose",
        "of Supplementary Table S8 is in mg/dL; divide by 18.016 (glucose molar mass 180.16",
        "g/mol) to obtain mmol/L.",
        sep = " "
      ),
      source_name = "G"
    ),
    INS_BL = list(
      description = "Baseline (fasting) serum insulin concentration (paper symbol Ib), time-fixed per subject",
      units = "pmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Fasting serum insulin, directly measured, used both as the initial condition",
        "insulin(0) = Ib and as the set point the peripheral clearance term pulls serum insulin",
        "back toward, kIout*(I - Ib) (Ohashi 2018 Eq. 3). Supply in pmol/L. The source measured",
        "immunoreactive insulin in microU/mL and converted with the stated factor 6.00 nmol/U",
        "(1 microU/mL = 6.00 pmol/L); the normal-group median fasting insulin of 5.44 microU/mL",
        "is therefore 32.6 pmol/L, and the per-subject default below (36 pmol/L) is the",
        "normal-group median of the measured fasting values.",
        sep = " "
      ),
      source_name = "Ib"
    ),
    CPEPTIDE_BL = list(
      description = "Baseline (fasting) serum C-peptide concentration (paper symbol CPb), time-fixed per subject",
      units = "pmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Fasting serum C-peptide, directly measured, used both as the initial condition",
        "cpeptide(0) = CPb and as the set point of the peripheral C-peptide clearance term",
        "kCPout*(CP - CPb) (Ohashi 2018 Eq. 4). Supply in pmol/L. The source measured C-peptide",
        "in ng/mL and converted with the C-peptide molar mass 3020.3 g/mol (1 ng/mL = 331.1",
        "pmol/L); the normal-group median fasting C-peptide of 1.45 ng/mL is 480 pmol/L, and the",
        "per-subject default below (662 pmol/L) is the normal-group median of the measured",
        "fasting values.",
        sep = " "
      ),
      source_name = "CPb"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Selects the blood volume per body weight used to convert the insulin infusion rate to",
        "a serum-concentration forcing function (Ohashi 2018 Eq. 7, citing reference 59): 75",
        "mL/kg for men and 65 mL/kg for women. Enters only through influx; no structural",
        "parameter depends on sex.",
        sep = " "
      ),
      source_name = "sex (male = 1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 111L,
    n_studies = 1L,
    age_range = "mean 43.0 (SD 16.2) years across groups; 30.3 (NGT), 42.0 (borderline), 56.1 (T2DM)",
    weight_range = "not reported (BMI mean 24.1 kg/m^2, SD 5.34)",
    sex_female_pct = 44.1,
    disease_state = paste(
      "47 normal glucose tolerance (NGT), 17 borderline type (impaired glucose tolerance), and",
      "47 type 2 diabetes mellitus (T2DM). Of 121 enrolled, 3 were excluded as residual-sum-of-",
      "squares outliers and 7 as parameter outliers, leaving the 111 analysed."
    ),
    dose_range = paste(
      "Consecutive clamp protocol: hyperglycemic clamp 0-90 min (glucose bolus 9622 mg/m^2 over",
      "15 min then variable glucose to hold plasma glucose at 200 mg/dL), 10-min interval, then",
      "hyperinsulinemic-euglycemic clamp 100-220 min (human regular insulin 40 mU/m^2/min,",
      "target plasma glucose 90 mg/dL)."
    ),
    regions = "Japan (Kobe University Hospital; UMIN000002359)",
    notes = paste(
      "Demographics from Ohashi 2018 Supplementary Table S4 (the 111 analysed subjects).",
      "Insulin and C-peptide were sampled at 0, 5, 10, 15, 60, 75, 90, 100, 190 and 220 min.",
      "Group medians of all nine model parameters are given in the vignette; only kIout, kratio,",
      "h and Xb differed significantly across groups (Fig. 2).",
      sep = " "
    )
  )

  ini({
    # ================= Beta-cell provision and secretion (Ohashi 2018 Eqs. 1-2) =================
    # Default typical values are the normal-glucose-tolerance (NGT) group medians of the 111
    # individually fitted subjects (Supplementary Table S9; outlier-excluded set). The borderline
    # and T2DM group medians are tabulated in the vignette and set there by parameter override.
    # These are mechanistic rate constants reported and fit on the natural scale (meta-
    # evolutionary programming + nonlinear least squares, each parameter searched in 1e-6..1e4),
    # not log-normal population parameters, so they are not log-transformed. The parameter names
    # msecr / alpha / beta / gthresh / x0 follow the sibling Larizza_2018_insulinMinimalModel.R
    # (the same Magni 2004 / Toffolo 1995 beta-cell minimal model).
    kout_provision <- 0.049162 ; label("Rate constant of the insulin provision factor Y, paper symbol alpha (1/min)") # Table S9 NGT median: alpha = 0.049162
    responsivity_static_glucose <- 15.504 ; label("Beta-cell responsivity of provision to glucose above threshold, paper symbol beta (pmol/L/min/(mmol/L))") # Table S9 NGT median: beta = 15.504
    k_secretion_cpeptide <- 0.30218 ; label("Secretion rate constant of the stored insulin/C-peptide pool, paper symbol m (1/min)") # Table S9 NGT median: m = 0.30218
    glucose_threshold <- 4.2188 ; label("Plasma glucose threshold for insulin secretion, paper symbol h (mmol/L)") # Table S9 NGT median: h = 4.2188
    rbase_betacell <- 1241.6 ; label("Initial stored insulin/C-peptide pool, paper symbol Xb (pmol/L)") # Table S9 NGT median: Xb = 1241.6

    # ================= Insulin and C-peptide clearance (Ohashi 2018 Eqs. 3-4) =================
    # kratio is the molar ratio of post-hepatic insulin to C-peptide (0..1): the fraction of
    # secreted insulin that escapes hepatic extraction, so (1 - kratio) is hepatic insulin
    # clearance. kIout and kCPout are the first-order peripheral degradation (clearance) rate
    # constants of serum insulin and serum C-peptide, respectively.
    kratio <- 0.60780 ; label("Post-hepatic insulin-to-C-peptide molar ratio, paper symbol kratio (fraction)") # Table S9 NGT median: kratio = 0.60780
    kIout <- 0.23526 ; label("Peripheral serum insulin clearance rate constant, paper symbol kIout (1/min)") # Table S9 NGT median: kIout = 0.23526
    kCPout <- 0.041764 ; label("Peripheral serum C-peptide clearance rate constant, paper symbol kCPout (1/min)") # Table S9 NGT median: kCPout = 0.041764

    # ================= Insulin infusion forcing function (Ohashi 2018 Eqs. 7-8) =================
    # f(t) = ii1*exp(ii2*(t-100)) + ii3 for t > 100 min reproduces the per-subject euglycemic-
    # clamp insulin infusion; influx = f(t) / BV converts it to a serum-concentration rate
    # (pmol/L/min), BV = blood volume in L/kg. The ii values were fit per subject to the actual
    # (Biostator-controlled) infusion rather than estimated as model parameters; the clamp
    # protocol (40 mU/m^2/min) was identical for every subject, so the defaults are the medians
    # across all 111 subjects (Supplementary Table S9) and are held fixed().
    amplitude_insulin_infusion <- fixed(29.373) ; label("Insulin-infusion forcing amplitude, paper symbol ii1 (pmol/kg/min)") # Table S9 median across subjects: ii1 = 29.373
    coef_time_insulin_infusion <- fixed(-0.28156) ; label("Insulin-infusion forcing decay rate, paper symbol ii2 (1/min)") # Table S9 median across subjects: ii2 = -0.28156
    plateau_insulin_infusion <- fixed(8.7273) ; label("Insulin-infusion forcing plateau, paper symbol ii3 (pmol/kg/min)") # Table S9 median across subjects: ii3 = 8.7273

    # ================= Residual error =================
    # The model is deterministic: Ohashi 2018 fit each subject by minimising a residual sum of
    # squares (Eq. 9) with no statistical residual-error model, and reported no sigma. The
    # additive residual SDs are therefore fixed to zero (provenance: not from the paper; set so
    # the observation syntax is well-formed and simulation returns the deterministic prediction),
    # paralleling other deterministic mechanistic models in the library.
    addSd_Ic <- fixed(0) ; label("Additive residual SD on serum insulin (pmol/L)")
    addSd_CPc <- fixed(0) ; label("Additive residual SD on serum C-peptide (pmol/L)")
  })

  model({
    # Plasma glucose is an exogenous, error-free forcing function (mmol/L), linearly
    # interpolated between rows to match the source's stepwise/linear preprocessing.
    linear(GLU)

    # Secretion is active only while glucose exceeds the threshold (Ohashi 2018: the G > h
    # branch of every equation). The indicator (GLU > gthresh) is 1 above threshold, 0 at or
    # below it, reproducing the paper's piecewise definition.
    sec <- (GLU > glucose_threshold)

    # vCPin = m * X when G > h, else 0: the common insulin/C-peptide secretion flux.
    vCPin <- k_secretion_cpeptide * betacell * sec

    # Eq. 1: dY/dt = alpha*(beta*(G-h) - Y) for G > h, = -alpha*Y for G <= h. Written with the
    # indicator so the beta*(G-h) drive vanishes at or below threshold; Y(0) = 0.
    d/dt(provision) <- kout_provision * (responsivity_static_glucose * (GLU - glucose_threshold) * sec - provision)

    # Eq. 2: dX/dt = Y - vCPin; X(0) = Xb.
    d/dt(betacell) <- provision - vCPin

    # Insulin infusion forcing function (Eqs. 7-8): nonzero only during the euglycemic clamp
    # (t > 100 min). BV is blood volume in L/kg (75 or 65 mL/kg by sex); influx is in pmol/L/min.
    bv <- (75 * (1 - SEXF) + 65 * SEXF) * 1e-3
    influx <- (t > 100) * (amplitude_insulin_infusion * exp(coef_time_insulin_infusion * (t - 100)) + plateau_insulin_infusion) / bv

    # Eq. 3: serum insulin. Post-hepatic delivery kratio*vCPin, peripheral clearance kIout, and
    # the exogenous infusion; I(0) = Ib (= INS_BL).
    d/dt(insulin) <- kratio * vCPin - kIout * (insulin - INS_BL) + influx

    # Eq. 4: serum C-peptide. Secretion vCPin (not hepatically cleared) and peripheral clearance
    # kCPout; CP(0) = CPb (= CPEPTIDE_BL).
    d/dt(cpeptide) <- vCPin - kCPout * (cpeptide - CPEPTIDE_BL)

    provision(0) <- 0
    betacell(0) <- rbase_betacell
    insulin(0) <- INS_BL
    cpeptide(0) <- CPEPTIDE_BL

    # Observations: serum insulin and serum C-peptide concentrations (pmol/L). Deterministic
    # model, so both carry a fixed-zero additive residual.
    Ic <- insulin
    CPc <- cpeptide
    Ic ~ add(addSd_Ic)
    CPc ~ add(addSd_CPc)
  })
}
