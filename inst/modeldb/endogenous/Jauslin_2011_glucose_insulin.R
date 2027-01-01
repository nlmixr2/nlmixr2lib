Jauslin_2011_glucose_insulin <- function() {
  description <- paste(
    "Integrated glucose-insulin (IGI) model for 24-hour glucose and insulin",
    "profiles after multiple mixed meals in adults with type 2 diabetes",
    "(Jauslin 2011), the multiple-meal extension of the Silber 2007",
    "intravenous / Jauslin 2007 oral IGI framework. Meal carbohydrate (g) is",
    "absorbed first-order through one transit compartment (shared rate",
    "constant ka, bioavailability BIOG) into a two-compartment glucose",
    "disposition model with constant endogenous production, insulin-",
    "independent clearance CLG and insulin-dependent clearance CLGI driven by",
    "an insulin effect compartment. Insulin is a one-compartment model whose",
    "secretion is the baseline rate ISS * CLI times a power function",
    "(IPRG) of a glucose effect compartment, times a linear incretin term in",
    "the transit-compartment glucose amount (slope S_incr), times a",
    "nighttime surge-function modulator (amplitude -24 percent, width 2.3 h,",
    "shape 4, maximal at 18.7 h after 6:30 a.m., i.e. about 1:10 a.m.).",
    "Glucose and insulin baselines GSS and ISS are population parameters",
    "with IIV, not covariates. Model time zero is 6:30 a.m. clock time."
  )
  reference <- paste(
    "Jauslin PM, Frey N, Karlsson MO. Modeling of 24-hour glucose and",
    "insulin profiles of patients with type 2 diabetes. J Clin Pharmacol.",
    "2011;51(2):153-164. doi:10.1177/0091270010362536.",
    "Glucose and insulin disposition parameters are fixed to Silber HE,",
    "Jauslin PM, Frey N, Gieschke R, Simonsson USH, Karlsson MO. An",
    "integrated model for glucose and insulin regulation in healthy",
    "volunteers and type 2 diabetic patients following intravenous glucose",
    "provocations. J Clin Pharmacol. 2007;47(9):1159-1171.",
    "doi:10.1177/0091270007304457 (as reprinted, converted to hours, in",
    "Jauslin 2011 Table I).",
    sep = " "
  )
  vignette <- "Jauslin_2011_glucose_insulin"
  dosing <- "depot"

  units <- list(
    time = "h (time zero = 6:30 a.m. clock time on the first study day)",
    dosing = "g of meal carbohydrate (62.5 g per 500-kcal meal, 12.5 g per 100-kcal snack in the source study)",
    concentration = "glucose Gc in mmol/L; insulin Ic in pmol/L (central glucose amount in mmol, insulin amount in pmol)"
  )

  paper_specific_parameters <- c("lpow_glucose_insulin_secretion", "lsincr")

  compartmentData <- list(
    depot = list(
      analyte = "meal carbohydrate (as glucose)",
      units = "g",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "meal carbohydrate (as glucose) in transit",
      units = "g",
      specimen = "administration site",
      verified = TRUE
    ),
    glucose = list(
      analyte = "glucose",
      units = "mmol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "glucose",
      units = "mmol",
      specimen = "tissue",
      verified = TRUE
    ),
    effect_glucose = list(
      analyte = "glucose effect on insulin secretion",
      units = "mmol/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    insulin = list(
      analyte = "insulin",
      units = "pmol",
      specimen = "plasma",
      verified = TRUE
    ),
    effect_insulin = list(
      analyte = "insulin effect on glucose elimination",
      units = "pmol/L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 59L,
    n_studies = 1L,
    age_range = "57 +/- 7 years (mean +/- SD)",
    weight_range = "90 +/- 12 kg (mean +/- SD); BMI 30 +/- 3 kg/m^2",
    sex_female_pct = 23.7,
    race_ethnicity = "56 Caucasian, 3 Maori",
    disease_state = "Type 2 diabetes mellitus diagnosed >= 3 months before the study (mean duration 7 +/- 5 years; screening glucose 8.1 +/- 1.8 mmol/L, HbA1c 7.5 +/- 1.0%); diet-controlled or after a 3-week washout of oral hypoglycaemics; placebo / pre-treatment data only.",
    dose_range = "24-hour meal test: 500-kcal meals (62.5 g carbohydrate) at nominal 8 a.m., 2 p.m. and 8 p.m. and 100-kcal snacks (12.5 g carbohydrate) at 11 a.m., 5 p.m. and 11 p.m., each 50% carbohydrate / 30% fat / 20% protein; breakfast times ranged 6:30-9:56 a.m.",
    regions = "Germany and New Zealand (multicentre, Hoffmann-La Roche)",
    notes = "59 patients (14 female, 45 male); 38 glucose and insulin samples per patient (every 0.5 h for 16 h, then every 2 h to 24 h). External validation (not used for estimation): 18 placebo-treated type 2 diabetic patients, 14-hour meal test with three meals of 90.7-92.7 g carbohydrate at 8 a.m., 1 p.m. and 6 p.m."
  )

  paper_specific_compartments <- c("effect_glucose")

  ini({
    # ---------------------------------------------------------------------
    # Glucose submodel (Jauslin 2011 Table I). Typical values not in bold
    # are fixed to Silber 2007 (Table I footnote), converted to hours.
    # ---------------------------------------------------------------------
    lrbase_glucose <- log(8.8); label("Steady-state (baseline) glucose concentration GSS (mmol/L)") # Table I 'GSS' 8.8 mmol/L (estimated)
    lvc_glucose <- fixed(log(9.33)); label("Central glucose volume of distribution VG (L)") # Table I 'VG' 9.33 L (Silber 2007)
    lvp <- fixed(log(8.56)); label("Peripheral glucose volume of distribution VP (L)") # Table I 'VP' 8.56 L (Silber 2007)
    lcl_glucose_insulin_independent <- fixed(log(1.722)); label("Insulin-independent glucose clearance CLG (L/h)") # Table I 'CLG' 1.722 L/h (Silber 2007)
    lcl_glucose_insulin_dependent <- log(0.0743); label("Insulin-dependent glucose clearance CLGI ((L/h)/(pmol/L))") # Table I 'CLGI' 0.0743 (L/h)/(pmol/L) (estimated)
    lq <- fixed(log(26.52)); label("Glucose intercompartmental clearance Q (L/h)") # Table I 'Q' 26.52 L/h (Silber 2007)
    lke0_glucose <- log(0.738); label("Glucose effect-compartment equilibration rate constant kGE (1/h)") # Table I 'kGE' 0.738 /h (estimated)
    lfdepot <- log(0.776); label("Bioavailability of meal carbohydrate as glucose BIOG (fraction)") # Table I 'BIOG' 77.6% (estimated)
    lka <- log(0.906); label("Glucose absorption rate constant ka, depot -> transit -> central (1/h)") # Table I 'ka' 0.906 /h (estimated)
    lsincr <- log(0.0994); label("Incretin slope S_incr on the transit-compartment glucose amount (1/g)") # Table I prints 'Sincr' 0.994 /g; encoded as 0.0994 /g (ten-fold decimal correction reproducing Figure 5; see vignette Errata)

    # ---------------------------------------------------------------------
    # Insulin submodel (Table I)
    # ---------------------------------------------------------------------
    lrbase_insulin <- log(60); label("Steady-state (baseline) insulin concentration ISS (pmol/L)") # Table I 'ISS' 60 pmol/L (estimated)
    lvc_insulin <- fixed(log(6.09)); label("Insulin volume of distribution VI (L)") # Table I 'VI' 6.09 L (Silber 2007)
    lcl_insulin <- fixed(log(73.2)); label("Insulin clearance CLI (L/h)") # Table I 'CLI' 73.2 L/h (Silber 2007)
    lke0_insulin <- log(0.4638); label("Insulin effect-compartment equilibration rate constant kIE (1/h)") # Table I 'kIE' 0.4638 /h (estimated)
    lpow_glucose_insulin_secretion <- fixed(log(1.42)); label("Power of the glucose effect on insulin secretion IPRG (unitless)") # Table I 'IPRG' 1.42 (Silber 2007)

    # ---------------------------------------------------------------------
    # Nighttime surge-function modulator on baseline insulin secretion
    # (Methods Eqs 2-3; Table I).
    # ---------------------------------------------------------------------
    surge_amp <- -0.24; label("Surge modulation amplitude MA on baseline insulin secretion, negative = inhibition (fraction)") # Table I 'MA' -24% (estimated)
    lsurge_width <- log(2.3); label("Surge modulation width MW (h)") # Table I 'MW' 2.3 h (estimated)
    ltacro <- log(18.7); label("Time of maximal modulation MTmax, hours after 6:30 a.m. (h)") # Table I 'MTmax' 18.7 h, about 1:10 a.m. (footnote a: time 0 = 6:30 a.m.)
    surge_shape <- fixed(4); label("Surge-function shape exponent N (unitless)") # Methods: N = 2, 4, 6 evaluated; Results: final model N = 4

    # ---------------------------------------------------------------------
    # Interindividual variability (Table I 'IIV, %'), variance = (CV/100)^2.
    # VG / Q / VI are a fixed correlated block (Silber 2007):
    # cov = r * SD1 * SD2 with Corr VG-Q -0.75, VG-VI 0.71, Q-VI -0.35.
    # ---------------------------------------------------------------------
    etalvc_glucose + etalq + etalvc_insulin ~ fixed(c(
      0.09,
      -0.19125, 0.7225,
      0.08733, -0.121975, 0.1681
    )) # Table I VG 30%, Q 85%, VI 41% with the Table I correlations (Silber 2007)
    etalvp ~ fixed(0.09) # Table I VP IIV 30% (Silber 2007)
    etalcl_glucose_insulin_independent ~ fixed(0.3481) # Table I CLG IIV 59% (Silber 2007)
    etalcl_insulin ~ fixed(0.0841) # Table I CLI IIV 29% (Silber 2007)
    etalpow_glucose_insulin_secretion ~ fixed(0.1225) # Table I IPRG IIV 35% (Silber 2007)
    etalrbase_glucose ~ 0.0196 # Table I GSS IIV 14%
    etalcl_glucose_insulin_dependent ~ 0.2304 # Table I CLGI IIV 48%
    etalke0_glucose ~ 0.2809 # Table I kGE IIV 53%
    etalka ~ 0.0361 # Table I ka IIV 19%
    etalsincr ~ 0.1225 # Table I Sincr IIV 35%
    etalrbase_insulin ~ 0.2401 # Table I ISS IIV 49%
    etalke0_insulin ~ 0.2025 # Table I kIE IIV 45%

    # ---------------------------------------------------------------------
    # Residual error: additive on log-transformed data (Methods), i.e.
    # log-normal with SD = RES.
    # ---------------------------------------------------------------------
    expSd_Gc <- 0.107; label("Log-scale residual SD on glucose RESG (unitless)") # Table I 'RESG' 10.7%
    expSd_Ic <- 0.258; label("Log-scale residual SD on insulin RESI (unitless)") # Table I 'RESI' 25.8%
  })

  model({
    # Individual parameters
    gss <- exp(lrbase_glucose + etalrbase_glucose)
    vc_glucose <- exp(lvc_glucose + etalvc_glucose)
    vp <- exp(lvp + etalvp)
    cl_glucose_insulin_independent <- exp(lcl_glucose_insulin_independent + etalcl_glucose_insulin_independent)
    cl_glucose_insulin_dependent <- exp(lcl_glucose_insulin_dependent + etalcl_glucose_insulin_dependent)
    q <- exp(lq + etalq)
    ke0_glucose <- exp(lke0_glucose + etalke0_glucose)
    fdepot <- exp(lfdepot)
    ka <- exp(lka + etalka)
    sincr <- exp(lsincr + etalsincr)
    iss <- exp(lrbase_insulin + etalrbase_insulin)
    vc_insulin <- exp(lvc_insulin + etalvc_insulin)
    cl_insulin <- exp(lcl_insulin + etalcl_insulin)
    ke0_insulin <- exp(lke0_insulin + etalke0_insulin)
    pow_glucose_insulin_secretion <- exp(lpow_glucose_insulin_secretion + etalpow_glucose_insulin_secretion)
    surge_width <- exp(lsurge_width)
    tacro <- exp(ltacro)

    # Molar mass of glucose (g/mol): converts the absorbed carbohydrate (g)
    # into the central glucose amount (mmol). Not printed by the paper.
    mw_glucose <- 180.16

    # Constant endogenous glucose production at the fasting steady state
    # (Appendix Eq 5) and baseline insulin secretion (Eq 9).
    gprod <- gss * (cl_glucose_insulin_independent + cl_glucose_insulin_dependent * iss)
    isec0 <- iss * cl_insulin

    # Surge-function modulator (Methods Eqs 2-3). The paper evaluates it at
    # clock time t (0 = 6:30 a.m.), a single surge at tacro = 18.7 h. Before
    # tacro - 12 h the literal single-surge distance is used (no surge on the
    # night before the study); from tacro - 12 h on, the distance is wrapped
    # into [-12, 12) h so the surge recurs every night. The two forms agree
    # exactly for 0 <= t < tacro + 12 h (the whole 24-h study), and the wrap
    # is continuous because the shape exponent is even.
    tsurge <- t - tacro
    if (tsurge >= -12) {
      tsurge <- tsurge - 24 * floor((tsurge + 12) / 24)
    }
    msurge <- surge_amp / ((abs(tsurge) / surge_width)^surge_shape + 1)

    # Insulin secretion (Eqs 8-11): baseline x surge modulator x glucose
    # power control GCM x linear incretin term in the transit glucose (g).
    gcm <- (effect_glucose / gss)^pow_glucose_insulin_secretion
    iabsg <- 1 + sincr * transit1
    isec <- isec0 * (1 + msurge) * gcm * iabsg

    # Glucose submodel (Eqs 1-4, 6)
    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - ka * transit1
    d/dt(glucose) <- ka * transit1 * 1000 / mw_glucose + gprod + q / vp * peripheral1 -
      (cl_glucose_insulin_independent + cl_glucose_insulin_dependent * effect_insulin + q) * glucose / vc_glucose
    d/dt(peripheral1) <- q * (glucose / vc_glucose - peripheral1 / vp)
    d/dt(effect_glucose) <- ke0_glucose * glucose / vc_glucose - ke0_glucose * effect_glucose

    # Insulin submodel (Eqs 7, 12)
    d/dt(insulin) <- isec - cl_insulin / vc_insulin * insulin
    d/dt(effect_insulin) <- ke0_insulin * insulin / vc_insulin - ke0_insulin * effect_insulin

    f(depot) <- fdepot

    # Fasting steady-state initial conditions (Eqs 3, 4, 6, 7, 12)
    glucose(0) <- gss * vc_glucose
    peripheral1(0) <- gss * vp
    effect_glucose(0) <- gss
    insulin(0) <- iss * vc_insulin
    effect_insulin(0) <- iss

    Gc <- glucose / vc_glucose
    Ic <- insulin / vc_insulin
    Gc ~ lnorm(expSd_Gc)
    Ic ~ lnorm(expSd_Ic)
  })
}
