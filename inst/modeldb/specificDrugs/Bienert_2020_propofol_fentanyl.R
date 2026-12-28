Bienert_2020_propofol_fentanyl <- function() {
  description <- paste(
    "Joint population PK/PD model of propofol and fentanyl during total",
    "intravenous anesthesia for abdominal aortic surgery, with the cardiac",
    "output (CO) driving the elimination and distribution clearances of both",
    "drugs (Bienert 2020). Each drug follows a three-compartment mamillary",
    "model whose CL, Q1 and Q2 are scaled by CO(t) / 6.5 L/min. CO follows an",
    "empirical linear time course, CO(t) = CO0 + alphaCO * t up to 300 min",
    "and constant thereafter, whose slope alphaCO falls linearly with age",
    "(-3.23 % per year, centred at 60 years) and is 50.9 % lower in Study II.",
    "Both drugs share one effect-compartment equilibration rate constant, and",
    "the Bispectral Index (BIS) is linked to the two effect-site concentrations",
    "through an additive (no-interaction) Emax model with Emax and the Hill",
    "coefficient fixed to 1: BIS = BIS0 / (1 + Ce_propofol / Ce50_propofol +",
    "Ce_fentanyl / Ce50_fentanyl). Observed outputs are propofol and fentanyl",
    "plasma concentrations, BIS and CO.",
    sep = " "
  )
  reference <- paste(
    "Bienert A, Sobczynski P, Mlodawska K, Hartmann-Sobczynska R,",
    "Grzeskowiak E, Wiczling P. (2020). The influence of cardiac output on",
    "propofol and fentanyl pharmacokinetics and pharmacodynamics in patients",
    "undergoing abdominal aortic surgery. J Pharmacokinet Pharmacodyn",
    "47(6):583-596. doi:10.1007/s10928-020-09712-1. PMCID: PMC7652808.",
    sep = " "
  )
  vignette <- "Bienert_2020_propofol_fentanyl"
  units <- list(
    time = "min",
    dosing = "mg (propofol, cmt central); ug (fentanyl, cmt central_fentanyl)",
    concentration = "mg/L (propofol); ug/L = ng/mL (fentanyl)"
  )
  dosing <- c("central", "central_fentanyl")
  # Time is minutes: every clearance in Table 3 is in L/min, ke0 is per
  # minute and the CO plateau time in Eq. 2 is 300 min. The CO slope alphaCO
  # is tabulated in (L/min)/h and is divided by 60 inside model(). The model
  # clock t is the time since the start of anesthesia (the first drug
  # administration), because Eq. 2 evaluates CO at the absolute time t.

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear effect on the CO slope alphaCO, -3.23 % per year (Table 3,",
        "betaAGE). The centring age is not printed; 60 years reproduces the",
        "paper's own simulations (Figure 6 context-sensitive decrement times",
        "and the decrement times quoted in the Results) and is used here.",
        "Cohort median 64 years, range 51-80 (Table 1). The linear form",
        "makes alphaCO negative above about 91 years; the model was fitted",
        "on ages 51-80."
      ),
      source_name = "AGE"
    ),
    STUDY_BIENERT2020 = list(
      description = paste(
        "Study indicator: 1 = Study II (the Bienert 2020 cohort with more",
        "frequent CO and drug-concentration sampling), 0 = Study I (the",
        "earlier cohort of Wiczling et al. 2016, Biopharm Drug Dispos",
        "37:252)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study I)",
      notes = paste(
        "Multiplies alphaCO by (1 + betaSTUDY) = 1 - 0.509 for Study II",
        "(Table 3). The paper names the studies 'Study I' and 'Study II';",
        "Table 1S lists 11 patients in each."
      ),
      source_name = "STUDY"
    )
  )

  compartmentData <- list(
    central = list(analyte = "propofol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "propofol", units = "mg", specimen = "not applicable", verified = TRUE),
    peripheral2 = list(analyte = "propofol", units = "mg", specimen = "not applicable", verified = TRUE),
    effect = list(analyte = "propofol", units = "mg/L", specimen = "not applicable", verified = TRUE),
    central_fentanyl = list(analyte = "fentanyl", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1_fentanyl = list(analyte = "fentanyl", units = "ug", specimen = "not applicable", verified = TRUE),
    peripheral2_fentanyl = list(analyte = "fentanyl", units = "ug", specimen = "not applicable", verified = TRUE),
    effect_fentanyl = list(analyte = "fentanyl", units = "ug/L", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 22L,
    n_studies = 2L,
    age_range = "51-80 years (median 64)",
    weight_range = "57.5-105 kg (median 70)",
    height_range = "164-185 cm (median 170)",
    bmi_range = "18.1-35.9 kg/m^2 (median 24.8)",
    disease_state = paste(
      "ASA III adults undergoing elective major abdominal aortic surgery",
      "under propofol-fentanyl total intravenous anesthesia; excluded:",
      "previous cardiac surgery, ejection fraction < 40 %, valvular heart",
      "disease, recent myocardial infarction, significant renal or hepatic",
      "dysfunction, CNS disease, morbid obesity."
    ),
    dose_range = paste(
      "Fentanyl 1.5 ug/kg IV bolus at induction, then 2-3 ug/kg whenever",
      "analgesia was inadequate; propofol by target-controlled infusion",
      "(Diprifusor) started 5 min after the first fentanyl dose, titrated",
      "to BIS 40-60 and continued in the ICU until extubation."
    ),
    regions = "Poland (Poznan)",
    baseline_hemodynamics = paste(
      "Average CO 8.2 L/min (5.0-11), cardiac index 3.8 L/min/m^2",
      "(2.5-4.6), heart rate 75.4 beats/min (Table 1; FloTrac/Vigileo",
      "pulse-contour measurement)."
    ),
    notes = paste(
      "Pooled analysis of two studies with identical clinical procedures",
      "(Study I, n = 11, Wiczling et al. 2016; Study II, n = 11), Table 1S.",
      "Sex distribution is not reported. NONMEM 7.4, FOCE with interaction;",
      "300-replicate nonparametric bootstrap; prediction-corrected VPCs."
    )
  )

  ini({
    # Propofol three-compartment PK (Table 3). CL, Q1 and Q2 are the values
    # at the reference cardiac output of 6.5 L/min (Eq. 3).
    lvc <- log(2.42)
    label("Propofol central volume VC,P (L)") # Table 3: VC,P = 2.42 L (RSE 40.8%)
    lcl <- log(1.54)
    label("Propofol elimination clearance CLP at CO = 6.5 L/min (L/min)") # Table 3: ClP = 1.54 L/min (RSE 9.2%)
    lq <- log(1.89)
    label("Propofol fast distribution clearance Q1,P at CO = 6.5 L/min (L/min)") # Table 3: Q1,P = 1.89 L/min (RSE 24.7%)
    lvp <- log(54.4)
    label("Propofol fast peripheral volume VT1,P (L)") # Table 3: VT1,P = 54.4 L (RSE 31.6%)
    lq2 <- log(0.607)
    label("Propofol slow distribution clearance Q2,P at CO = 6.5 L/min (L/min)") # Table 3: Q2,P = 0.607 L/min (RSE 19.6%)
    lvp2 <- log(482)
    label("Propofol slow peripheral volume VT2,P (L)") # Table 3: VT2,P = 482 L (RSE 33.2%)

    # Fentanyl three-compartment PK (Table 3).
    lvc_fentanyl <- log(25.8)
    label("Fentanyl central volume VC,F (L)") # Table 3: VC,F = 25.8 L (RSE 28.7%)
    lcl_fentanyl <- log(0.569)
    label("Fentanyl elimination clearance CLF at CO = 6.5 L/min (L/min)") # Table 3: CLF = 0.569 L/min (RSE 45.7%)
    lq_fentanyl <- log(5.78)
    label("Fentanyl fast distribution clearance Q1,F at CO = 6.5 L/min (L/min)") # Table 3: Q1,F = 5.78 L/min (RSE 16.3%)
    lvp_fentanyl <- log(98.9)
    label("Fentanyl fast peripheral volume VT1,F (L)") # Table 3: VT1,F = 98.9 L (RSE 16.6%)
    lq2_fentanyl <- log(1.48)
    label("Fentanyl slow distribution clearance Q2,F at CO = 6.5 L/min (L/min)") # Table 3: Q2,F = 1.48 L/min (RSE 17.4%)
    lvp2_fentanyl <- log(478)
    label("Fentanyl slow peripheral volume VT2,F (L)") # Table 3: VT2,F = 478 L (RSE 46.2%)

    # Pharmacodynamics: BIS (Eq. 1). Emax, the Hill coefficient gamma and
    # the interaction term alpha are fixed (Methods; Results 'Eq. 1 with
    # alpha fixed to 0').
    le0 <- log(88.6)
    label("Baseline BIS0, fully awake; BIS units (unitless)") # Table 3: BIS0 = 88.6 (RSE 3.6%)
    lec50 <- log(2.25)
    label("Propofol effect-site concentration for half-maximal BIS decrease Ce50,P (mg/L)") # Table 3: Ce50,P = 2.25 mg/L (RSE 12.0%)
    lec50_fentanyl <- log(8.77)
    label("Fentanyl effect-site concentration for half-maximal BIS decrease Ce50,F (ng/mL)") # Table 3: Ce50,F = 8.77 ng/ml (RSE 124%)
    lke0 <- log(0.105)
    label("Effect-compartment equilibration rate constant, shared ke0,P = ke0,F (1/min)") # Table 3: ke0P = ke0F = 0.105 (unit printed 'L/min'; a rate constant, 1/min)
    emax <- fixed(1)
    label("Maximal fractional BIS decrease Emax (unitless)") # Methods after Eq. 1: Emax fixed to 1
    hill <- fixed(1)
    label("Hill coefficient gamma (unitless)") # Methods after Eq. 1: gamma also fixed to 1
    greco_int <- fixed(0)
    label("Propofol-fentanyl interaction term alpha; 0 = additive (unitless)") # Results PK/PD model: Eq. 1 with alpha fixed to 0

    # Cardiac output time course (Eq. 2) and its covariates (Table 3).
    lrbase_co <- log(5.59)
    label("Baseline cardiac output CO0 (L/min)") # Table 3: C00 = 5.59 L/min (RSE 4.5%)
    lslope_co <- log(1.09)
    label("Linear rate of change of cardiac output alphaCO, Study I at age 60 ((L/min)/h)") # Table 3: alphaCO = 1.09 (L/min)/h (RSE 15.2%)
    cov_age_slope_co <- -0.0323
    label("Linear age effect on alphaCO; centred at 60 years (1/year)") # Table 3: betaAGE = -3.23 %/year (RSE 24.2%)
    cov_study_slope_co <- -0.509
    label("Fractional change in alphaCO in Study II vs Study I (fraction)") # Table 3: betaSTUDY = -50.9 % (RSE 27.5%)

    # Inter-individual variability (Eq. 4, log-normal). Table 3 gives %CV;
    # omega^2 = log(1 + CV^2). Q2, VT2, BIS0 and the covariate effects carry
    # no IIV ('-' in Table 3).
    etalvc ~ 0.8822 # Table 3: VC,P 119 %CV -> log(1 + 1.19^2)
    etalcl ~ 0.1329 # Table 3: ClP 37.7 %CV -> log(1 + 0.377^2)
    etalq ~ 0.6142 # Table 3: Q1,P 92.1 %CV -> log(1 + 0.921^2)
    etalvp ~ 0.2113 # Table 3: VT1,P 48.5 %CV -> log(1 + 0.485^2)
    etalvc_fentanyl ~ 0.1329 # Table 3: VC,F 37.7 %CV -> log(1 + 0.377^2)
    etalcl_fentanyl ~ 0.2410 # Table 3: CLF 52.2 %CV -> log(1 + 0.522^2)
    etalq_fentanyl ~ 0.2584 # Table 3: Q1,F 54.3 %CV -> log(1 + 0.543^2)
    etalvp_fentanyl ~ 0.1625 # Table 3: VT1,F 42.0 %CV -> log(1 + 0.420^2)
    etalec50 ~ 0.1988 # Table 3: Ce50,P 46.9 %CV -> log(1 + 0.469^2)
    etalec50_fentanyl ~ 0.9116 # Table 3: Ce50,F 122 %CV -> log(1 + 1.22^2)
    etalke0 ~ 1.0280 # Table 3: ke0 134 %CV -> log(1 + 1.34^2)
    etalrbase_co ~ 0.0362 # Table 3: CO0 19.2 %CV -> log(1 + 0.192^2)
    etalslope_co ~ 0.1682 # Table 3: alphaCO 42.8 %CV -> log(1 + 0.428^2)

    # Residual error (Eq. 5): proportional for both concentrations,
    # additive for BIS and CO.
    propSd <- 0.386
    label("Proportional residual error, propofol concentration (fraction)") # Table 3: sigma2P = 38.6 %CV
    propSd_fentanyl <- 0.310
    label("Proportional residual error, fentanyl concentration (fraction)") # Table 3: sigma2F = 31.0 %CV
    addSd_BIS <- 8.42
    label("Additive residual error, BIS; BIS units (unitless)") # Table 3: sigmaBIS = 8.42
    addSd_co <- 1.41
    label("Additive residual error, cardiac output (L/min)") # Table 3: sigmaCO = 1.41 L/min
  })

  model({
    # Cardiac output (Eq. 2). alphaCO is in (L/min)/h, so the elapsed time
    # in minutes is divided by 60; CO is held at its 300-min value after
    # 300 min. The age and study effects on alphaCO are multiplicative
    # linear terms (Figure 5 shows both study lines linear in age with a
    # constant Study II / Study I ratio).
    rbase_co <- exp(lrbase_co + etalrbase_co)
    slope_co <- exp(lslope_co + etalslope_co) *
      (1 + cov_age_slope_co * (AGE - 60)) *
      (1 + cov_study_slope_co * STUDY_BIENERT2020)
    t_co <- t
    if (t > 300) {
      t_co <- 300
    }
    co <- rbase_co + slope_co * t_co / 60

    # CO scales the elimination and both distribution clearances of each
    # drug proportionally, relative to 6.5 L/min (Eq. 3).
    f_co <- co / 6.5

    # Propofol
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl) * f_co
    q <- exp(lq + etalq) * f_co
    vp <- exp(lvp + etalvp)
    q2 <- exp(lq2) * f_co
    vp2 <- exp(lvp2)

    # Fentanyl
    vc_fentanyl <- exp(lvc_fentanyl + etalvc_fentanyl)
    cl_fentanyl <- exp(lcl_fentanyl + etalcl_fentanyl) * f_co
    q_fentanyl <- exp(lq_fentanyl + etalq_fentanyl) * f_co
    vp_fentanyl <- exp(lvp_fentanyl + etalvp_fentanyl)
    q2_fentanyl <- exp(lq2_fentanyl) * f_co
    vp2_fentanyl <- exp(lvp2_fentanyl)

    # Shared effect-site equilibration (one ke0 with one eta for both drugs)
    ke0 <- exp(lke0 + etalke0)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    kel_fentanyl <- cl_fentanyl / vc_fentanyl
    k12_fentanyl <- q_fentanyl / vc_fentanyl
    k21_fentanyl <- q_fentanyl / vp_fentanyl
    k13_fentanyl <- q2_fentanyl / vc_fentanyl
    k31_fentanyl <- q2_fentanyl / vp2_fentanyl

    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    d/dt(central_fentanyl) <- -(kel_fentanyl + k12_fentanyl + k13_fentanyl) * central_fentanyl +
      k21_fentanyl * peripheral1_fentanyl + k31_fentanyl * peripheral2_fentanyl
    d/dt(peripheral1_fentanyl) <- k12_fentanyl * central_fentanyl - k21_fentanyl * peripheral1_fentanyl
    d/dt(peripheral2_fentanyl) <- k13_fentanyl * central_fentanyl - k31_fentanyl * peripheral2_fentanyl

    # Propofol mg / L = mg/L; fentanyl ug / L = ng/mL.
    Cc <- central / vc
    Cc_fentanyl <- central_fentanyl / vc_fentanyl

    d/dt(effect) <- ke0 * (Cc - effect)
    d/dt(effect_fentanyl) <- ke0 * (Cc_fentanyl - effect_fentanyl)

    # BIS (Eq. 1): Greco-type interaction surface on the normalised
    # effect-site concentrations. With alpha = 0, Emax = 1 and gamma = 1 it
    # reduces to BIS = BIS0 / (1 + Ce,P / Ce50,P + Ce,F / Ce50,F).
    e0 <- exp(le0)
    ec50 <- exp(lec50 + etalec50)
    ec50_fentanyl <- exp(lec50_fentanyl + etalec50_fentanyl)
    u_prop <- effect / ec50
    u_fent <- effect_fentanyl / ec50_fentanyl
    inter <- u_prop + u_fent + greco_int * u_prop * u_fent
    BIS <- e0 * (1 - emax * inter^hill / (1 + inter^hill))

    Cc ~ prop(propSd)
    Cc_fentanyl ~ prop(propSd_fentanyl)
    BIS ~ add(addSd_BIS)
    co ~ add(addSd_co)
  })
}
