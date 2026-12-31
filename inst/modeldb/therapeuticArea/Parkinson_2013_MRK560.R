Parkinson_2013_MRK560 <- function() {
  description <- paste(
    "Preclinical (Tg2576 transgenic mouse). Semi-mechanistic PK/PD model of",
    "age-dependent amyloid-beta accumulation and gamma-secretase inhibition",
    "by MRK-560 in a mouse model of amyloid deposition. A two-compartment",
    "plasma PK model with first-order absorption and dose-dependent",
    "bioavailability drives an instantaneous total-brain concentration, which",
    "inhibits the production of soluble brain Abeta40 in an indirect-response",
    "(turnover) model. Amyloid progression (AP) is an age-driven logistic",
    "function that stimulates soluble Abeta40 production, and the drug IC50",
    "rises in proportion to AP so that efficacy falls as the mouse ages",
    "(model C of the paper). Soluble Abeta40 in turn drives production of a",
    "slowly-turning-over insoluble Abeta40 pool (t1/2 ~ 30 days) through an",
    "age-dependent scaling function.",
    sep = " "
  )
  reference <- paste(
    "Parkinson J, Visser SAG, Jarvis P, Pollard C, Valentin JP, Yates JWT,",
    "Ewart L (2013). Modeling of age-dependent amyloid accumulation and",
    "gamma-secretase inhibition of soluble and insoluble Abeta in a",
    "transgenic mouse model of amyloid deposition. Pharmacol Res Perspect",
    "1(2):e00012. doi:10.1002/prp2.12.",
    sep = " "
  )
  vignette <- "Parkinson_2013_MRK560"

  paper_specific_parameters <- c(
    "f_dose_exp",
    "f_dose_int",
    "f_dose_slope",
    "leci_insol",
    "leci_sol",
    "lpslope_insol",
    "lpslope_sol"
  )
  units <- list(time = "h", dosing = "umol/kg", concentration = "umol/L")

  # Soluble and insoluble brain Abeta40 are turnover states measured as
  # pg/mg of brain tissue homogenate (DEA and formic-acid fractions
  # respectively). They are legitimately non-canonical mechanistic states.
  paper_specific_compartments <- c(
    "abeta40sol_brain",
    "abeta40insol_brain"
  )

  compartmentData <- list(
    depot = list(analyte = "MRK-560", units = "umol/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "MRK-560", units = "umol/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "MRK-560", units = "umol/kg", specimen = "tissue", verified = TRUE),
    abeta40sol_brain = list(
      analyte = "soluble amyloid-beta 1-40 (DEA fraction)",
      units = "pg/mg",
      specimen = "tissue",
      verified = TRUE
    ),
    abeta40insol_brain = list(
      analyte = "insoluble amyloid-beta 1-40 (formic-acid fraction)",
      units = "pg/mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    PAGE = list(
      description = "Age of the mouse (postnatal age). Drives amyloid progression; the mouse ages during the simulation, so the model adds elapsed time to this baseline value.",
      units = "months",
      type = "continuous",
      notes = paste(
        "Mouse postnatal age at the start of the simulated interval, in",
        "months. Tg2576 ages studied ranged 3.5-26 months. The age-dependent",
        "amyloid-progression logistic (Eq. 3) and the soluble->insoluble",
        "scaling (Eq. 11) both use age; Eq. 11 is written on an hours scale",
        "(ECi2 = 7610 h)."
      ),
      source_name = "age"
    ),
    DOSE_MRK560_UMOLKG = list(
      description = "Administered MRK-560 dose level, used by the dose-dependent bioavailability function (Eq. 1) for vehicle-1 oral dosing.",
      units = "umol/kg",
      type = "continuous",
      notes = paste(
        "Set equal to the dose amount (umol/kg) on each record. Enters the",
        "vehicle-1 oral bioavailability F = theta1 + theta2 * DOSE^theta3",
        "(Table 2)."
      ),
      source_name = "dose"
    )
  )

  population <- list(
    species = "mouse (Tg2576 transgenic, female)",
    n_studies = 71,
    disease_state = "transgenic amyloid deposition (Tg2576, human APP Swedish mutation)",
    age_range = "3.5-26 months",
    dose_range = "0.5-70 umol/kg MRK-560, p.o. (and s.c.)",
    notes = paste(
      "Amyloid-progression data pooled from vehicle and untreated Tg2576 mice",
      "across 71 preclinical studies (23 MRK-560 studies in Table 1 plus 48",
      "additional studies from Appelkvist et al. 2011). PK characterised in",
      "C57BL/6, Tg2576 and wild-type littermates. Model C (Aalpha40-dependent",
      "IC50) is the final selected drug-effect model; it was fit to soluble",
      "and insoluble Abeta40 only (Abeta42 drug-effect data were incomplete)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # MRK-560 pharmacokinetics (Table 2). Clearances and volumes are per
    # kg; dose is umol/kg, so plasma concentration is in umol/L.
    # ------------------------------------------------------------------
    lka <- log(0.41) ; label("Absorption rate constant, oral (1/h)")  # Table 2 KA (oral) = 0.41 1/h; s.c. KA = 0.81 1/h (see Errata)
    lcl <- log(0.12) ; label("Clearance (L/h/kg)")  # Table 2 CL = 0.12 L/h/kg
    lvc <- log(0.28) ; label("Central volume (L/kg)")  # Table 2 V2 = 0.28 L/kg
    lq <- log(7.6) ; label("Intercompartmental clearance (L/h/kg)")  # Table 2 Q = 7.6 L/h/kg
    lvp <- log(2.9) ; label("Peripheral volume (L/kg)")  # Table 2 V3 = 2.9 L/kg
    lkpuu_brain <- log(0.31) ; label("Unbound brain:plasma partition coefficient, Eq. 2 theta4 (unitless)")  # Table 2 brain:plasma ratio = 0.31

    # Dose-dependent bioavailability for vehicle-1 oral dosing (Eq. 1):
    # F = f_dose_int + f_dose_slope * DOSE^f_dose_exp.
    f_dose_int <- fixed(0.1) ; label("Bioavailability intercept, vehicle 1, Eq. 1 theta1 (fraction)")  # Table 2 theta1 study-specific, range 0.0001-0.2; representative 0.1 used (see Errata)
    f_dose_slope <- 0.22 ; label("Bioavailability dose-slope, vehicle 1, Eq. 1 theta2 (unitless)")  # Table 2 theta2 = 0.22
    f_dose_exp <- 0.5 ; label("Bioavailability dose-exponent, vehicle 1, Eq. 1 theta3 (unitless)")  # Table 2 theta3 = 0.5

    # Fraction unbound in plasma and brain (Results; observed constants).
    fu_plasma <- fixed(0.004) ; label("Fraction unbound in plasma, Eq. 2 (fraction)")  # Results fu,pl = 0.4%
    fu_brain <- fixed(0.0067) ; label("Fraction unbound in brain, Eq. 2 (fraction)")  # Results fu,br = 0.67%

    # ------------------------------------------------------------------
    # Soluble Abeta40 amyloid progression and drug effect (model C,
    # Table 5). AP (Eq. 3) is a logistic function of age that sets the
    # drug-free soluble level; kin,sol = AP * kout,sol (Eq. 5).
    # ------------------------------------------------------------------
    lemax_sol <- log(6620) ; label("Soluble Abeta40 AP upper asymptote, alpha (pg/mg)")  # Table 5 Alpha = 6620 pg/mg
    leci_sol <- log(18.1) ; label("Soluble Abeta40 AP inflection age, ECi (month)")  # Table 5 ECi = 18.1 months
    lpslope_sol <- log(7.5) ; label("Soluble Abeta40 AP logistic slope, P (unitless)")  # Table 5 P = 7.5
    lrbase_sol <- log(57.1) ; label("Soluble Abeta40 baseline (young-animal floor) (pg/mg)")  # Table 5 Baseline, soluble = 57.1 pg/mg
    lkout_sol <- fixed(log(1.1)) ; label("Soluble Abeta40 loss rate constant, kout,sol (1/h)")  # Table 5 Kout,soluble = 1.1 1/h FIXED (Barten 2005, t1/2 = 38 min)
    limax <- log(0.86) ; label("Maximum relative inhibition of soluble Abeta40 production, Imax (fraction)")  # Table 5 Imax = 0.86
    lslope_ic50_abeta40 <- log(514) ; label("Slope of the Abeta40-level vs IC50 relationship, SL, Eq. 8 (unitless)")  # Table 5 IC50 slope (X) = 514

    # ------------------------------------------------------------------
    # Insoluble Abeta40 (model C, Table 5). Slowly-turning-over pool
    # produced in proportion to soluble Abeta40 via the age-dependent
    # SCALE logistic (Eqs. 9-11).
    # ------------------------------------------------------------------
    lemax_insol <- log(6.5) ; label("Insoluble SCALE upper asymptote, alpha2, Eq. 11 (unitless)")  # Table 5 Alpha2 = 6.5
    leci_insol <- log(7610) ; label("Insoluble SCALE inflection age, ECi2 (h)")  # Table 5 ECi2 = 7610 h
    lpslope_insol <- log(9.1) ; label("Insoluble SCALE logistic slope, P2 (unitless)")  # Table 5 P2 = 9.1
    lkout_insol <- log(0.001) ; label("Insoluble Abeta40 loss rate constant, kout,insol (1/h)")  # Table 5 Kout,insoluble = 0.001 1/h (t1/2 = 30.5 days)
    lrbase_insol <- log(28.9) ; label("Insoluble Abeta40 baseline (young-animal floor) (pg/mg)")  # Table 5 Baseline, insoluble = 28.9 pg/mg

    # Between-subject variability (Table 2 BSV%). omega2 = log(1 + CV^2).
    etalvc ~ 1.436 ; label("IIV on central volume (var)")  # Table 2 V2 BSV 179% -> log(1 + 1.79^2)
    etalvp ~ 0.223 ; label("IIV on peripheral volume (var)")  # Table 2 V3 BSV 50% -> log(1 + 0.50^2)
    etalkpuu_brain ~ 0.316 ; label("IIV on brain:plasma partition (var)")  # Table 2 brain:plasma BSV 61% -> log(1 + 0.61^2)

    # Residual error (Table 5), reported as a percentage -> proportional.
    propSd_abeta40sol <- 0.51 ; label("Proportional residual error, soluble Abeta40 (fraction)")  # Table 5 Residual error, soluble Abeta = 51%
    propSd_abeta40insol <- 0.83 ; label("Proportional residual error, insoluble Abeta40 (fraction)")  # Table 5 Residual error, insoluble Abeta = 83%
  })

  model({
    # --- MRK-560 plasma PK (two-compartment, first-order absorption) ---
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    kpuu <- exp(lkpuu_brain + etalkpuu_brain)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Dose-dependent bioavailability, vehicle-1 oral (Eq. 1).
    fdepot <- f_dose_int + f_dose_slope * DOSE_MRK560_UMOLKG^f_dose_exp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- fdepot

    # Plasma concentration (umol/L) and total brain concentration (Eq. 2).
    Cc <- central / vc
    cbr <- Cc * fu_plasma * kpuu / fu_brain

    # --- Age-dependent amyloid progression and drug effect (model C) ---
    # Age advances during the simulation. 730.5 h per month.
    age_m <- PAGE + t / 730.5
    age_h <- PAGE * 730.5 + t

    emax_sol <- exp(lemax_sol)
    eci_sol <- exp(leci_sol)
    pslope_sol <- exp(lpslope_sol)
    rbase_sol <- exp(lrbase_sol)
    kout_sol <- exp(lkout_sol)
    imax <- exp(limax)
    slope_ic50_abeta40 <- exp(lslope_ic50_abeta40)

    emax_insol <- exp(lemax_insol)
    eci_insol <- exp(leci_insol)
    pslope_insol <- exp(lpslope_insol)
    kout_insol <- exp(lkout_insol)
    rbase_insol <- exp(lrbase_insol)

    # Amyloid progression: logistic from the young-animal baseline floor to
    # the plateau alpha, inflecting at ECi (Eq. 3, with the baseline floor
    # and slope P that the main text specifies; see vignette Errata). AP is
    # the drug-free soluble Abeta40 level at a given age.
    ap <- rbase_sol + (emax_sol - rbase_sol) / (1 + (eci_sol / age_m)^pslope_sol)

    # kin,sol = AP * kout,sol (Eq. 5); IC50 = AP / SL (Eq. 8); model C
    # relative inhibition of production (Eq. 7).
    kin_sol <- ap * kout_sol
    ic50 <- ap / slope_ic50_abeta40
    inhib <- imax * cbr / (ic50 + cbr)

    # Age-dependent soluble->insoluble scaling (Eq. 11, reconstructed from
    # the paper's figures and Table 5; the published equation image is
    # incomplete). scale_insol maps the soluble Abeta40 ABOVE its baseline
    # into the insoluble pool, so that insoluble production holds the
    # measured insoluble baseline in young animals (vehicle-stable) and
    # reaches ~alpha2-fold scaling of the soluble increment in old animals.
    scale_insol <- emax_insol / (1 + (eci_insol / age_h)^pslope_insol)
    kin_insol <- (rbase_insol + (abeta40sol_brain - rbase_sol) * scale_insol) * kout_insol

    d/dt(abeta40sol_brain) <- kin_sol * (1 - inhib) - kout_sol * abeta40sol_brain
    d/dt(abeta40insol_brain) <- kin_insol - kout_insol * abeta40insol_brain

    # Initialise each pool at its drug-free steady state for the mouse's age
    # at the start of the interval (fast soluble turnover equilibrates to AP;
    # slow insoluble turnover must start at its age-appropriate level).
    ap0 <- rbase_sol + (emax_sol - rbase_sol) / (1 + (eci_sol / PAGE)^pslope_sol)
    scale0 <- emax_insol / (1 + (eci_insol / (PAGE * 730.5))^pslope_insol)
    abeta40sol_brain(0) <- ap0
    abeta40insol_brain(0) <- rbase_insol + (ap0 - rbase_sol) * scale0

    # --- Observations ---
    abeta40sol <- abeta40sol_brain
    abeta40insol <- abeta40insol_brain

    abeta40sol ~ prop(propSd_abeta40sol)
    abeta40insol ~ prop(propSd_abeta40insol)
  })
}
