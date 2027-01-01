Gomeni_2023_paliperidone_er <- function() {
  description <- paste(
    "Convolution-based one-compartment PK model for oral extended-release",
    "paliperidone (Invega OROS tablets) in healthy adult men (Gomeni 2023).",
    "The in vivo release is a double Weibull function of time after dose,",
    "r(t) = 1 - (FF * exp(-(t/TD)^SS) + (1 - FF) * exp(-(t/TD1)^SS1)); each",
    "Weibull process empties its own depot with the Weibull hazard, which is",
    "the ODE form of the convolution of Dose * dr/dt with the one-compartment",
    "unit impulse response. Fitted to digitised mean profiles (3-15 mg), so",
    "the model has no between-subject variability; the paper reports no",
    "residual-error estimate (proportional error fixed to zero). The",
    "second-process TD1 and SS1 printed in Table 1 are transposed and are",
    "encoded swapped (TD1 = 0.395 day, SS1 = 1.54), the reading that",
    "reproduces Figure 2a."
  )
  reference <- paste(
    "Gomeni R, Bressolle-Gomeni F. Convolution-based approach for modeling",
    "the paliperidone extended release and Long-Acting Injectable (LAI) PK of",
    "once-, and three-monthly products administration and for optimizing the",
    "development of new LAI products. J Pharmacokinet Pharmacodyn.",
    "2023;50(2):89-96. doi:10.1007/s10928-022-09835-7. Parameter values from",
    "Table 1 (ER column); units and structure from the NONMEM control stream",
    "of Supplementary Material 1."
  )
  vignette <- "Gomeni_2023_paliperidone"
  units <- list(time = "day", dosing = "mg", concentration = "ng/mL")

  # The dose is recorded on both depots and split between them by frel.
  dosing <- c("depot", "depot2")

  compartmentData <- list(
    depot = list(
      analyte = "paliperidone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot2 = list(
      analyte = "paliperidone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "paliperidone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 45L,
    n_studies = 1L,
    studies = paste(
      "Open-label, randomised, five-treatment, five-period crossover dose",
      "proportionality study of paliperidone ER 3, 6, 9, 12 and 15 mg",
      "(EMEA 2007 Invega scientific discussion)."
    ),
    sex_female_pct = 0,
    disease_state = "Healthy adult men",
    dose_range = "3, 6, 9, 12 and 15 mg single oral doses",
    regions = "Not reported",
    notes = paste(
      "Fitted to the published MEAN concentration-time profile at each dose,",
      "digitised with ScanIt 2.0; each dose level was treated as an",
      "'individual' in NONMEM. Age and weight are not reported in Gomeni 2023."
    )
  )

  ini({
    # Table 1 prints TD and TD1 with the unit '(h)', but the analysis time
    # unit is days (Supplementary Material 1 doses every 30 * 3 time units;
    # Figures 2 and 3 are in days). The rate scalers are the reciprocals of
    # the printed 63.2%-release times.
    lrate_weibull <- log(1 / 0.864); label("First-process Weibull release rate scaler 1/TD (1/day)") # Table 1 ER: TD = 0.864 (RSE 0.70%), unit printed '(h)', analysed in days
    lshape_weibull <- log(8.71); label("First-process Weibull release shape SS (unitless)") # Table 1 ER: SS = 8.71 (RSE 1.20%)
    lrate_weibull_depot2 <- log(1 / 0.395); label("Second-process Weibull release rate scaler 1/TD1 (1/day)") # Table 1 ER prints SS1 = 0.395 (RSE 1.90%); transposed with TD1, see vignette Errata
    lshape_weibull_depot2 <- log(1.54); label("Second-process Weibull release shape SS1 (unitless)") # Table 1 ER prints TD1 = 1.54 (RSE 0.80%); transposed with SS1, see vignette Errata
    logitfrel <- log(0.309 / (1 - 0.309)); label("Fraction of the dose released by the first process FF; logit scale (unitless)") # Table 1 ER: FF = 0.309 (RSE 3.20%), printed '(%)' but a 0-1 fraction

    # Unit impulse response (apparent disposition)
    lcl <- log(15.13 * 24); label("Apparent clearance CL/F (L/day)") # Table 1 ER: CL/F = 15.13 L/h (RSE 1.50%) x 24 h/day
    lvc <- log(446); label("Apparent volume of distribution V/F (L)") # Table 1 ER: V/F = 446 L (RSE 2.10%)

    # The paper reports no random-effect or residual-error estimates for the
    # ER fit (Methods: proportional residual error).
    propSd <- fixed(0); label("Proportional residual error, not published (fraction)") # Not reported in Gomeni 2023; fixed(0)
  })

  model({
    rate_weibull <- exp(lrate_weibull)
    shape_weibull <- exp(lshape_weibull)
    rate_weibull_depot2 <- exp(lrate_weibull_depot2)
    shape_weibull_depot2 <- exp(lshape_weibull_depot2)
    frel <- expit(logitfrel)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc

    # Weibull release hazards h(t) = shape * rate * (rate * t)^(shape - 1);
    # a depot emptying with h(t) releases Dose * dr/dt of its process
    # exactly, which is Eq. 3 with the analytic derivative of Eq. 5. Time
    # after dose is floored because the power term is evaluated at t = 0.
    tr1 <- max(tad(depot), 1e-6)
    tr2 <- max(tad(depot2), 1e-6)
    h1 <- shape_weibull * rate_weibull * (rate_weibull * tr1)^(shape_weibull - 1)
    h2 <- shape_weibull_depot2 * rate_weibull_depot2 * (rate_weibull_depot2 * tr2)^(shape_weibull_depot2 - 1)

    d/dt(depot) <- -h1 * depot
    d/dt(depot2) <- -h2 * depot2
    d/dt(central) <- h1 * depot + h2 * depot2 - kel * central

    f(depot) <- frel
    f(depot2) <- 1 - frel

    # Dose in mg over volume in L gives mg/L; x 1000 for ng/mL (the control
    # stream doses DOSE * 1000 in ug).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
