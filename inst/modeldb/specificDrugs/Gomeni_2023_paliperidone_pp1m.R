Gomeni_2023_paliperidone_pp1m <- function() {
  description <- paste(
    "Convolution-based one-compartment PK model for once-monthly",
    "intramuscular paliperidone palmitate (PP1M) injected in the deltoid",
    "muscle of adults with schizophrenia (Gomeni 2023). The in vivo release",
    "is a double Weibull function of time after dose,",
    "r(t) = 1 - (FF * exp(-(t/TD)^SS) + (1 - FF) * exp(-(t/TD1)^SS1)); each",
    "Weibull process empties its own depot with the Weibull hazard, the ODE",
    "form of the convolution of Dose * dr/dt with the one-compartment unit",
    "impulse response. Fitted to digitised mean single-dose profiles",
    "(25-150 mg eq.), so the model has no between-subject variability; the",
    "paper reports no residual-error estimate (proportional error fixed to",
    "zero)."
  )
  reference <- paste(
    "Gomeni R, Bressolle-Gomeni F. Convolution-based approach for modeling",
    "the paliperidone extended release and Long-Acting Injectable (LAI) PK of",
    "once-, and three-monthly products administration and for optimizing the",
    "development of new LAI products. J Pharmacokinet Pharmacodyn.",
    "2023;50(2):89-96. doi:10.1007/s10928-022-09835-7. Parameter values from",
    "Table 1 (PP1M column); units and structure from the NONMEM control",
    "stream of Supplementary Material 1."
  )
  vignette <- "Gomeni_2023_paliperidone"
  units <- list(time = "day", dosing = "mg", concentration = "ng/mL")

  # The dose (mg paliperidone equivalents) is recorded on both depots and
  # split between them by frel.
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
    n_subjects = 201L,
    n_studies = 1L,
    studies = paste(
      "Cleton A et al. 2014: single-dose, open-label, randomised,",
      "parallel-group dose-proportionality study of paliperidone palmitate",
      "25, 50, 100 and 150 mg eq. injected in the deltoid or gluteal muscle;",
      "only the deltoid arms were analysed."
    ),
    disease_state = "Schizophrenia",
    dose_range = "25, 50, 100 and 150 mg eq. single deltoid injection",
    regions = "Not reported",
    notes = paste(
      "Fitted to the published MEAN concentration-time profile of each",
      "deltoid dose arm, digitised with ScanIt 2.0; each dose level was",
      "treated as an 'individual' in NONMEM. 201 patients were randomised",
      "across both injection sites. Age, weight and sex are not reported in",
      "Gomeni 2023."
    )
  )

  ini({
    # Table 1 prints TD and TD1 with the unit '(h)', but the analysis time
    # unit is days (Supplementary Material 1; Figures 2 and 3). The rate
    # scalers are the reciprocals of the printed 63.2%-release times.
    lrate_weibull <- log(1 / 9.45); label("First-process Weibull release rate scaler 1/TD (1/day)") # Table 1 PP1M: TD = 9.45 (RSE 12.90%), unit printed '(h)', analysed in days
    lshape_weibull <- log(3.14); label("First-process Weibull release shape SS (unitless)") # Table 1 PP1M: SS = 3.14 (RSE 10.90%)
    lrate_weibull_depot2 <- log(1 / 3.61); label("Second-process Weibull release rate scaler 1/TD1 (1/day)") # Table 1 PP1M: TD1 = 3.61 (RSE 27.70%), unit printed '(h)', analysed in days
    lshape_weibull_depot2 <- log(2.68); label("Second-process Weibull release shape SS1 (unitless)") # Table 1 PP1M: SS1 = 2.68 (RSE 12.60%)
    logitfrel <- log(0.355 / (1 - 0.355)); label("Fraction of the dose released by the first process FF; logit scale (unitless)") # Table 1 PP1M: FF = 0.355 (RSE 14.10%), printed '(%)' but a 0-1 fraction

    # Unit impulse response (apparent disposition)
    lcl <- log(5.04 * 24); label("Apparent clearance CL/F (L/day)") # Table 1 PP1M: CL/F = 5.04 L/h (RSE 9.70%) x 24 h/day
    lvc <- log(6080); label("Apparent volume of distribution V/F (L)") # Table 1 PP1M: V/F = 6080 L (RSE 16.90%)

    # The paper reports no random-effect or residual-error estimates for the
    # PP1M fit (Methods: proportional residual error).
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

    # Dose in mg over volume in L gives mg/L; x 1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
