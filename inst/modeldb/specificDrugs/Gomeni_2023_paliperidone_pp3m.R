Gomeni_2023_paliperidone_pp3m <- function() {
  description <- paste(
    "Convolution-based one-compartment PK model for three-monthly",
    "intramuscular paliperidone palmitate (PP3M) injected in the deltoid",
    "muscle of adults with schizophrenia (Gomeni 2023). The in vivo release",
    "is a double Weibull function of time after dose,",
    "r(t) = 1 - (FF * exp(-(t/TD)^SS) + (1 - FF) * exp(-(t/TD1)^SS1)); each",
    "Weibull process empties its own depot with the Weibull hazard, the ODE",
    "form of the convolution of Dose * dr/dt with the one-compartment unit",
    "impulse response. Jointly fitted to digitised mean single-dose",
    "(175-525 mg eq.) and repeated-dose (350 and 525 mg eq. every 3 months)",
    "profiles. Random effects on TD, CL/F, V/F and TD1 describe variability",
    "between the digitised mean curves (not between patients) and take the",
    "published control stream's values; combined additive and proportional",
    "residual error."
  )
  reference <- paste(
    "Gomeni R, Bressolle-Gomeni F. Convolution-based approach for modeling",
    "the paliperidone extended release and Long-Acting Injectable (LAI) PK of",
    "once-, and three-monthly products administration and for optimizing the",
    "development of new LAI products. J Pharmacokinet Pharmacodyn.",
    "2023;50(2):89-96. doi:10.1007/s10928-022-09835-7. Fixed effects from",
    "Table 1 (PP3M column); random effects, residual error, units and",
    "structure from the NONMEM control stream of Supplementary Material 1."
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
    n_studies = 2L,
    studies = paste(
      "(1) Ravenstijn P et al. 2016: open-label, randomised phase 1",
      "single-dose study of PP3M 175, 300, 450 and 525 mg eq. in the gluteal",
      "or deltoid muscle (deltoid arms analysed); (2) the 12-month",
      "double-blind phase of a randomised, active-controlled multicentre",
      "trial with PP3M 350 and 525 mg eq. every 3 months (4 injections),",
      "assumed at steady state."
    ),
    disease_state = "Schizophrenia",
    dose_range = "175-525 mg eq. single deltoid injection; 350 and 525 mg eq. every 3 months",
    regions = "Not reported",
    notes = paste(
      "Fitted to published MEAN concentration-time profiles digitised with",
      "ScanIt 2.0; each dose arm was treated as an 'individual' in NONMEM",
      "(control stream ID = dose level). In the control stream the",
      "repeated-dose arms receive 8 injections at 90-day intervals so that",
      "the double-blind observations (time 361 days onward) are at steady",
      "state. Patient numbers, age, weight and sex are not reported in",
      "Gomeni 2023."
    )
  )

  ini({
    # Table 1 prints TD and TD1 with the unit '(h)', but the analysis time
    # unit is days (Supplementary Material 1 doses every 30 * 3 days). The
    # rate scalers are the reciprocals of the printed 63.2%-release times.
    lrate_weibull <- log(1 / 12.6); label("First-process Weibull release rate scaler 1/TD (1/day)") # Table 1 PP3M: TD = 12.6 (RSE 0.10%), unit printed '(h)', analysed in days (control stream THETA(1) = 12.7)
    lshape_weibull <- log(1.66); label("First-process Weibull release shape SS (unitless)") # Table 1 PP3M: SS = 1.66 (RSE 0.30%) (control stream THETA(4) = 1.64)
    lrate_weibull_depot2 <- log(1 / 6.32); label("Second-process Weibull release rate scaler 1/TD1 (1/day)") # Table 1 PP3M: TD1 = 6.32 (RSE 0.10%), unit printed '(h)', analysed in days (control stream $PK TD1 = THETA(6))
    lshape_weibull_depot2 <- log(2.16); label("Second-process Weibull release shape SS1 (unitless)") # Table 1 PP3M: SS1 = 2.16 (RSE 0.10%) (control stream $PK SS1 = THETA(7))
    logitfrel <- log(0.676 / (1 - 0.676)); label("Fraction of the dose released by the first process FF; logit scale (unitless)") # Table 1 PP3M: FF = 0.676 (RSE 0.10%), printed '(%)' but a 0-1 fraction (control stream THETA(8) = 0.67, bounded 0-1)

    # Unit impulse response (apparent disposition)
    lcl <- log(4.38 * 24); label("Apparent clearance CL/F (L/day)") # Table 1 PP3M: CL/F = 4.38 L/h (RSE 0.10%) x 24 h/day = 105.1 L/day (control stream THETA(2) = 105)
    lvc <- log(11700); label("Apparent volume of distribution V/F (L)") # Table 1 PP3M: V/F = 11,700 L (RSE 0.20%) (control stream THETA(3) = 11600)

    # Supplementary Material 1 $OMEGA. These are the control stream's
    # values; final estimates are not published. TD = THETA(1) * EXP(ETA(1))
    # enters as ra = 1/TD, so the eta changes sign on lra with the same
    # variance. Etas on SS, SS1 and FF are fixed to 0 in the control stream
    # and are omitted.
    etalrate_weibull ~ 0.0599 # Supplementary Material 1 $OMEGA, ETA(1) on TD = 0.0599 (control-stream value; final estimate not published)
    etalcl ~ 0.0106 # Supplementary Material 1 $OMEGA, ETA(2) on CL = 0.0106 (control-stream value; final estimate not published)
    etalvc ~ 0.0592 # Supplementary Material 1 $OMEGA, ETA(3) on V = 0.0592 (control-stream value; final estimate not published)
    etalrate_weibull_depot2 ~ 0.0135 # Supplementary Material 1 $OMEGA, ETA(5) on TD1 = 0.0135 (control-stream value; final estimate not published)

    # $ERROR: W = SQRT(ERR0^2 + ERR1^2 * IPRED^2), Y = IPRED + W * EPS(1)
    # with $SIGMA 1 FIX, i.e. combined error on the variance scale.
    propSd <- 0.129; label("Proportional residual error (fraction)") # Supplementary Material 1 $THETA(5) ERR1 = 0.129 (control-stream value; final estimate not published)
    addSd <- fixed(0.00001); label("Additive residual error (ng/mL)") # Supplementary Material 1 $THETA(9) ERR0 = 0.00001 FIX
  })

  model({
    rate_weibull <- exp(lrate_weibull + etalrate_weibull)
    shape_weibull <- exp(lshape_weibull)
    rate_weibull_depot2 <- exp(lrate_weibull_depot2 + etalrate_weibull_depot2)
    shape_weibull_depot2 <- exp(lshape_weibull_depot2)
    frel <- expit(logitfrel)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    kel <- cl / vc

    # Weibull release hazards h(t) = shape * rate * (rate * t)^(shape - 1);
    # a depot emptying with h(t) releases Dose * dr/dt of its process
    # exactly, which is the control stream's DOSE * KAB input with the
    # analytic derivative in place of its forward difference (DELT = 0.001
    # day). Time after dose is floored because the power term is evaluated
    # at t = 0. The control stream sums the input over every past dose; the
    # depot form restarts the clock at each new injection, which is the
    # same input when the previous dose has been released (more than 99.99%
    # of a PP3M dose is released within the 90-day dosing interval).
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
    # stream doses DOX * 1000 in ug and divides by S1 = V in L).
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd) + combined2()
  })
}
