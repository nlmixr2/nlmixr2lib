Gomeni_2023_paliperidone_pp1m_traditional <- function() {
  description <- paste(
    "Traditional (compartmental) comparator model for once-monthly",
    "intramuscular paliperidone palmitate (PP1M) injected in the deltoid",
    "muscle of adults with schizophrenia (Gomeni 2023): one-compartment",
    "model with first-order elimination and dual absorption, a fraction F2",
    "of the dose entering the central compartment by a zero-order process of",
    "duration D2 and, after a lag time, the remaining fraction by a",
    "first-order process (the structure of the Samtani 2009 PP1M population",
    "model) re-fitted to the digitised mean single-dose profiles",
    "(25-150 mg eq.). Used in the paper only as the benchmark for the",
    "convolution-based model (Gomeni_2023_paliperidone_pp1m). No",
    "between-subject variability or residual-error estimate is published",
    "(proportional error fixed to zero)."
  )
  reference <- paste(
    "Gomeni R, Bressolle-Gomeni F. Convolution-based approach for modeling",
    "the paliperidone extended release and Long-Acting Injectable (LAI) PK of",
    "once-, and three-monthly products administration and for optimizing the",
    "development of new LAI products. J Pharmacokinet Pharmacodyn.",
    "2023;50(2):89-96. doi:10.1007/s10928-022-09835-7. Parameter values from",
    "Supplementary Material 2, Table 1s (PP1M columns); structure from",
    "Methods 'Traditional modeling approach' and its reference, Samtani MN,",
    "Vermeulen A, Stuyckens K. Clin Pharmacokinet. 2009;48(9):585-600",
    "(abstract: zero-order fraction f2, remaining fraction first-order after",
    "a lag time)."
  )
  vignette <- "Gomeni_2023_paliperidone"
  units <- list(time = "day", dosing = "mg", concentration = "ng/mL")

  # Each injection is recorded twice: on depot (first-order arm) and on
  # central with rate = -2 (zero-order arm); f() splits the dose.
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "paliperidone", units = "mg", specimen = "administration site", verified = TRUE),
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
      "deltoid dose arm, digitised with ScanIt 2.0. 201 patients were",
      "randomised across both injection sites. Age, weight and sex are not",
      "reported in Gomeni 2023."
    )
  )

  ini({
    # Table 1s prints the time-based parameters in '(h)' and Ka in '(h-1)',
    # but the analysis time unit is days: read in days these values
    # reproduce Figure 2b (dotted lines). CL/F is printed in L/h.
    lcl <- log(5.04 * 24); label("Apparent clearance CL/F (L/day)") # Supplementary Table 1s PP1M: CL/F = 5.04 L/h (RSE 5.30%) x 24 h/day
    lvc <- log(6030); label("Apparent volume of distribution V/F (L)") # Supplementary Table 1s PP1M: V/F = 6030 L (RSE 4.60%)
    logitfrel <- log(0.469 / (1 - 0.469)); label("Fraction of the dose entering by the zero-order process F2; logit scale (unitless)") # Supplementary Table 1s PP1M: F2 = 0.469 (RSE 2.70%), printed '(%)' but a 0-1 fraction
    ld2 <- log(13.5); label("Duration of the zero-order input into the central compartment D2 (day)") # Supplementary Table 1s PP1M: D2 = 13.5 (RSE 0.60%), unit printed '(h)', analysed in days
    lka <- log(1.19); label("First-order absorption rate constant ka of the remaining fraction (1/day)") # Supplementary Table 1s PP1M: Ka = 1.19 (RSE 3.70%), unit printed '(h-1)', analysed per day
    ltlag <- log(1.78); label("Lag time of the first-order absorption process (day)") # Supplementary Table 1s PP1M: Lag = 1.78 (RSE 0.70%), unit printed '(h)', analysed in days

    propSd <- fixed(0); label("Proportional residual error, not published (fraction)") # Not reported in Gomeni 2023; fixed(0)
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    frel <- expit(logitfrel)
    d2 <- exp(ld2)
    ka <- exp(lka)
    tlag <- exp(ltlag)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Zero-order arm: fraction frel straight into central over d2 (dose
    # records on central use rate = -2). First-order arm: the remaining
    # fraction from the depot after the lag.
    f(central) <- frel
    dur(central) <- d2
    f(depot) <- 1 - frel
    alag(depot) <- tlag

    # Dose in mg over volume in L gives mg/L; x 1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
