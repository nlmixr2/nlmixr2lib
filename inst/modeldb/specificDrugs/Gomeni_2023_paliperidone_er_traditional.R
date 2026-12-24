Gomeni_2023_paliperidone_er_traditional <- function() {
  description <- paste(
    "Traditional (compartmental) comparator model for oral extended-release",
    "paliperidone in healthy adult men (Gomeni 2023): two-compartment model",
    "with consecutive zero- and first-order absorption with a lag time",
    "(the dose enters the depot at a constant rate over D1 after the lag and",
    "is absorbed first-order) and first-order elimination, the structure of",
    "the Cirincione 2007 paliperidone ER population model re-fitted to the",
    "digitised mean profiles (3-15 mg). Used in the paper only as the",
    "benchmark for the convolution-based model",
    "(Gomeni_2023_paliperidone_er). No between-subject variability or",
    "residual-error estimate is published (proportional error fixed to",
    "zero)."
  )
  reference <- paste(
    "Gomeni R, Bressolle-Gomeni F. Convolution-based approach for modeling",
    "the paliperidone extended release and Long-Acting Injectable (LAI) PK of",
    "once-, and three-monthly products administration and for optimizing the",
    "development of new LAI products. J Pharmacokinet Pharmacodyn.",
    "2023;50(2):89-96. doi:10.1007/s10928-022-09835-7. Parameter values from",
    "Supplementary Material 2, Table 1s (ER columns); structure from Methods",
    "'Traditional modeling approach' and Figure 1."
  )
  vignette <- "Gomeni_2023_paliperidone"
  units <- list(time = "day", dosing = "mg", concentration = "ng/mL")

  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "paliperidone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "paliperidone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "paliperidone", units = "mg", specimen = "tissue", verified = TRUE)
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
      "digitised with ScanIt 2.0. Age and weight are not reported in Gomeni",
      "2023."
    )
  )

  ini({
    # Table 1s prints the time-based parameters in '(h)' and the rate
    # constants in '(h-1)', but the analysis time unit is days: read in
    # days these values reproduce Figure 2a (dotted lines); read in hours
    # they do not. CL/F is printed in L/h, as in Table 1.
    lka <- log(397); label("First-order absorption rate constant ka (1/day)") # Supplementary Table 1s ER: ka = 397 (RSE 5.10%), unit printed '(h-1)', analysed per day
    ld1 <- log(1.07); label("Duration of the zero-order input into the depot D1 (day)") # Supplementary Table 1s ER: D1 = 1.07 (RSE 0.90%), unit printed '(h)', analysed in days
    ltlag <- log(0.0294); label("Absorption lag time (day)") # Supplementary Table 1s ER: Lag = 0.0294 (RSE 0.50%), unit printed '(h)', analysed in days
    lcl <- log(15 * 24); label("Apparent clearance CL/F (L/day)") # Supplementary Table 1s ER: CL/F = 15 L/h (RSE 1.70%) x 24 h/day
    lvc <- log(319); label("Apparent central volume V/F (L)") # Supplementary Table 1s ER: V/F = 319 L (RSE 1.20%)
    lk12 <- log(0.581); label("Central-to-peripheral rate constant k12 (1/day)") # Supplementary Table 1s ER: k12 = 0.581 (RSE 5%), unit printed '(h-1)', analysed per day
    lk21 <- log(1.27); label("Peripheral-to-central rate constant k21 (1/day)") # Supplementary Table 1s ER: k21 = 1.27 (RSE 8.20%), unit printed '(h-1)', analysed per day

    propSd <- fixed(0); label("Proportional residual error, not published (fraction)") # Not reported in Gomeni 2023; fixed(0)
  })

  model({
    ka <- exp(lka)
    d1 <- exp(ld1)
    tlag <- exp(ltlag)
    cl <- exp(lcl)
    vc <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Consecutive zero- and first-order absorption: after the lag the dose
    # enters the depot at a constant rate over d1 (dose records use
    # rate = -2) and is then absorbed first-order.
    alag(depot) <- tlag
    dur(depot) <- d1

    # Dose in mg over volume in L gives mg/L; x 1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
