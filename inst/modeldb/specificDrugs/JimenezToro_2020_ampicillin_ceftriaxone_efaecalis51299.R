JimenezToro_2020_ampicillin_ceftriaxone_efaecalis51299 <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic thigh infection). Sigmoid Emax (Hill)",
    "dose-response model for the 24 h antibacterial effect of ampicillin",
    "alone and combined with fixed daily doses of ceftriaxone against the",
    "vancomycin-resistant (VanB) Enterococcus faecalis ATCC 51299",
    "(ampicillin MIC 0.5 mg/L). Jimenez-Toro 2020 fitted, by least squares",
    "in Prism, the effect E = -Emax * D^N / (D^N + ED50^N), where D is the",
    "total daily ampicillin dose (mg/kg/day, given subcutaneously every",
    "3 h) and E is the log10 CFU/g in treated thighs minus that in",
    "untreated controls at 24 h; there is no E0 term. Each ceftriaxone dose",
    "level (25 and 100 mg/kg/day) was fitted as an independent curve, so",
    "the covariate DOSE_CEFTRIAXONE_MGKGD selects one of three parameter",
    "sets (Table 2), including its own residual SD (Sy.x). A ceftriaxone",
    "dose that was not tested has no curve: its parameters are NaN, so",
    "rxode2 fails that subject (NA rows and a warning, or an error when it",
    "is the only subject in the solve) instead of interpolating a curve.",
    "The 24 h net change from the start of treatment is the",
    "untreated-control growth (2.05 log10 CFU/g) minus the drug effect; it",
    "is integrated as d/dt(bact) = ln(10) * ((growth - kill) / 24) * bact",
    "from bact(0) = 1, so log_cfu is the log10 change in thigh CFU/g from",
    "the start of treatment and equals the paper's endpoint plus the growth",
    "at exactly 24 h, the only time bacteria were counted. The absolute",
    "burden at the start of treatment is not reported. Exposure enters",
    "through the dose covariate, so the model consumes no dose events; the",
    "companion JimenezToro_2020_ampicillin_mouse gives the ampicillin PK."
  )
  reference <- paste(
    "Jimenez-Toro I, Rodriguez CA, Zuluaga AF, Otalvaro JD, Vesga O. (2020).",
    "A new pharmacodynamic approach to study antibiotic combinations against",
    "enterococci in vivo: Application to ampicillin plus ceftriaxone.",
    "PLoS One 15(12):e0243365. doi:10.1371/journal.pone.0243365."
  )
  vignette <- "JimenezToro_2020_ampicillin_ceftriaxone"
  units <- list(
    time = "h",
    dosing = "mg/kg/day (ampicillin and ceftriaxone daily doses, supplied as covariates)",
    concentration = "log10 CFU/g (observation)"
  )

  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Enterococcus faecalis ATCC 51299 (VanB)",
      units = "CFU/g relative to the start of treatment",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    DOSE_AMPICILLIN_MGKGD = list(
      description = "Total daily ampicillin dose of the treatment group",
      units = "mg/kg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Given as 8 subcutaneous injections every 3 h over the 24 h treatment period. Tested range 18-2400 mg/kg/day; 0 for untreated controls (the drug effect is then 0).",
      source_name = "AMP dose (mg/kg/day)"
    ),
    DOSE_CEFTRIAXONE_MGKGD = list(
      description = "Total daily ceftriaxone dose of the treatment group, co-administered with ampicillin",
      units = "mg/kg/day",
      type = "categorical",
      reference_category = "0 (ampicillin monotherapy)",
      notes = "Selects one of the independently fitted Table 2 curves. Allowed values: 0, 25 and 100. Any other value makes the curve parameters NaN, so rxode2 fails that subject (NA rows and a warning, or an error when it is the only subject in the solve).",
      source_name = "CRO mg/kg/day"
    )
  )

  population <- list(
    species = "mouse (Udea:ICR(CD-2), neutropenic, thigh-infected)",
    n_subjects = 40L,
    n_studies = 1L,
    age_range = "6 weeks",
    weight_range = "23-27 g",
    sex_female_pct = 100,
    organism = "Enterococcus faecalis ATCC 51299 (vancomycin-resistant, VanB); ampicillin MIC 0.5 mg/L, ceftriaxone MIC 256 mg/L (Table 1)",
    disease_state = "Neutropenic (cyclophosphamide 150 mg/kg day -4 and 100 mg/kg day -1) mice infected in each thigh with 100 uL of a 5.7 log10 CFU/mL suspension in 5% porcine mucin, prepared anaerobically; treatment from 2 h to 26 h post-infection",
    dose_range = "Ampicillin (as ampicillin-sulbactam) 18-2400 mg/kg/day alone or with ceftriaxone 25 or 100 mg/kg/day, every 3 h subcutaneously for 24 h",
    regions = "Colombia (University of Antioquia)",
    notes = "One experiment, 40 mice, two mice per dose group (Methods). Ampicillin was given as the innovator ampicillin-sulbactam (Unasyn) in this experiment. Untreated controls grew 2.05 log10 CFU/g in 24 h (Results). Limit of detection 2 log10 CFU/g."
  )

  paper_specific_parameters <- c("growth")

  ini({
    # Jimenez-Toro 2020 Table 2, E. faecalis ATCC 51299. Hill equation
    # E = -Emax * D^N / (D^N + ED50^N), D = daily ampicillin dose (mg/kg/day),
    # E = log10 CFU/g treated minus untreated control at 24 h. Values are
    # mean +/- SE; Sy.x is the regression standard error of estimate, used
    # here as the additive residual SD on log10 CFU/g.
    growth <- fixed(2.05)
    label("Growth of untreated controls over 24 h (log10 CFU/g)") # Results 'In vivo pharmacodynamics': increased in average ... 2.05 ... log10 CFU/g after 24 h for E. faecalis 51299

    # Ampicillin monotherapy (CRO 0)
    lemax <- log(4.77)
    label("Emax, ampicillin alone; reduction vs control (log10 CFU/g)") # Table 2 AMP: Emax 4.77 +/- 0.30
    lhill <- log(1.1)
    label("Hill slope N, ampicillin alone (unitless)") # Table 2 AMP: N 1.1 +/- 0.17
    led50 <- log(128.3)
    label("ED50, ampicillin alone (mg/kg/day)") # Table 2 AMP: ED50 128.3 +/- 25.4
    addSd <- 0.3
    label("Residual SD, ampicillin alone (log10 CFU/g)") # Table 2 AMP: Sy.x 0.3

    # Ampicillin + ceftriaxone 100 mg/kg/day
    lemax_cro100 <- log(4.88)
    label("Emax, ampicillin + ceftriaxone 100 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (100): Emax 4.88 +/- 0.23
    lhill_cro100 <- log(0.88)
    label("Hill slope N, ampicillin + ceftriaxone 100 mg/kg/day (unitless)") # Table 2 AMP + CRO (100): N 0.88 +/- 0.18
    led50_cro100 <- log(25.7)
    label("ED50, ampicillin + ceftriaxone 100 mg/kg/day (mg/kg/day)") # Table 2 AMP + CRO (100): ED50 25.7 +/- 4.16
    addSd_cro100 <- 0.29
    label("Residual SD, ampicillin + ceftriaxone 100 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (100): Sy.x 0.29

    # Ampicillin + ceftriaxone 25 mg/kg/day
    lemax_cro25 <- log(4.50)
    label("Emax, ampicillin + ceftriaxone 25 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (25): Emax 4.50 +/- 0.07
    lhill_cro25 <- log(1.42)
    label("Hill slope N, ampicillin + ceftriaxone 25 mg/kg/day (unitless)") # Table 2 AMP + CRO (25): N 1.42 +/- 0.12
    led50_cro25 <- log(24.5)
    label("ED50, ampicillin + ceftriaxone 25 mg/kg/day (mg/kg/day)") # Table 2 AMP + CRO (25): ED50 24.5 +/- 1.26
    addSd_cro25 <- 0.14
    label("Residual SD, ampicillin + ceftriaxone 25 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (25): Sy.x 0.14
  })

  model({
    # Each ceftriaxone level is its own fitted curve; exactly one indicator
    # is 1 for a tested level. An untested level makes untested = 1, and
    # sqrt(-1) makes every curve parameter NaN, so rxode2 fails the subject.
    a0 <- (DOSE_CEFTRIAXONE_MGKGD == 0)
    a100 <- (DOSE_CEFTRIAXONE_MGKGD == 100)
    a25 <- (DOSE_CEFTRIAXONE_MGKGD == 25)
    untested <- 1 - (a0 + a100 + a25)
    nanIfUntested <- sqrt(-untested)

    emax <- a0 * exp(lemax) + a100 * exp(lemax_cro100) + a25 * exp(lemax_cro25) + nanIfUntested
    hill <- a0 * exp(lhill) + a100 * exp(lhill_cro100) + a25 * exp(lhill_cro25) + nanIfUntested
    ed50 <- a0 * exp(led50) + a100 * exp(led50_cro100) + a25 * exp(led50_cro25) + nanIfUntested
    sdArm <- a0 * addSd + a100 * addSd_cro100 + a25 * addSd_cro25 + nanIfUntested

    # Table 2 effect: reduction in log10 CFU/g versus untreated controls at 24 h
    kill <- emax * DOSE_AMPICILLIN_MGKGD^hill / (DOSE_AMPICILLIN_MGKGD^hill + ed50^hill)

    d/dt(bact) <- log(10) * ((growth - kill) / 24) * bact
    bact(0) <- 1

    log_cfu <- log10(bact)
    log_cfu ~ add(sdArm)
  })
}
