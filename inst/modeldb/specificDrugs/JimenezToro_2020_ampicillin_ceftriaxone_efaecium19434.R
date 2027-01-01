JimenezToro_2020_ampicillin_ceftriaxone_efaecium19434 <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic thigh infection). Sigmoid Emax (Hill)",
    "dose-response model for the 24 h antibacterial effect of ampicillin",
    "alone and combined with a fixed daily dose of ceftriaxone against",
    "Enterococcus faecium ATCC 19434 (ampicillin MIC 0.5 mg/L). Jimenez-Toro",
    "2020 fitted, by least squares in Prism, the effect",
    "E = -Emax * D^N / (D^N + ED50^N), where D is the total daily ampicillin",
    "dose (mg/kg/day, given subcutaneously every 3 h) and E is the log10",
    "CFU/g in treated thighs minus that in untreated controls at 24 h;",
    "there is no E0 term. Ampicillin alone and ampicillin plus ceftriaxone",
    "200 mg/kg/day were fitted as independent curves, so the covariate",
    "DOSE_CEFTRIAXONE_MGKGD selects one of two parameter sets (Table 2),",
    "including its own residual SD (Sy.x). A ceftriaxone dose that was not",
    "tested has no curve: its parameters are NaN, so rxode2 fails that",
    "subject (NA rows and a warning, or an error when it is the only",
    "subject in the solve) instead of interpolating a curve. The 24 h net",
    "change from the start of treatment is the untreated-control growth",
    "(3.42 log10 CFU/g) minus the drug effect; it is integrated as",
    "d/dt(bact) = ln(10) * ((growth - kill) / 24) * bact from bact(0) = 1,",
    "so log_cfu is the log10 change in thigh CFU/g from the start of",
    "treatment and equals the paper's endpoint plus the growth at exactly",
    "24 h, the only time bacteria were counted. The absolute burden at the",
    "start of treatment is not reported. Exposure enters through the dose",
    "covariate, so the model consumes no dose events; the companion",
    "JimenezToro_2020_ampicillin_mouse gives the ampicillin PK."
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
      analyte = "Enterococcus faecium ATCC 19434",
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
      notes = "Given as 8 subcutaneous injections every 3 h over the 24 h treatment period. Tested range 18.75-1200 mg/kg/day; 0 for untreated controls (the drug effect is then 0).",
      source_name = "AMP dose (mg/kg/day)"
    ),
    DOSE_CEFTRIAXONE_MGKGD = list(
      description = "Total daily ceftriaxone dose of the treatment group, co-administered with ampicillin",
      units = "mg/kg/day",
      type = "categorical",
      reference_category = "0 (ampicillin monotherapy)",
      notes = "Selects one of the independently fitted Table 2 curves. Allowed values: 0 and 200. Any other value makes the curve parameters NaN, so rxode2 fails that subject (NA rows and a warning, or an error when it is the only subject in the solve).",
      source_name = "CRO mg/kg/day"
    )
  )

  population <- list(
    species = "mouse (Udea:ICR(CD-2), neutropenic, thigh-infected)",
    n_subjects = 32L,
    n_studies = 1L,
    age_range = "6 weeks",
    weight_range = "23-27 g",
    sex_female_pct = 100,
    organism = "Enterococcus faecium ATCC 19434; ampicillin MIC 0.5 mg/L, ceftriaxone MIC 128 mg/L (Table 1)",
    disease_state = "Neutropenic (cyclophosphamide 150 mg/kg day -4 and 100 mg/kg day -1) mice infected in each thigh with 100 uL of a 5.7 log10 CFU/mL suspension in 5% porcine mucin, prepared anaerobically; treatment from 2 h to 26 h post-infection",
    dose_range = "Ampicillin (as ampicillin-sulbactam) 18.75-1200 mg/kg/day alone or with ceftriaxone 200 mg/kg/day, every 3 h subcutaneously for 24 h",
    regions = "Colombia (University of Antioquia)",
    notes = "One experiment, 32 mice, two mice per dose group (Methods). Ampicillin was given as the innovator ampicillin-sulbactam (Unasyn) in this experiment. Untreated controls grew 3.42 log10 CFU/g in 24 h (Results). Limit of detection 2 log10 CFU/g."
  )

  paper_specific_parameters <- c("growth")

  ini({
    # Jimenez-Toro 2020 Table 2, E. faecium ATCC 19434. Hill equation
    # E = -Emax * D^N / (D^N + ED50^N), D = daily ampicillin dose (mg/kg/day),
    # E = log10 CFU/g treated minus untreated control at 24 h. Values are
    # mean +/- SE; Sy.x is the regression standard error of estimate, used
    # here as the additive residual SD on log10 CFU/g.
    growth <- fixed(3.42)
    label("Growth of untreated controls over 24 h (log10 CFU/g)") # Results 'In vivo pharmacodynamics': increased in average ... 3.42 log10 CFU/g after 24 h for ... E. faecium 19434

    # Ampicillin monotherapy (CRO 0)
    lemax <- log(7.58)
    label("Emax, ampicillin alone; reduction vs control (log10 CFU/g)") # Table 2 AMP: Emax 7.58 +/- 0.29
    lhill <- log(5.82)
    label("Hill slope N, ampicillin alone (unitless)") # Table 2 AMP: N 5.82 +/- 1.14
    led50 <- log(239.4)
    label("ED50, ampicillin alone (mg/kg/day)") # Table 2 AMP: ED50 239.4 +/- 8.26
    addSd <- 0.56
    label("Residual SD, ampicillin alone (log10 CFU/g)") # Table 2 AMP: Sy.x 0.56

    # Ampicillin + ceftriaxone 200 mg/kg/day
    lemax_cro200 <- log(7.65)
    label("Emax, ampicillin + ceftriaxone 200 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (200): Emax 7.65 +/- 0.31
    lhill_cro200 <- log(3.81)
    label("Hill slope N, ampicillin + ceftriaxone 200 mg/kg/day (unitless)") # Table 2 AMP + CRO (200): N 3.81 +/- 0.68
    led50_cro200 <- log(197.6)
    label("ED50, ampicillin + ceftriaxone 200 mg/kg/day (mg/kg/day)") # Table 2 AMP + CRO (200): ED50 197.6 +/- 10.1
    addSd_cro200 <- 0.58
    label("Residual SD, ampicillin + ceftriaxone 200 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (200): Sy.x 0.58
  })

  model({
    # Each ceftriaxone level is its own fitted curve; exactly one indicator
    # is 1 for a tested level. An untested level makes untested = 1, and
    # sqrt(-1) makes every curve parameter NaN, so rxode2 fails the subject.
    a0 <- (DOSE_CEFTRIAXONE_MGKGD == 0)
    a200 <- (DOSE_CEFTRIAXONE_MGKGD == 200)
    untested <- 1 - (a0 + a200)
    nanIfUntested <- sqrt(-untested)

    emax <- a0 * exp(lemax) + a200 * exp(lemax_cro200) + nanIfUntested
    hill <- a0 * exp(lhill) + a200 * exp(lhill_cro200) + nanIfUntested
    ed50 <- a0 * exp(led50) + a200 * exp(led50_cro200) + nanIfUntested
    sdArm <- a0 * addSd + a200 * addSd_cro200 + nanIfUntested

    # Table 2 effect: reduction in log10 CFU/g versus untreated controls at 24 h
    kill <- emax * DOSE_AMPICILLIN_MGKGD^hill / (DOSE_AMPICILLIN_MGKGD^hill + ed50^hill)

    d/dt(bact) <- log(10) * ((growth - kill) / 24) * bact
    bact(0) <- 1

    log_cfu <- log10(bact)
    log_cfu ~ add(sdArm)
  })
}
