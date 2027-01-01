JimenezToro_2020_ampicillin_ceftriaxone_efaecalis29212 <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic thigh infection). Sigmoid Emax (Hill)",
    "dose-response model for the 24 h antibacterial effect of ampicillin",
    "alone and combined with fixed daily doses of ceftriaxone against",
    "Enterococcus faecalis ATCC 29212 (ampicillin MIC 1 mg/L). Jimenez-Toro",
    "2020 fitted, by least squares in Prism, the effect",
    "E = -Emax * D^N / (D^N + ED50^N), where D is the total daily ampicillin",
    "dose (mg/kg/day, given subcutaneously every 3 h) and E is the log10",
    "CFU/g in treated thighs minus that in untreated controls at 24 h;",
    "there is no E0 term. Each ceftriaxone dose level (3.125, 12.5, 25, 37.5,",
    "50 and 200 mg/kg/day) was fitted as an independent curve, so the",
    "covariate DOSE_CEFTRIAXONE_MGKGD selects one of seven parameter sets",
    "(Table 2), including its own residual SD (Sy.x). A ceftriaxone dose",
    "that was not tested has no curve: its parameters are NaN, so rxode2",
    "fails that subject (NA rows and a warning, or an error when it is the",
    "only subject in the solve) instead of interpolating a curve.",
    "Ceftriaxone alone had no effect and was not fitted. The 24 h net",
    "change from the start of treatment is the untreated-control growth",
    "(2.02 log10 CFU/g) minus the drug effect; it is integrated as",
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
      analyte = "Enterococcus faecalis ATCC 29212",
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
      notes = "Given as 8 subcutaneous injections every 3 h over the 24 h treatment period. Tested range 9.375-2400 mg/kg/day; 0 for untreated controls (the drug effect is then 0).",
      source_name = "AMP dose (mg/kg/day)"
    ),
    DOSE_CEFTRIAXONE_MGKGD = list(
      description = "Total daily ceftriaxone dose of the treatment group, co-administered with ampicillin",
      units = "mg/kg/day",
      type = "categorical",
      reference_category = "0 (ampicillin monotherapy)",
      notes = "Selects one of the independently fitted Table 2 curves. Allowed values: 0, 3.125, 12.5, 25, 37.5, 50 and 200. Table 2 prints the 12.5 and 3.125 levels as '12' and '3.12'; Methods, the Figure 3 legend and the raw data give 12.5 and 3.125. Any other value makes the curve parameters NaN, so rxode2 fails that subject (NA rows and a warning, or an error when it is the only subject in the solve).",
      source_name = "CRO mg/kg/day"
    )
  )

  population <- list(
    species = "mouse (Udea:ICR(CD-2), neutropenic, thigh-infected)",
    n_subjects = 138L,
    n_studies = 6L,
    age_range = "6 weeks",
    weight_range = "23-27 g",
    sex_female_pct = 100,
    organism = "Enterococcus faecalis ATCC 29212; ampicillin MIC 1 mg/L, ceftriaxone MIC 128 mg/L (Table 1)",
    disease_state = "Neutropenic (cyclophosphamide 150 mg/kg day -4 and 100 mg/kg day -1) mice infected in each thigh with 100 uL of a 5.7 log10 CFU/mL suspension in 5% porcine mucin, prepared anaerobically; treatment from 2 h to 26 h post-infection",
    dose_range = "Ampicillin 9.375-2400 mg/kg/day alone or with ceftriaxone 3.125, 12.5, 25, 37.5, 50 or 200 mg/kg/day, every 3 h subcutaneously for 24 h",
    regions = "Colombia (University of Antioquia)",
    notes = "Six independent experiments, 138 mice, two mice per dose group (Methods). Untreated controls grew 2.02 log10 CFU/g in 24 h (Results). Limit of detection 2 log10 CFU/g."
  )

  paper_specific_parameters <- c("growth")

  ini({
    # Jimenez-Toro 2020 Table 2, E. faecalis ATCC 29212. Hill equation
    # E = -Emax * D^N / (D^N + ED50^N), D = daily ampicillin dose (mg/kg/day),
    # E = log10 CFU/g treated minus untreated control at 24 h. Values are
    # mean +/- SE; Sy.x is the regression standard error of estimate, used
    # here as the additive residual SD on log10 CFU/g.
    growth <- fixed(2.02)
    label("Growth of untreated controls over 24 h (log10 CFU/g)") # Results 'In vivo pharmacodynamics': increased in average 2.02 log10 CFU/g after 24 h for E. faecalis 29212

    # Ampicillin monotherapy (CRO 0)
    lemax <- log(4.96)
    label("Emax, ampicillin alone; reduction vs control (log10 CFU/g)") # Table 2 AMP: Emax 4.96 +/- 0.17
    lhill <- log(2.35)
    label("Hill slope N, ampicillin alone (unitless)") # Table 2 AMP: N 2.35 +/- 0.41
    led50 <- log(126.1)
    label("ED50, ampicillin alone (mg/kg/day)") # Table 2 AMP: ED50 126.1 +/- 11.1
    addSd <- 0.53
    label("Residual SD, ampicillin alone (log10 CFU/g)") # Table 2 AMP: Sy.x 0.53

    # Ampicillin + ceftriaxone 200 mg/kg/day
    lemax_cro200 <- log(5.55)
    label("Emax, ampicillin + ceftriaxone 200 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (200): Emax 5.55 +/- 0.2
    lhill_cro200 <- log(1.33)
    label("Hill slope N, ampicillin + ceftriaxone 200 mg/kg/day (unitless)") # Table 2 AMP + CRO (200): N 1.33 +/- 0.2
    led50_cro200 <- log(46.7)
    label("ED50, ampicillin + ceftriaxone 200 mg/kg/day (mg/kg/day)") # Table 2 AMP + CRO (200): ED50 46.7 +/- 6.17
    addSd_cro200 <- 0.33
    label("Residual SD, ampicillin + ceftriaxone 200 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (200): Sy.x 0.33

    # Ampicillin + ceftriaxone 50 mg/kg/day
    lemax_cro50 <- log(5.27)
    label("Emax, ampicillin + ceftriaxone 50 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (50): Emax 5.27 +/- 0.19
    lhill_cro50 <- log(1.59)
    label("Hill slope N, ampicillin + ceftriaxone 50 mg/kg/day (unitless)") # Table 2 AMP + CRO (50): N 1.59 +/- 0.27
    led50_cro50 <- log(52.7)
    label("ED50, ampicillin + ceftriaxone 50 mg/kg/day (mg/kg/day)") # Table 2 AMP + CRO (50): ED50 52.7 +/- 5.98
    addSd_cro50 <- 0.43
    label("Residual SD, ampicillin + ceftriaxone 50 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (50): Sy.x 0.43

    # Ampicillin + ceftriaxone 37.5 mg/kg/day
    lemax_cro37p5 <- log(4.86)
    label("Emax, ampicillin + ceftriaxone 37.5 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (37.5): Emax 4.86 +/- 0.15
    lhill_cro37p5 <- log(2.18)
    label("Hill slope N, ampicillin + ceftriaxone 37.5 mg/kg/day (unitless)") # Table 2 AMP + CRO (37.5): N 2.18 +/- 0.44
    led50_cro37p5 <- log(51.6)
    label("ED50, ampicillin + ceftriaxone 37.5 mg/kg/day (mg/kg/day)") # Table 2 AMP + CRO (37.5): ED50 51.6 +/- 5.28
    addSd_cro37p5 <- 0.29
    label("Residual SD, ampicillin + ceftriaxone 37.5 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (37.5): Sy.x 0.29

    # Ampicillin + ceftriaxone 25 mg/kg/day
    lemax_cro25 <- log(4.78)
    label("Emax, ampicillin + ceftriaxone 25 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (25): Emax 4.78 +/- 0.22
    lhill_cro25 <- log(2.1)
    label("Hill slope N, ampicillin + ceftriaxone 25 mg/kg/day (unitless)") # Table 2 AMP + CRO (25): N 2.1 +/- 0.60
    led50_cro25 <- log(51.9)
    label("ED50, ampicillin + ceftriaxone 25 mg/kg/day (mg/kg/day)") # Table 2 AMP + CRO (25): ED50 51.9 +/- 8
    addSd_cro25 <- 0.42
    label("Residual SD, ampicillin + ceftriaxone 25 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (25): Sy.x 0.42

    # Ampicillin + ceftriaxone 12.5 mg/kg/day (Table 2 row label '12')
    lemax_cro12p5 <- log(4.34)
    label("Emax, ampicillin + ceftriaxone 12.5 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (12): Emax 4.34 +/- 0.20
    lhill_cro12p5 <- log(3.96)
    label("Hill slope N, ampicillin + ceftriaxone 12.5 mg/kg/day (unitless)") # Table 2 AMP + CRO (12): N 3.96 +/- 4.6
    led50_cro12p5 <- log(117.8)
    label("ED50, ampicillin + ceftriaxone 12.5 mg/kg/day (mg/kg/day)") # Table 2 AMP + CRO (12): ED50 117.8 +/- 33.9
    addSd_cro12p5 <- 0.41
    label("Residual SD, ampicillin + ceftriaxone 12.5 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (12): Sy.x 0.41

    # Ampicillin + ceftriaxone 3.125 mg/kg/day (Table 2 row label '3.12')
    lemax_cro3p125 <- log(4.34)
    label("Emax, ampicillin + ceftriaxone 3.125 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (3.12): Emax 4.34 +/- 0.14
    lhill_cro3p125 <- log(2.75)
    label("Hill slope N, ampicillin + ceftriaxone 3.125 mg/kg/day (unitless)") # Table 2 AMP + CRO (3.12): N 2.75 +/- 0.66
    led50_cro3p125 <- log(109)
    label("ED50, ampicillin + ceftriaxone 3.125 mg/kg/day (mg/kg/day)") # Table 2 AMP + CRO (3.12): ED50 109 +/- 11
    addSd_cro3p125 <- 0.39
    label("Residual SD, ampicillin + ceftriaxone 3.125 mg/kg/day (log10 CFU/g)") # Table 2 AMP + CRO (3.12): Sy.x 0.39
  })

  model({
    # Each ceftriaxone level is its own fitted curve; exactly one indicator
    # is 1 for a tested level. An untested level makes untested = 1, and
    # sqrt(-1) makes every curve parameter NaN, so rxode2 fails the subject.
    a0 <- (DOSE_CEFTRIAXONE_MGKGD == 0)
    a200 <- (DOSE_CEFTRIAXONE_MGKGD == 200)
    a50 <- (DOSE_CEFTRIAXONE_MGKGD == 50)
    a37p5 <- (DOSE_CEFTRIAXONE_MGKGD == 37.5)
    a25 <- (DOSE_CEFTRIAXONE_MGKGD == 25)
    a12p5 <- (DOSE_CEFTRIAXONE_MGKGD == 12.5)
    a3p125 <- (DOSE_CEFTRIAXONE_MGKGD == 3.125)
    untested <- 1 - (a0 + a200 + a50 + a37p5 + a25 + a12p5 + a3p125)
    nanIfUntested <- sqrt(-untested)

    emax <- a0 * exp(lemax) + a200 * exp(lemax_cro200) + a50 * exp(lemax_cro50) +
      a37p5 * exp(lemax_cro37p5) + a25 * exp(lemax_cro25) +
      a12p5 * exp(lemax_cro12p5) + a3p125 * exp(lemax_cro3p125) + nanIfUntested
    hill <- a0 * exp(lhill) + a200 * exp(lhill_cro200) + a50 * exp(lhill_cro50) +
      a37p5 * exp(lhill_cro37p5) + a25 * exp(lhill_cro25) +
      a12p5 * exp(lhill_cro12p5) + a3p125 * exp(lhill_cro3p125) + nanIfUntested
    ed50 <- a0 * exp(led50) + a200 * exp(led50_cro200) + a50 * exp(led50_cro50) +
      a37p5 * exp(led50_cro37p5) + a25 * exp(led50_cro25) +
      a12p5 * exp(led50_cro12p5) + a3p125 * exp(led50_cro3p125) + nanIfUntested
    sdArm <- a0 * addSd + a200 * addSd_cro200 + a50 * addSd_cro50 +
      a37p5 * addSd_cro37p5 + a25 * addSd_cro25 +
      a12p5 * addSd_cro12p5 + a3p125 * addSd_cro3p125 + nanIfUntested

    # Table 2 effect: reduction in log10 CFU/g versus untreated controls at 24 h
    kill <- emax * DOSE_AMPICILLIN_MGKGD^hill / (DOSE_AMPICILLIN_MGKGD^hill + ed50^hill)

    d/dt(bact) <- log(10) * ((growth - kill) / 24) * bact
    bact(0) <- 1

    log_cfu <- log10(bact)
    log_cfu ~ add(sdArm)
  })
}
