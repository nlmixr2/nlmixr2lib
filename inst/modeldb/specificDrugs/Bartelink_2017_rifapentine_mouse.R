Bartelink_2017_rifapentine_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, BALB/c and nude). Quantitative systems-pharmacology",
    "PK/PD model of rifapentine against Mycobacterium tuberculosis (H37Rv) in",
    "mice, from the Bartelink 2017 mouse-to-human translational tuberculosis",
    "model. Mouse rifapentine pharmacokinetics are one-compartment with",
    "first-order oral absorption and saturable (Michaelis-Menten) clearance",
    "(Supplement Table S1a); the plasma concentration drives a sigmoidal Emax",
    "enhancement of the bacterial death rate (Eq. 3, Eq. 7) on top of the",
    "capacity-limited growth / immune sub-model (see",
    "Bartelink_2017_tuberculosis_mouse). In treated animals the adaptive-immune",
    "killing is the constant Eq. 2 right-hand term thetaKDOI.0 (immune killing at",
    "average incubation time); the incubation-time-dependent increment thetaKDOI.t",
    "needs the unreported mean incubation time and is omitted pending author",
    "clarification (see the vignette Errata). Doses are in mg/kg and the volumes",
    "and clearances are per kg, so body weight cancels and the concentration is",
    "in mg/L directly."
  )
  reference <- paste(
    "Bartelink IH, Zhang N, Keizer RJ, Strydom N, Converse PJ, Dooley KE,",
    "Nuermberger EL, Savic RM. New Paradigm for Translational Modeling to",
    "Predict Long-term Tuberculosis Treatment Response. Clin Transl Sci.",
    "2017;10(5):366-379. doi:10.1111/cts.12472."
  )
  vignette <- "Bartelink_2017_tuberculosis"
  paper_specific_parameters <- c(
    "kdoi"
  )

  units <- list(time = "day", dosing = "mg/kg", concentration = "mg/L")

  covariateData <- list(
    IMMUNE_STATE = list(
      description = "Host adaptive-immune competence (experimental design factor)",
      units = "(categorical)",
      type = "categorical",
      reference_category = "0",
      notes = paste(
        "For Bartelink 2017, level 2 = immune-competent BALB/c mice and level 0 =",
        "athymic nude mice. In treated animals the immune killing is the constant",
        "thetaKDOI.0 scaled by IMMUNE_STATE / 2, so level 2 applies the full",
        "treated-animal immune killing and level 0 switches it off."
      ),
      source_name = "immune function (Table 1: BALB/c vs nude)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "rifapentine", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifapentine", units = "mg/kg", specimen = "plasma", verified = TRUE),
    bacteria = list(
      analyte = "Mycobacterium tuberculosis H37Rv (lung CFU)",
      units = "CFU",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (BALB/c and athymic nude)",
    n_subjects = "2,187 mice (PK and PD pooled across published and unpublished studies); rifapentine PK n = 69 samples",
    n_studies = NA_integer_,
    weight_range = "doses in mg/kg, PK parameters per kg; mice weigh about 20 g",
    disease_state = "Aerosol infection with Mycobacterium tuberculosis H37Rv",
    dose_range = "Rifapentine 5-20 mg/kg once daily (PK sampled at 5-20 mg/kg, 5 days/week, steady state after 3 weeks)",
    regions = "United States (Johns Hopkins University); analysis at UCSF",
    notes = paste(
      "Bartelink 2017 Supplement Tables S1a (mouse PK) and S1c (drug effect),",
      "Figures 2a (PK), 3e (dose-response CFU) and Supplement Figure S4c-d.",
      "Mouse PK time was in hours and is converted to per-day here (x24). The",
      "saturable clearance maximum rate Vmax is per kg (reported 1.29 in",
      "units labelled L/kg/h in Table S1a, used here as a maximum elimination",
      "rate of 1.29 mg/kg/h as it reproduces Figure 2a)."
    )
  )

  ini({
    # Mouse rifapentine PK: 1-compartment, first-order absorption, saturable
    # (Michaelis-Menten) clearance. Bartelink 2017 Supplement Table S1a.
    # Rates converted from per-hour to per-day (x24).
    lka <- log(0.525 * 24)
    label("First-order absorption rate constant KA (1/day)") # S1a KA = 0.525/h [RSE 49%]
    lvmax <- log(1.29 * 24)
    label("Maximum elimination rate Vmax (mg/day/kg)") # S1a Vmax = 1.29 mg/kg/h [RSE 16%]
    lkm <- log(54.1)
    label("Concentration at half-maximal elimination KM (mg/L)") # S1a KM = 54.1 mg/L [RSE 20%]
    lvc <- log(0.675)
    label("Central volume of distribution V1 (L/kg)") # S1a V1 = 0.675 L/kg [RSE 5%]
    lfdepot <- fixed(log(1))
    label("Oral bioavailability F; typical value 1 (fraction)") # S1a: F not identifiable, typical value 1, IIV on F estimated

    # Mouse rifapentine drug effect on bacterial death: sigmoidal Emax (Eq. 7),
    # Supplement Table S1c. Emax was fixed.
    lec50 <- log(0.50)
    label("Concentration producing half-maximal effect EC50 (mg/L)") # S1c EC50 = 0.50 mg/L [RSE 46%]
    lemax <- fixed(log(1.00))
    label("Maximum bacterial-killing rate Emax (1/day)") # S1c Emax = 1.00/day (fixed)
    hill <- 0.86
    label("Sigmoidicity of the concentration-effect relationship (unitless)") # S1c gamma = 0.86 [RSE 19%]

    # Growth / immune sub-model, shared with Bartelink_2017_tuberculosis_mouse.
    kgrow <- fixed(0.78)
    label("Bacterial growth rate constant Kg (1/day)") # S1b Kgrowth = 0.78/day
    kdeath <- fixed(0.13)
    label("Natural bacterial death rate constant Kd (1/day)") # Methods Eq. 3-5: Kd = Kg - Knet = 0.78 - 0.65
    lbmax <- log(10^7.91)
    label("Maximum (carrying-capacity) bacterial burden Bmax (CFU)") # S1b Bmax = 7.91 log10 CFU
    kdoi <- fixed(0.042)
    label("Treated-animal immune killing at average incubation thetaKDOI.0 (1/day)") # S1b thetaKDOI.0 = 0.042/day
    lbaseline <- log(10^7.5)
    label("Pre-treatment bacterial burden at start of treatment (CFU)") # Fig 3e start approx 7.5 log10 CFU (grown to near carrying capacity)

    # Between-subject / between-study variability. PK: IIV on F 15% (S1a),
    # omega^2 = ln(1+0.15^2) = 0.0222. PD: Baseline 65% CV, Bmax 172% CV,
    # correlation 74% (S1c), omega^2 = ln(1+CV^2), covariance 0.74*0.593*1.173.
    etalfdepot ~ 0.0222 # S1a IIV on F = 15% CV
    etalbaseline + etalbmax ~ c(0.3524, 0.515, 1.376) # S1c Baseline 65% CV, Bmax 172% CV, correlation 74%

    # Residual error. PK combined proportional 20% + additive 0.171 mg/L (S1a).
    # CFU additive on log10 combining shared 41% and replicate-specific 77% CV
    # (S1c): 0.342 log10 CFU.
    propSd <- 0.20
    label("Proportional residual error on rifapentine concentration (fraction)") # S1a proportional residual error 20%
    addSd <- 0.171
    label("Additive residual error on rifapentine concentration (mg/L)") # S1a additive residual error 0.171
    addSd_log_cfu <- 0.342
    label("Additive residual error on log10 CFU (log10 CFU)") # S1c shared 41% + replicate-specific 77% CV, combined
  })

  model({
    ka <- exp(lka)
    vmax <- exp(lvmax)
    km <- exp(lkm)
    vc <- exp(lvc)
    ec50 <- exp(lec50)
    emax <- exp(lemax)
    bmax <- exp(lbmax + etalbmax)

    # First-order absorption, 1-compartment with saturable (Michaelis-Menten)
    # clearance.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - vmax * (central / vc) / (km + central / vc)
    f(depot) <- exp(lfdepot + etalfdepot)
    Cc <- central / vc

    # Sigmoidal Emax enhancement of bacterial death (Eq. 7).
    edrug <- emax * Cc^hill / (ec50^hill + Cc^hill)

    # Treated-animal immune killing (constant at average incubation time).
    immune_competent <- IMMUNE_STATE / 2
    kimmune <- kdoi * immune_competent

    d/dt(bacteria) <- kgrow * (1 - bacteria / bmax) * bacteria - (kdeath + kimmune + edrug) * bacteria
    bacteria(0) <- exp(lbaseline + etalbaseline)

    log_cfu <- log10(bacteria + 1)

    Cc ~ prop(propSd) + add(addSd)
    log_cfu ~ add(addSd_log_cfu)
  })
}
