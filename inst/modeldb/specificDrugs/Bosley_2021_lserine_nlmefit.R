Bosley_2021_lserine_nlmefit <- function() {
  description <- paste(
    "One-compartment population PK model for oral L-serine in healthy adult men, with",
    "first-order absorption from a gut dose compartment, first-order clearance from plasma",
    "and a constant zero-order endogenous serine production into plasma (Bosley 2021).",
    "Estimated in SimBiology (nlmefit) with the poorly identified volume and bioavailability",
    "replaced by ratios (F/VD, CL/VD, kgen/VD); these are the population estimates the",
    "authors used for dose-setting. F/VD is re-expressed here as the apparent volume V/F.",
    "The between-subject variances and the residual error magnitude are not reported, so",
    "they are encoded as fixed zeros and simulations are typical-value only. The companion",
    "NONMEM re-fit of the same model to the same data is",
    "modellib('Bosley_2021_lserine_nonmem')."
  )
  reference <- paste(
    "Bosley JR, Bjornson E, Zhang C, Turkez H, Nielsen J, Uhlen M, Boren J, Mardinoglu A.",
    "Informing Pharmacokinetic Models With Physiological Data: Oral Population Modeling of",
    "L-Serine in Humans. Front Pharmacol. 2021;12:643179. doi:10.3389/fphar.2021.643179"
  )
  vignette <- "Bosley_2021_lserine"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  # Bosley 2021 Figure 3 (SimBiology diagram): a 'Stomach' compartment holding
  # the oral dose and a 'Plasma' compartment receiving absorption and the
  # endogenous production, with hepatic and tissue clearance out of plasma.
  # `central` holds the apparent amount C * V/F (see the lvc comment in ini()).
  compartmentData <- list(
    depot = list(
      analyte = "L-serine (oral dose)",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "L-serine (endogenous plus exogenous)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  # No covariate enters model(). Bosley 2021 'Modeling and Analysis': "We
  # evaluated weight and height as potential covariates. [...] Our final model
  # did not include covariates."
  covariateData <- NULL
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened and not retained ('Modeling and Analysis'). Table 2: mean 82.8 (SD 16.5), median 78.9, range 61.0-114.8 kg."
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      notes = "Screened and not retained ('Modeling and Analysis'). Table 2: mean 177.0 (SD 8.3), median 175.0, range 166.0-192.5 cm."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "not reported (adult volunteers)",
    weight_range = "61.0-114.8 kg (mean 82.8, median 78.9; Table 2)",
    height_range = "166.0-192.5 cm (mean 177.0; Table 2)",
    bmi_range = "19.4-34.5 kg/m^2 (mean 26.4; Table 2)",
    sex_female_pct = 0,
    race_ethnicity = "not reported",
    disease_state = "Generally healthy adult men; one subject had type 1 diabetes ('Results-Clinical Trial').",
    dose_range = paste(
      "20 g L-serine powder in 200 g water, oral, morning after an overnight fast, on two",
      "consecutive days: day 4 together with 1 g nicotinamide riboside, 3 g L-carnitine and",
      "5 g N-acetylcysteine (the 'cocktail'), day 5 alone (second dose 25.3-26.3 h after the first)."
    ),
    regions = "Turkey (Koc University, Istanbul)",
    notes = paste(
      "Phase I-A calibration trial NCT03838822, 10 male participants, 5-day protocol.",
      "Serine was analysed in 8 samples on day 4 and 1 on day 5 plus pre-dose samples on days",
      "1-3; the mean pre-dose serine was 117 (SEM 6.7) umol/L ('Results-Clinical Trial')."
    )
  )

  ini({
    # Bosley 2021 Table 5 ('Parameters from population fit using SimBiology
    # nlmefit'), 'Population' row. The parameters were estimated on the log
    # scale; the 'Pop -SEM' / 'Pop +SEM' rows are exp(log estimate -/+ SE).
    lka <- log(2.88); label("First-order absorption rate constant kabs (1/h)") # Table 5 'Population' Kabs = 2.88 1/hour (Pop -/+ SEM 1.88-4.42)

    # The paper estimates F/VD = 4.29 x 10^-3 1/L because neither F nor VD is
    # identifiable from oral data alone (Equation 3). Equation 3 depends on F
    # and VD only through this ratio, so it is re-expressed exactly as the
    # apparent volume V/F = 1 / (F/VD) = 1000 / 4.29 = 233.1 L. A log-normal
    # eta on F/VD is the negative of an eta on V/F, with the same variance.
    lvc <- log(1000 / 4.29); label("Apparent volume of distribution V/F = 1/(F/VD) (L)") # Table 5 'Population' F/VD x 1,000 = 4.29 1/Liter (Pop -/+ SEM 3.96-4.64)

    lkel <- log(0.288); label("Elimination rate constant CL/VD (1/h)") # Table 5 'Population' CL/VD = 0.288 1/hour (Pop -/+ SEM 0.266-0.312)
    lkin <- log(29.6); label("Endogenous serine production rate per volume kgen/VD (umol/L/h)") # Table 5 'Population' kgen/VD = 29.6 Umol/(hr*liter) (Pop -/+ SEM 27.0-32.3); the Discussion quotes the same 29.6 umol/L/hr

    # Between-subject variability: all four parameters were log-normal random
    # effects in nlmefit, but no variance is printed. Table 5 'Minimum' and
    # 'Maximum' (the range of the individual estimates) and Figure 6A show
    # that only F/VD varied between subjects (3.47-4.87 x 10^-3 1/L,
    # random effects roughly -0.21 to +0.13 on the log scale); kabs, CL/VD and
    # kgen/VD collapsed to the population value. The unreported variances
    # are encoded as fixed zeros rather than invented.
    etalka ~ fixed(0) # Table 5 Kabs min 2.88 / max 2.89: no visible variability; variance not reported
    etalvc ~ fixed(0) # Table 5 F/VD min 3.47 / max 4.87 and Figure 6A: variability present, variance not reported
    etalkel ~ fixed(0) # Table 5 CL/VD min = max = 0.288: no visible variability; variance not reported
    etalkin ~ fixed(0) # Table 5 kgen/VD min = max = 29.6: no visible variability; variance not reported

    # Residual error: the text says nlmefit used a combined (constant plus
    # proportional) error model; the Table 5 caption says proportional. No
    # magnitude is reported for either, so both terms are carried as fixed
    # zeros for a user to supply.
    propSd <- fixed(0); label("Proportional residual error (fraction)") # 'Modeling and Analysis': combined error model; Table 5 caption: proportional; magnitude not reported
    addSd <- fixed(0); label("Additive residual error (umol/L)") # 'Modeling and Analysis': combined error model; magnitude not reported
  })

  model({
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    kel <- exp(lkel + etalkel)
    kin <- exp(lkin + etalkin)

    # Equation 1: dD/dt = -kabs * D (+ the oral dose into D).
    d/dt(depot) <- -ka * depot
    # Equation 3: dC/dt = (F/VD) kabs D + kgen/VD - (CL/VD) C, multiplied
    # through by V/F so the state is the apparent amount C * V/F.
    d/dt(central) <- ka * depot + kin * vc - kel * central

    # Plasma serine starts at the endogenous steady state kgen/CL. Figure 3
    # shows an 'Initialization' rule on plasma serine and Figure 5 shows flat
    # pre-dose population predictions; the rule itself is not printed.
    central(0) <- vc * kin / kel

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
