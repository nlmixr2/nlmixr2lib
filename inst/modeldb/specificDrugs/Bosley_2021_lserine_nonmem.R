Bosley_2021_lserine_nonmem <- function() {
  description <- paste(
    "One-compartment population PK model for oral L-serine in healthy adult men, with",
    "first-order absorption from a gut dose compartment, first-order clearance from plasma",
    "and a constant zero-order endogenous serine production into plasma (Bosley 2021).",
    "NONMEM re-fit, with log-normal parameters and a proportional residual error, that the",
    "authors ran to check their SimBiology population fit; it carries the only reported",
    "between-subject variances (on kabs and CL/VD). F/VD is re-expressed here as the",
    "apparent volume V/F. The residual error magnitude is not reported and is encoded as a",
    "fixed zero. The SimBiology (nlmefit) fit used for dose-setting is",
    "modellib('Bosley_2021_lserine_nlmefit')."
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
    # Bosley 2021 Table 6 ('Population fit parameters from NONMEM'),
    # 'Population' row. 'Modeling and Analysis': "Parameter distribution was
    # implemented as lognormal."
    lka <- log(2.75); label("First-order absorption rate constant kabs (1/h)") # Table 6 'Population' Kabs = 2.75 1/hour

    # The paper estimates F/VD = 4.58 x 10^-3 1/L because neither F nor VD is
    # identifiable from oral data alone (Equation 3). Equation 3 depends on F
    # and VD only through this ratio, so it is re-expressed exactly as the
    # apparent volume V/F = 1 / (F/VD) = 1000 / 4.58 = 218.3 L. A log-normal
    # eta on F/VD is the negative of an eta on V/F, with the same variance.
    lvc <- log(1000 / 4.58); label("Apparent volume of distribution V/F = 1/(F/VD) (L)") # Table 6 'Population' F/VD x 1,000 = 4.58 1/Liter

    lkel <- log(0.312); label("Elimination rate constant CL/VD (1/h)") # Table 6 'Population' CL/VD = 0.312 1/hour
    lkin <- log(32.1); label("Endogenous serine production rate per volume kgen/VD (umol/L/h)") # Table 6 'Population' kgen/VD = 32.1 Umol/(hr*liter)

    # Between-subject variability, Table 6 'Eta value' row, read as the
    # NONMEM OMEGA variance of the log-normal random effect. The F/VD and
    # kgen/VD etas were "so small as to not allow noticeable variability [...]
    # and could be fixed in the estimation scheme"; the small values they were
    # fixed to are not printed, so they are encoded as fixed zeros.
    etalka ~ 0.921 # Table 6 'Eta value' Kabs = 0.921
    etalvc ~ fixed(0) # Table 6 'Eta value' F/VD: 'Small', held constant at an unprinted value
    etalkel ~ 0.0135 # Table 6 'Eta value' CL/VD = 0.0135
    etalkin ~ fixed(0) # Table 6 'Eta value' kgen/VD: 'Small', held constant at an unprinted value

    # Residual error: 'Modeling and Analysis': "The proportional error model
    # gave nearly the same results as the mixed model, and so proportional
    # error was used." Its magnitude is not reported.
    propSd <- fixed(0); label("Proportional residual error (fraction)") # 'Modeling and Analysis': proportional error model; magnitude not reported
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
    Cc ~ prop(propSd)
  })
}
