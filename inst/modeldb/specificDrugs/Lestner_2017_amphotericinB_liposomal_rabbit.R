Lestner_2017_amphotericinB_liposomal_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit). Rabbit pharmacokinetic model of liposomal",
    "amphotericin B (AmBisome) from the cryptococcal-meningoencephalitis",
    "bridging study of Lestner 2017. Two-compartment disposition in which the",
    "central volume CONTRACTS with time: the volume is carried as an ODE",
    "state (vcentral) that starts at Vini and relaxes towards a smaller value,",
    "and the central elimination rate is clearance divided by that",
    "time-varying volume. Fitted by nonparametric population modelling",
    "(Pmetrics). The companion murine PK-PD model is",
    "modellib('Lestner_2017_amphotericinB_liposomal_mouse')."
  )
  reference <- paste(
    "Lestner J, McEntee L, Johnson A, Livermore J, Whalley S, Schwartz J,",
    "Perfect JR, Harrison T, Hope W. Experimental Models of Short Courses of",
    "Liposomal Amphotericin B for Induction Therapy for Cryptococcal",
    "Meningitis. Antimicrob Agents Chemother. 2017;61(6):e00090-17.",
    "doi:10.1128/AAC.00090-17"
  )
  vignette <- "Lestner_2017_amphotericinB_liposomal"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Lestner 2017 Equations 5-8: X1, X2 are amounts of liposomal amphotericin B
  # (mg) in the central and peripheral compartments; X3 is the time-varying
  # central VOLUME (L), not a drug amount, so it is a genuinely
  # paper-mechanistic state with no canonical analogue.
  paper_specific_compartments <- c("vcentral")

  compartmentData <- list(
    central = list(
      analyte = "liposomal amphotericin B",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "liposomal amphotericin B",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    vcentral = list(
      analyte = "(none: this state is the time-varying central volume, L)",
      units = "L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "rabbit",
    n_subjects = paste(
      "Groups of rabbits receiving a single 5 mg/kg dose, three doses of",
      "5 mg/kg/day, and daily 5 mg/kg/day therapy (Lestner 2017 Materials and",
      "methods, 'PK-PD studies'); the PK was fitted to the pooled plasma data."
    ),
    n_studies = 1L,
    disease_state = paste(
      "Cryptococcal meningoencephalitis in the Perfect rabbit model:",
      "anaesthetised rabbits infected by cisternal injection of Cryptococcus",
      "neoformans and treated from day 2 (single dose) or day 2 onward",
      "(abbreviated and daily regimens) post-inoculation."
    ),
    dose_range = paste(
      "Liposomal amphotericin B 5 mg/kg intravenously: a single dose, three",
      "doses every 24 h, or daily dosing."
    ),
    regions = "United Kingdom (University of Liverpool)",
    notes = paste(
      "The rabbit plasma PK was modelled with Pmetrics. Inspection of the data",
      "suggested the volume of distribution contracted with time, as the same",
      "group described in children; this is encoded as a first-order relaxation",
      "of the central volume (Equation 7). The coefficients of determination",
      "for the observed-versus-predicted regression were 0.87 before and 0.98",
      "after the Bayesian step."
    )
  )

  ini({
    # ================================================================
    # Structural parameters: Lestner 2017 'PK-PD relationships in rabbits'
    # (mean +/- SD). The MEANS are the typical values ('The mean parameter
    # values best accounted for the observed PK data'). Nonparametric SDs are
    # carried as log-normal IIV, omega^2 = log(1 + (SD / mean)^2).
    # ================================================================
    lcl <- log(0.018)
    label("Clearance from the central compartment CLS (L/h)") # text: CLS = 0.018 +/- 0.008 L/h
    lk12 <- log(10.37)
    label("Central-to-peripheral rate constant Kcp (1/h)") # text: Kcp = 10.37 +/- 0.416 /h
    lk21 <- log(26.09)
    label("Peripheral-to-central rate constant Kpc (1/h)") # text: Kpc = 26.09 +/- 0.96 /h
    lkdecay_vcentral <- log(0.093)
    label("First-order rate constant K of central-volume contraction (1/h)") # text: K = 0.093 +/- 0.04 /h
    lrbase_vcentral <- log(4.717)
    label("Initial central volume Vini (L)") # text: Vini = 4.717 +/- 0.233 L
    lksyn_vcentral <- log(0.003)
    label("Final-volume term Vfin in the volume-contraction equation (L)") # text: Vfin = 0.003 +/- 0.002 L

    etalcl ~ 0.180262 # SD 0.008 on mean 0.018 -> log(1 + (0.008/0.018)^2)
    etalk12 ~ 0.00160798 # SD 0.416 on mean 10.37 -> log(1 + (0.416/10.37)^2)
    etalk21 ~ 0.00135301 # SD 0.96 on mean 26.09 -> log(1 + (0.96/26.09)^2)
    etalkdecay_vcentral ~ 0.169736 # SD 0.04 on mean 0.093 -> log(1 + (0.04/0.093)^2)
    etalrbase_vcentral ~ 0.00243697 # SD 0.233 on mean 4.717 -> log(1 + (0.233/4.717)^2)
    etalksyn_vcentral ~ 0.367725 # SD 0.002 on mean 0.003 -> log(1 + (0.002/0.003)^2)

    # Residual error: Pmetrics weighted each observation by its measured
    # variance; the amphotericin B assay had intra- and interday variation
    # <7% (Lestner 2017 Materials and methods), used as the proportional
    # residual SD.
    propSd <- fixed(0.07)
    label("Proportional residual SD for plasma amphotericin B; from the assay imprecision (fraction)") # assay CV <7%
  })

  model({
    cl <- exp(lcl + etalcl)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    kdecay_vcentral <- exp(lkdecay_vcentral + etalkdecay_vcentral)
    rbase_vcentral <- exp(lrbase_vcentral + etalrbase_vcentral)
    ksyn_vcentral <- exp(lksyn_vcentral + etalksyn_vcentral)

    # Lestner 2017 Equations 5-7. The intravenous injection R1 is applied on
    # the dosing rows (bolus into central). The central elimination rate is
    # CLS divided by the time-varying central volume, so elimination
    # accelerates as the volume contracts.
    d/dt(central) <- -(cl / vcentral + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # Equation 7, written exactly as published: dX3/dt = -X3 * K + Vfin. The
    # steady-state volume this implies is Vfin / K, not Vfin itself (see the
    # vignette 'Assumptions and deviations').
    d/dt(vcentral) <- -vcentral * kdecay_vcentral + ksyn_vcentral

    vcentral(0) <- rbase_vcentral

    # Lestner 2017 Equation 8: Y1 = X1 / X3 (amount / volume = concentration).
    Cc <- central / vcentral

    Cc ~ prop(propSd)
  })
}
