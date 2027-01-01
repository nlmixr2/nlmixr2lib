Good_2023_dimethyltryptamine_20mg <- function() {
  description <- paste(
    "One-compartment intravenous pharmacokinetic model with first-order",
    "elimination for N,N-dimethyltryptamine (DMT) at the 20 mg DMT fumarate",
    "dose level (12.4 mg DMT free base) in healthy adults (Good 2023, Eq. 6 and",
    "Table 3). Fitted by iteratively reweighted non-linear least squares with",
    "1/concentration weighting, in PCModfit 6.9, to individual plasma",
    "concentration-time data from five subjects given a 30-second intravenous",
    "bolus in the Timmermann clinical studies; one of three independent",
    "dose-level-specific fits used to design the two-phase infusion regimens of",
    "the phase I trial NCT04673383. Deterministic typical-value model: the",
    "authors fitted one curve per dose level, so no between-subject",
    "variability was estimated, and no residual error magnitude was reported",
    "(propSd set to 0)."
  )
  reference <- paste(
    "Good M, Joel Z, Benway T, Routledge C, Timmermann C, Erritzoe D,",
    "Weaver R, Allen G, Hughes C, Topping H, Bowman A, James E.",
    "Pharmacokinetics of N,N-dimethyltryptamine in Humans.",
    "Eur J Drug Metab Pharmacokinet. 2023;48(3):311-327.",
    "doi:10.1007/s13318-023-00822-y"
  )
  vignette <- "Good_2023_dimethyltryptamine"
  units <- list(time = "min", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Screened post hoc in the phase I cohort by hierarchical regression",
        "against dose-normalised Cmax (beta = 0.107, p = 0.671) and C5min",
        "(beta = -0.215, p = 0.426) and not retained; the authors concluded",
        "that fixed, rather than weight-based, dosing of DMT is appropriate."
      )
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m2",
      type = "continuous",
      notes = paste(
        "Screened post hoc in the phase I cohort by hierarchical regression",
        "against dose-normalised Cmax (beta = 0.179, p = 0.508) and C5min",
        "(beta = -0.490, p = 0.078) and not retained."
      )
    )
  )

  compartmentData <- list(
    central = list(analyte = "dimethyltryptamine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 5L, # Dose Rationale: '5 subjects at 20 mg' of the 12 modelled adults
    n_studies = 1L,
    disease_state = "healthy volunteers",
    dose_range = "20 mg DMT fumarate (12.4 mg DMT free base) as a single 30-second intravenous bolus",
    regions = "United Kingdom (London).",
    notes = paste(
      "Good 2023 fitted this model before its own phase I trial, to plasma",
      "concentration-time data from 12 healthy adults dosed across three",
      "intravenous bolus dose levels in the clinical studies of Timmermann",
      "et al. (Front Psychol. 2018;9:1424, doi:10.3389/fpsyg.2018.01424; Sci",
      "Rep. 2019;9:16324, doi:10.1038/s41598-019-51974-4), reported as",
      "references 17 and 23. Good 2023 does not tabulate the demographics of",
      "those 12 subjects. The fumarate dose of this level is 20 mg: the Dose",
      "Rationale text states '5 subjects at 20 mg', the free-base dose that",
      "labels the Table 3 row is 12.4 mg, and 20 mg of the 1:1 fumarate salt",
      "carries 20 * 188.27 / 304.35 = 12.4 mg of free base, whereas 21 mg",
      "would carry 13.0 mg. Eckernas et al. 2022, modelling the same subjects,",
      "likewise reports 20 mg. The 'freebase equivalent of ... 21 mg fumarate'",
      "in the Table 3 footnote is therefore inconsistent with the table it",
      "annotates. The same underlying dataset was modelled as a",
      "two-compartment population PK/PD model by Eckernas et al. 2022",
      "(doi:10.1111/cts.13410), packaged here as",
      "Eckernas_2022_dimethyltryptamine; the two are independent analyses by",
      "different authors, not duplicates. The demographics in Good 2023",
      "Table 7 describe the separate phase I infusion cohorts, which were not",
      "used to fit this model."
    )
  )

  ini({
    # Table 3, 'Mean of individual parameters' columns, row 'Dose 12.4 mg'
    # (free-base equivalent of 20 mg DMT fumarate).
    lvc <- log(196.8); label("Central volume of distribution V1 (L)")                      # Table 3: V1 = 196.8 L, %Error 11.1
    lkel <- log(0.109); label("First-order elimination rate constant Ke (1/min)")          # Table 3: Ke = 0.109 1/min, %Error 14.1; t1/2 = 0.693/Ke = 6.4 min

    # Eq. 6 was fitted by iteratively reweighted non-linear least squares with
    # 1/concentration weighting. That weighting implies a residual variance
    # between additive and proportional, but no residual error magnitude is
    # reported anywhere in Good 2023; the tabulated %Error values are the
    # relative standard errors of V1 and Ke, not a residual error model.
    propSd <- fixed(0); label("Proportional residual error; not published (fraction)")     # Not reported in Good 2023
  })

  model({
    vc <- exp(lvc)
    kel <- exp(lkel)

    # Eq. 6, C = k0 / (V1 * lambda1) * (exp(lambda1 * t*) - 1) * exp(-lambda1 * t),
    # is the closed-form solution of this one-compartment model for a
    # constant-rate infusion, with lambda1 = Ke. Solving the ODE reproduces it
    # for any infusion duration, including the 30-second bolus the data came
    # from and the two-phase infusions the model was used to design.
    d/dt(central) <- -kel * central

    # Doses are mg of DMT free base (Table 3 rows are labelled by the
    # free-base equivalent) and volume is in L, so central / vc is in mg/L
    # = ug/mL; x1000 yields the ng/mL of the published concentrations.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
