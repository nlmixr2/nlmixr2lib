Armeni_2025_ava2pd_solid <- function() {
  description <- paste(
    "Three-compartment linear-chain population PK model for avenanthramide 2pd (dihydro-avenanthramide 2p)",
    "(dihydro form of avenanthramide 2p), an avenanthramide biomarker of oat (Avena sativa) intake, after a",
    "single oral dose of the solid oat product (62 g malted oat flakes) in healthy",
    "adults. The structure (Supplementary Figure S3) is two sequential",
    "first-order absorption compartments (depot Aa1 -> transit1 Aa2 ->",
    "central A1) sharing a single absorption rate constant ka, followed by",
    "first-order elimination ke from the central (plasma) compartment; the",
    "second absorption compartment reproduces the shoulder / secondary",
    "absorption peak seen near 3-4 h. Fitted in nlmixr2 by nonlinear",
    "mixed effects with log-normal inter-individual variability on all three",
    "parameters (ka, V, ke). V is an apparent volume V/F (no bioavailability",
    "term was identifiable from oral-only data), so the dosed amount in nmol",
    "enters the depot and central/V lands in nmol/L (= nM), the assay units.",
    "This is the solid-matrix fit; the companion liquid-matrix fit for the same",
    "compound is Armeni_2025_ava2pd_liquid, and all 14 per-compound,",
    "per-matrix fits in this paper share the vignette",
    "Armeni_2025_oat_avenanthramides_avenacosides.",
    sep = " "
  )
  reference <- paste(
    "Armeni M, Cardilin T, Fristedt R, Karlsson T, Jenkins CO, Nordin E,",
    "Qin P, Jirstrand M, Kristiansen K, Savolainen O, Landberg R.",
    "Avenanthramides and avenacosides as biomarkers of oat intake: a",
    "pharmacokinetic study of solid and liquid oat consumption under single",
    "and repeated dose conditions.",
    "Nutr J. 2025;24(1):205.",
    "doi:10.1186/s12937-025-01204-7.",
    sep = " "
  )
  vignette <- "Armeni_2025_oat_avenanthramides_avenacosides"
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "nmol/L"
  )
  dosing <- c("depot")

  # Linear absorption chain: the dose enters depot (Aa1), passes through
  # transit1 (Aa2) and into central (A1, plasma). States carry amount in
  # nmol; central / vc gives nmol/L == nM, the units of the plasma assay.
  compartmentData <- list(
    depot = list(
      analyte = "avenanthramide 2pd (dihydro-avenanthramide 2p)",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "avenanthramide 2pd (dihydro-avenanthramide 2p)",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "avenanthramide 2pd (dihydro-avenanthramide 2p)",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 21L,
    n_studies = 1L,
    age_range = "mean 49 (SD 19) years; inclusion 18-80 years",
    sex_female_pct = 57,
    disease_state = "Healthy adults",
    dose_range = paste(
      "Single oral dose of the solid oat product (62 g malted oat flakes),",
      "providing 5260 nmol of avenanthramide 2pd (dihydro-avenanthramide 2p) (Table 1). Postprandial plasma",
      "sampling over 24 h (0, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 5, 6, 7, 8,",
      "24 h)."
    ),
    regions = "Sweden (Gothenburg area)",
    notes = paste(
      "Non-blinded randomized two-way crossover study (NCT05511077); 21 of",
      "23 enrolled participants (9 men, 12 women) completed, mean BMI 23.8",
      "(SD 2.4) kg/m2. Each of the seven measured oat metabolites (AVA 2p,",
      "AVA 2c, AVA 2f, AVA 2pd, AVA 2fd, avenacoside A, avenacoside B) was",
      "modelled separately for each matrix, giving 14 independent fits. Only",
      "the single-dose postprandial (phase I) data were used for parameter",
      "estimation; phase II repeated-dose fasting samples were used to",
      "validate the predictions. See Armeni 2025 Methods and Table S1."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Structural parameters -- Armeni 2025 Table S1, avenanthramide 2pd (dihydro-avenanthramide 2p), solid
    # column (final estimates with relative standard error, RSE%). ka is
    # shared by both absorption transfers (Figure S3). V is apparent V/F.
    # ------------------------------------------------------------------
    lka <- log(1.5)
    label("Absorption rate constant ka, shared by both absorption transfers (1/h)")  # Table S1 avenanthramide 2pd (dihydro-avenanthramide 2p) solid: ka = 1.5 /h (RSE 10%)
    lvc <- log(190)
    label("Apparent central volume of distribution V/F (L)")  # Table S1 avenanthramide 2pd (dihydro-avenanthramide 2p) solid: V = 190 L (RSE 22%)
    lkel <- log(0.27)
    label("Elimination rate constant ke from central (1/h)")  # Table S1 avenanthramide 2pd (dihydro-avenanthramide 2p) solid: ke = 0.27 /h (RSE 17%)

    # ------------------------------------------------------------------
    # IIV -- Armeni 2025 Table S1, IIV (CV%) columns. Methods: log-normal
    # inter-individual variability on all three parameters,
    # theta_i = theta * exp(eta), var(eta) = log(1 + CV^2).
    # ------------------------------------------------------------------
    etalka ~ log(1 + 0.11^2)  # Table S1 avenanthramide 2pd (dihydro-avenanthramide 2p) solid: IIV ka = 11% CV
    etalvc ~ log(1 + 0.29^2)  # Table S1 avenanthramide 2pd (dihydro-avenanthramide 2p) solid: IIV V = 29% CV
    etalkel ~ log(1 + 0.59^2)  # Table S1 avenanthramide 2pd (dihydro-avenanthramide 2p) solid: IIV ke = 59% CV

    # ------------------------------------------------------------------
    # Residual error -- NOT reported anywhere in Armeni 2025 (neither the
    # main text, Table 2, nor Table S1 give a residual-error model or
    # value). Fixed to zero so the packaged model reproduces the authors'
    # reported typical and inter-individual structure without inventing an
    # unreported variance. See the vignette "Assumptions and deviations".
    # ------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual error, not reported in source (fraction)")
  })

  model({
    # Individual parameters (log-normal IIV).
    ka <- exp(lka + etalka)
    vc <- exp(lvc + etalvc)
    kel <- exp(lkel + etalkel)

    # Linear two-absorption-compartment chain with first-order elimination
    # (Armeni 2025 Figure S3): depot (Aa1) -> transit1 (Aa2) -> central
    # (A1), the two absorption transfers sharing ka; ke eliminates from
    # central. The authors selected this two-absorption-compartment form
    # over a single-absorption model because a shoulder / secondary peak
    # appears at 3-4 h (Results, Discussion).
    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - ka * transit1
    d/dt(central) <- ka * transit1 - kel * central

    # Observation. Amount in nmol over apparent volume in L gives nmol/L
    # (= nM), the units of the plasma assay (Figure 4).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
