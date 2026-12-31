Agudelo_2019_imipenem_generic_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female Udea:ICR(CD-1), thigh-infected",
    "with Pseudomonas aeruginosa GRP-0019). Two-compartment subcutaneous",
    "population PK model for a generic product of imipenem-cilastatin",
    "(Inem, IVAX/Ranbaxy; imipenem-to-cilastatin ratio 1:0.7) in neutropenic",
    "infected mice, fitted non-parametrically with the NPAG algorithm in",
    "Pmetrics across single subcutaneous doses of 10, 20, and 40 mg/kg",
    "(Agudelo 2019, S3 Table; 24 support points). Parameterised in",
    "micro-constants (Ke, KCP, KPC, Ka) and an absolute central volume V",
    "(not weight-normalised; experimental mice weighed 23-27 g). Typical",
    "values are the published NPAG medians; the discrete joint support-point",
    "distribution is approximated by independent log-normal marginals whose",
    "variances match the published CV = SD/Mean via omega^2 =",
    "log((SD/Mean)^2 + 1). Residual error is not reported and is carried as",
    "fixed(0). Serum concentrations of active imipenem were measured by",
    "microbiological bioassay; the generic met bioequivalence criteria",
    "against the innovator (geometric mean AUC generic/innovator ratio 95%,",
    "90% CI 95-104) despite failing therapeutic equivalence in vivo.",
    "Companion model for the innovator product (Tienam) fitted in a separate",
    "NPAG run is Agudelo_2019_imipenem_innovator_mouse.",
    sep = " "
  )
  reference <- paste(
    "Agudelo M, Rodriguez CA, Zuluaga AF, Vesga O. (2019).",
    "Nontherapeutic equivalence of a generic product of imipenem-cilastatin",
    "is caused more by chemical instability of the active pharmaceutical",
    "ingredient (imipenem) than by its substandard amount of cilastatin.",
    "PLoS One 14(2):e0211096. doi:10.1371/journal.pone.0211096.",
    "PMID: 30726248. PMCID: PMC6364906.",
    sep = " "
  )
  vignette <- "Agudelo_2019_imipenem_mouse"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "imipenem",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "imipenem",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "imipenem",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (Udea:ICR(CD-1), neutropenic, thigh-infected)",
    n_subjects = 27L,
    n_studies = 1L,
    n_concentrations = 81L,
    age_range = "6 weeks",
    weight_range = "23-27 g",
    sex_female_pct = 100,
    disease_state = paste(
      "Neutropenic (cyclophosphamide 150 mg/kg day -4 and 100 mg/kg day -1)",
      "female MPF mice infected in the thighs with Pseudomonas aeruginosa",
      "GRP-0019 (single-dose PK started 2 h post-infection)."
    ),
    dose_range = paste(
      "Single subcutaneous injection (0.2 mL) of 10, 20, or 40 mg/kg imipenem",
      "(generic Inem, measured 1:0.7 imipenem:cilastatin; 9 mice per dose",
      "level). A fourth dose level of 80 mg/kg (solubility limit 10 mg/mL)",
      "showed greater precipitation (peak one-third lower than innovator) and",
      "was excluded from the population PK analysis."
    ),
    regions = "Colombia (University of Antioquia)",
    notes = paste(
      "Agudelo 2019 Methods ('Single-dose serum pharmacokinetics in",
      "neutropenic mice infected in the thighs with P. aeruginosa GRP-0019')",
      "and S3 Table. Three subgroups of 3 mice per dose level (9 mice/dose,",
      "27 mice total per product) were each bled 3 times by retro-orbital",
      "puncture at 5/45/90, 15/60/105, or 30/75/120 min post-dose (81 serum",
      "samples per product). Active imipenem in serum was quantified in",
      "duplicate by microbiological assay (Kocuria rhizophila ATCC 9341).",
      "Fitted with Pmetrics NPAG (24 support points for generic). Doses are",
      "supplied in absolute mg (e.g., 0.25, 0.50, 1.00 mg for a 25 g mouse)",
      "because V is reported in absolute L (0.01 L), not L/kg."
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Structural PK -- Agudelo 2019 S3 Table, Generic (Inem; 24 NPAG support
    # points). Published NPAG medians are used as the typical values (the
    # medians of the log-normal marginals); published means and SDs are
    # recorded in each trailing comment.
    # ------------------------------------------------------------------------
    lka  <- log(8.86); label("Subcutaneous absorption rate constant Ka (1/h)")                     # S3 Table Generic: Ka median 8.86, mean 7.67, SD 2.53 h-1
    lkel <- log(4.82); label("Elimination rate constant from the central compartment Ke (1/h)")    # S3 Table Generic: Ke median 4.82, mean 4.81, SD 2.31 h-1
    lvc  <- log(0.01); label("Central volume of distribution V; absolute, not per kg (L)")         # S3 Table Generic: V median 0.01, mean 0.01, SD 0.004 L
    lk12 <- log(12.5); label("Central-to-peripheral transfer rate constant KCP (1/h)")             # S3 Table Generic: KCP median 12.5, mean 10.1, SD 7.20 h-1
    lk21 <- log(4.03); label("Peripheral-to-central transfer rate constant KPC (1/h)")             # S3 Table Generic: KPC median 4.03, mean 5.01, SD 3.48 h-1

    # ------------------------------------------------------------------------
    # Inter-individual variability -- Pmetrics NPAG estimates a discrete
    # non-parametric joint distribution (24 support points) summarised by
    # mean and SD in S3 Table. Approximated by independent log-normal
    # marginals via omega^2 = log((SD / Mean)^2 + 1). Parameter correlations
    # are not reported.
    # ------------------------------------------------------------------------
    etalka  ~ 0.103283 # S3 Table Generic Ka: SD 2.53 / mean 7.67 = 33.0% CV; log((2.53/7.67)^2 + 1)
    etalkel ~ 0.207534 # S3 Table Generic Ke: SD 2.31 / mean 4.81 = 48.0% CV; log((2.31/4.81)^2 + 1)
    etalvc  ~ 0.148420 # S3 Table Generic V: SD 0.004 / mean 0.01 = 40.0% CV; log((0.004/0.01)^2 + 1)
    etalk12 ~ 0.410907 # S3 Table Generic KCP: SD 7.20 / mean 10.1 = 71.3% CV; log((7.20/10.1)^2 + 1)
    etalk21 ~ 0.393719 # S3 Table Generic KPC: SD 3.48 / mean 5.01 = 69.5% CV; log((3.48/5.01)^2 + 1)

    # ------------------------------------------------------------------------
    # Residual unexplained variability -- neither the Pmetrics assay-error
    # polynomial (C0-C3) nor gamma/lambda is reported in Agudelo 2019.
    # Carried as fixed(0) rather than assumed.
    # ------------------------------------------------------------------------
    propSd <- fixed(0); label("Proportional residual SD; not reported (fraction)") # not reported in Agudelo 2019
  })

  model({
    # 1. Individual PK parameters (Agudelo 2019 Methods & S3 Table)
    ka  <- exp(lka + etalka)
    kel <- exp(lkel + etalkel)
    vc  <- exp(lvc + etalvc)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)

    # 2. Two-compartment ODE system with first-order SC absorption
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 3. Observation (active serum imipenem concentration, mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
