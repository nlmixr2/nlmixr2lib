Agudelo_2019_imipenem_innovator_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female Udea:ICR(CD-1), thigh-infected",
    "with Pseudomonas aeruginosa GRP-0019). Two-compartment subcutaneous",
    "population PK model for the innovator product of imipenem-cilastatin",
    "(Tienam, Merck) in neutropenic infected mice, fitted non-parametrically",
    "with the NPAG algorithm in Pmetrics across single subcutaneous doses of",
    "10, 20, and 40 mg/kg (Agudelo 2019, S3 Table; 17 support points).",
    "Parameterised in micro-constants (Ke, KCP, KPC, Ka) and an absolute",
    "central volume V (not weight-normalised; experimental mice weighed",
    "23-27 g). Typical values are the published NPAG medians; the discrete",
    "joint support-point distribution is approximated by independent",
    "log-normal marginals whose variances match the published CV = SD/Mean",
    "via omega^2 = log((SD/Mean)^2 + 1). Residual error is not reported and",
    "is carried as fixed(0). Serum concentrations of active imipenem were",
    "measured by microbiological bioassay. Companion model for the generic",
    "product (Inem) fitted in a separate NPAG run is",
    "Agudelo_2019_imipenem_generic_mouse.",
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
      "(innovator Tienam, 1:1 imipenem:cilastatin; 9 mice per dose level).",
      "A fourth dose level of 80 mg/kg (solubility limit 10 mg/mL) showed",
      "precipitation and was excluded from the population PK analysis."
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
      "Fitted with Pmetrics NPAG (17 support points for innovator). Doses are",
      "supplied in absolute mg (e.g., 0.25, 0.50, 1.00 mg for a 25 g mouse)",
      "because V is reported in absolute L (0.01 L), not L/kg."
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Structural PK -- Agudelo 2019 S3 Table, Innovator (Tienam; 17 NPAG
    # support points). Published NPAG medians are used as the typical values
    # (the medians of the log-normal marginals); published means and SDs are
    # recorded in each trailing comment.
    # ------------------------------------------------------------------------
    lka  <- log(9.31); label("Subcutaneous absorption rate constant Ka (1/h)")                     # S3 Table Innovator: Ka median 9.31, mean 9.85, SD 4.29 h-1
    lkel <- log(4.47); label("Elimination rate constant from the central compartment Ke (1/h)")    # S3 Table Innovator: Ke median 4.47, mean 5.09, SD 2.13 h-1
    lvc  <- log(0.01); label("Central volume of distribution V; absolute, not per kg (L)")         # S3 Table Innovator: V median 0.01, mean 0.01, SD 0.005 L
    lk12 <- log(20.6); label("Central-to-peripheral transfer rate constant KCP (1/h)")             # S3 Table Innovator: KCP median 20.6, mean 21.6, SD 12.2 h-1
    lk21 <- log(7.92); label("Peripheral-to-central transfer rate constant KPC (1/h)")             # S3 Table Innovator: KPC median 7.92, mean 13.5, SD 13.8 h-1

    # ------------------------------------------------------------------------
    # Inter-individual variability -- Pmetrics NPAG estimates a discrete
    # non-parametric joint distribution (17 support points) summarised by
    # mean and SD in S3 Table. Approximated by independent log-normal
    # marginals via omega^2 = log((SD / Mean)^2 + 1). Parameter correlations
    # are not reported.
    # ------------------------------------------------------------------------
    etalka  ~ 0.173692 # S3 Table Innovator Ka: SD 4.29 / mean 9.85 = 43.6% CV; log((4.29/9.85)^2 + 1)
    etalkel ~ 0.161366 # S3 Table Innovator Ke: SD 2.13 / mean 5.09 = 41.8% CV; log((2.13/5.09)^2 + 1)
    etalvc  ~ 0.223144 # S3 Table Innovator V: SD 0.005 / mean 0.01 = 50.0% CV; log((0.005/0.01)^2 + 1)
    etalk12 ~ 0.276886 # S3 Table Innovator KCP: SD 12.2 / mean 21.6 = 56.5% CV; log((12.2/21.6)^2 + 1)
    etalk21 ~ 0.715368 # S3 Table Innovator KPC: SD 13.8 / mean 13.5 = 102.2% CV; log((13.8/13.5)^2 + 1)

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
