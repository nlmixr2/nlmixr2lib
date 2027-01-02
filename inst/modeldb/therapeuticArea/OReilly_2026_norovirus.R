OReilly_2026_norovirus <- function() {
  description <- paste(
    "Multi-variant antibody-kinetics (serosolver) model of the serum log2",
    "IC50 blockade titre against norovirus GII.4 variants (Farmington Hills",
    "2002, Den Haag 2006, New Orleans 2009, Sydney 2012) in English children,",
    "fitted to cross-sectional serology (2007-2012). Each infection adds a",
    "permanent long-term boost and a transient short-term boost that wanes",
    "exponentially on the log2 scale; both boosts decline with antigenic",
    "distance between the infecting and the measured variant, and successive",
    "boosts are suppressed by immune imprinting. Encoded with two",
    "paper-specific states per measured variant: antibody_long (permanent,",
    "d/dt = 0) and antibody_short (d/dt = -kwane_short * antibody_short). Each infection",
    "is a unit bolus into both states, scaled by bioavailability to",
    "s(k) * boost_long * exp(-slope_crossreactivity_long * d) and",
    "s(k) * boost_short * exp(-slope_crossreactivity_short * d) respectively, where d is the",
    "antigenic distance to the measured variant and",
    "s(k) = max(0, 1 - slope_imprint * N_prior). The observed titre is antibody_long +",
    "antibody_short. Primary model: exponential waning, Debbink antigenic map",
    "(Table 1). No IIV (serosolver fixes one parameter set for the whole",
    "population)."
  )
  reference <- paste(
    "O'Reilly KM, Sandmann FG, Ramsay M, Bernstein DI, Lindesmith LC,",
    "Baric RS, Baker S, Flasche S, Breuer J, Harris JP. Estimation of annual",
    "exposures and antibody kinetics against norovirus GII.4 variants from",
    "English serology data, 2007-2012. PLoS Pathog. 2026;22(1):e1014059.",
    "doi:10.1371/journal.ppat.1014059.",
    "Model and data deposited at",
    "https://github.com/kath-o-reilly/serosolver-norovirus-eng-serology-v2.",
    sep = " "
  )
  vignette <- "OReilly_2026_norovirus"
  units <- list(
    time = "year",
    dosing = "event (unit infection bolus)",
    concentration = "log2 IC50 blockade titre"
  )

  # Each infection is delivered to both antibody states at the same time.
  dosing <- c("antibody_long", "antibody_short")

  # antibody_long holds the permanent long-term antibody boost (does not wane);
  # antibody_short holds the transient short-term boost that wanes exponentially.
  # Both are measured-variant-specific: the antigenic distance to the
  # measured variant scales the boost that each infection deposits.
  paper_specific_compartments <- c("antibody_long", "antibody_short")

  paper_specific_parameters <- c("boost_long", "boost_short", "kwane_short")

  compartmentData <- list(
    antibody_long = list(
      analyte = "long-term (permanent) antibody boost against the measured GII.4 variant",
      units = "log2 IC50 blockade titre",
      specimen = "serum",
      verified = TRUE
    ),
    antibody_short = list(
      analyte = "short-term (transient, exponentially waning) antibody boost against the measured GII.4 variant",
      units = "log2 IC50 blockade titre",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    ANTIGENIC_DISTANCE = list(
      description = paste(
        "Euclidean antigenic distance on the antigenic-cartography map between",
        "the infecting variant (the variant of this infection record) and the",
        "measured variant whose titre is being predicted. 0 = homotypic",
        "(infecting variant is the measured variant); larger values are more",
        "antigenically distant. Time-varying: set per infection record from the",
        "map. Primary model uses the Debbink map (Fig 3A)."
      ),
      units = "antigenic units",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Single-paper column; not a canonical register entry. The symbol",
        "delta_{k,j} in Eq for A_{i,j,t}; drives the cross-reactivity gradients",
        "exp(-slope_crossreactivity_long * d) and exp(-slope_crossreactivity_short * d). Distances are ACMacs",
        "multidimensional-scaling output from the Debbink (main) or Kendra",
        "(sensitivity) challenge data; see O'Reilly 2026 Materials and methods",
        "'Antigenic cartography'."
      ),
      source_name = "delta_{k,j} (antigenic distance)"
    ),
    N_PRIOR_INFECTIONS = list(
      description = paste(
        "Number of prior GII.4 infections experienced before the current",
        "infection record, i.e. N_k - 1 where N_k is the rank of this infection",
        "in the individual's infection history (0 at the first infection, 1 at",
        "the second, ...). Time-varying: increments with each infection record.",
        "Drives immune imprinting s(k) = max(0, 1 - slope_imprint * N_PRIOR_INFECTIONS)."
      ),
      units = "(count)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Single-paper column; not a canonical register entry. Spelled-out",
        "sibling of the registered count covariate N_PRIOR_LINES. The paper's",
        "(N_k - 1) in the immune-suppression term s(k) = max(0, 1 - slope_imprint",
        "(N_k - 1)); see O'Reilly 2026 Antibody kinetics model."
      ),
      source_name = "N_k - 1 (antigenic seniority index)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 656L,
    n_studies = 1L,
    age_range = "8 months to 7 years at sampling (born 2001-2011)",
    weight_range = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = paste(
      "Children sampled opportunistically from residual sera submitted for",
      "routine microbiological testing (Public Health England Seroepidemiology",
      "Unit); IC50 blockade titres measured against GII.4 variants FH-2002,",
      "DH-2006, NO-2009 and SY-2012."
    ),
    dose_range = "not applicable (natural infection, no drug)",
    regions = "England",
    notes = paste(
      "Cross-sectional serology, one sample per child, collected across the",
      "2007-2012 norovirus seasons. Antibody-kinetics parameters are shared",
      "across the whole population (no random effects), so the model has no",
      "IIV. Infection histories are latent and inferred by serosolver; they",
      "are supplied to this model as dosing events. O'Reilly 2026 Description",
      "of data and Table 1 (Debbink map, exponential waning)."
    )
  )

  ini({
    # Posterior means (95% CrI), Table 1, Debbink antigenic map, exponential
    # waning on the log2 scale (the paper's primary model). serosolver shares
    # one parameter set across all individuals, so there is no IIV; the values
    # are exposed as typical values without fixed() so downstream users can
    # recalibrate (same convention as the QSP models). The observation error
    # is the only stochastic term.
    boost_long <- 1.48
    label("Long-term (permanent) homotypic antibody boost per infection, on the log2 IC50 blockade scale (unitless)") # Table 1 'mu_long' = 1.48 (1.27, 1.72)
    boost_short <- 4.60
    label("Short-term (transient) homotypic antibody boost per infection, on the log2 IC50 blockade scale (unitless)") # Table 1 'mu_short' = 4.60 (4.30, 4.90)
    slope_crossreactivity_long <- 1.81
    label("Long-term cross-reactivity gradient; boost scales as exp(-slope_crossreactivity_long * antigenic distance) (unitless)") # Table 1 'sigma_long' = 1.81 (1.19, 2.56)
    slope_crossreactivity_short <- 0.0163
    label("Short-term cross-reactivity gradient; boost scales as exp(-slope_crossreactivity_short * antigenic distance) (unitless)") # Table 1 'sigma_short' = 0.0163 (0.00445, 0.0281)
    slope_imprint <- 0.0630
    label("Immune imprinting: proportional decrease in boost per successive infection (fraction)") # Table 1 'tau' = 0.0630 (0.0125, 0.122)
    kwane_short <- 0.500
    label("Acute (short-term) waning rate of the transient boost, exponential on the log2 scale (1/year)") # Table 1 'omega' = 0.500 (0.439, 0.562)

    addSd <- 1.12
    label("Standard deviation of the Gaussian observation error on the log2 IC50 scale (unitless)") # Table 1 'epsilon' = 1.12 (1.07, 1.17)
  })

  model({
    # Immune imprinting / antigenic seniority: each successive infection's
    # overall boost is suppressed by slope_imprint per prior infection (Eq s(k)).
    s_k <- max(0, 1 - slope_imprint * N_PRIOR_INFECTIONS)

    # Cross-reactivity gradients: boosting declines with antigenic distance to
    # the measured variant, exponentially on the log2 scale (exponential model,
    # Eqs d_l and d_s).
    d_long <- exp(-slope_crossreactivity_long * ANTIGENIC_DISTANCE)
    d_short <- exp(-slope_crossreactivity_short * ANTIGENIC_DISTANCE)

    # Long-term boost is permanent; short-term boost wanes exponentially with
    # time since infection (Eq w(k,t) = exp(-omega (t - k))).
    d/dt(antibody_long) <- 0
    d/dt(antibody_short) <- -kwane_short * antibody_short

    # Each infection (unit bolus) deposits its scaled long- and short-term
    # boost. Bioavailability carries s(k), the homotypic boost magnitude, and
    # the antigenic cross-reactivity factor.
    f(antibody_long) <- s_k * boost_long * d_long
    f(antibody_short) <- s_k * boost_short * d_short

    # Predicted antibody landscape A_{i,j,t} against the measured variant.
    nab_activity <- antibody_long + antibody_short
    nab_activity ~ add(addSd)
  })
}
