Liu_2016_histamine <- function() {
  description <- paste(
    "Population PK/PD linked-effect model of the local histamine response",
    "measured by histamine iontophoresis with laser Doppler (HILD) in",
    "children and adolescents with asthma (Liu 2016). A one-compartment local",
    "PK model (first-order absorption with a lag time, first-order loss) feeds",
    "a direct-response fractional Emax model: E = E0 * (1 + Emax * Cc /",
    "(EC50 + Cc)), where Cc is the local histamine concentration and the",
    "response E is laser-Doppler blood flow in flux units. The printed plasma",
    "compartment A2 is a downstream sink that does not influence the observed",
    "local response and is not part of this fit; the companion plasma-PK",
    "validation model is modellib('Liu_2016_histamine_plasma'). Age shifts the",
    "absorption lag and race shifts EC50.",
    sep = " "
  )
  reference <- paste(
    "Liu T, Gobburu JVS, Becker ML, Pearce RE, Leeder JS, Ganguly S, Abdel-Rahman SM.",
    "Population pharmacokinetic/pharmacodynamic modeling of histamine response",
    "measured by histamine iontophoresis laser Doppler.",
    "J Pharmacokinet Pharmacodyn. 2016;43(5):469-479.",
    "doi:10.1007/s10928-016-9478-9.",
    sep = " "
  )
  vignette <- "Liu_2016_histamine"
  units <- list(time = "min", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on the absorption lag time Tlag, normalised to the",
        "cohort central age. Liu 2016 Methods normalise continuous covariates",
        "to their dataset median; the median age is not reported, so the mean",
        "age of 12.2 years (Table 1) is used as the normalising value (see the",
        "vignette Assumptions and deviations)."
      ),
      source_name = "AGE"
    ),
    RACE_BLACK = list(
      description = "African American race indicator (1 = African American, 0 = otherwise)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 = Caucasian or more than one race (pooled reference)",
      notes = paste(
        "Linear effect on EC50. Liu 2016 Table 2 pools Caucasian and 'more",
        "than one race' as the reference (effect 0); African American and",
        "Asian each carry their own additive fractional shift. Paired with",
        "RACE_ASIAN so both = 0 selects the pooled Caucasian / multiracial",
        "reference."
      ),
      source_name = "Race = African American"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (1 = Asian, 0 = otherwise)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 = Caucasian or more than one race (pooled reference)",
      notes = paste(
        "Linear effect on EC50 (Liu 2016 Table 2). Paired with RACE_BLACK so",
        "both = 0 selects the pooled Caucasian / multiracial reference."
      ),
      source_name = "Race = Asian"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "histamine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "histamine", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 156L,
    n_studies = 1L,
    age_range = "7-18.9 years",
    age_median = "12.2 years (mean; median not reported)",
    weight_range = "18.6-130.9 kg",
    weight_median = "52.3 kg (mean)",
    sex_female_pct = 43.6,
    race_ethnicity = c(Caucasian = 53.2, `African American` = 36.5, Asian = 1.9, `More than one race` = 8.3),
    disease_state = "Children and adolescents with a diagnosis of asthma",
    dose_range = paste(
      "Fixed iontophoretic dose of histamine (the absolute milligram amount is",
      "specified in the HILD method reference, not in this paper); the vignette",
      "uses an illustrative dose."
    ),
    regions = "USA (Kansas City, MO)",
    notes = paste(
      "169 participants underwent HILD; 13 excluded for data quality, leaving",
      "156 subjects and 2494 reduced observations (Results; Table 1). Blood",
      "flow (flux units) measured continuously after histamine administration",
      "until return to baseline or up to 2 h. NONMEM 7.3 FOCEI."
    )
  )

  ini({
    # Final-model estimates, Liu 2016 Table 2 (final-model column).
    lka <- log(0.094)
    label("Absorption rate constant ka (1/min)") # Table 2: ka final 0.094 (95% CI 0.084-0.104)
    ltlag <- log(2.72)
    label("Absorption lag time Tlag (min)") # Table 2: Tlag final 2.72 (95% CI 2.67-2.77)
    lcl <- log(0.0006)
    label("Apparent partitioning clearance CLpar/F out of the local compartment (L/min)") # Table 2: CLpar/F final 0.0006 (95% CI 0.0005-0.0007)
    lvc <- fixed(log(0.006))
    label("Apparent local volume of distribution V1/F (L)") # Table 2: V1/F fixed 0.006 (fixed to a 'wheal-and-flare' flare volume for identifiability, Discussion)
    lrbase <- log(13.1)
    label("Baseline response E0; laser-Doppler flux units (unitless)") # Table 2: E0 final 13.1 (95% CI 10.4-15.8)
    lemax <- log(13.4)
    label("Maximum fractional effect Emax (unitless)") # Table 2: Emax final 13.4 (95% CI 10.1-16.7)
    lec50 <- log(31.3)
    label("Local histamine concentration at half-maximal effect EC50 (mg/L)") # Table 2: EC50 final 31.3 (95% CI 25.2-37.4)

    cov_age_tlag <- 0.148
    label("Power exponent of (AGE / 12.2 years) on Tlag (unitless)") # Table 2: beta1 (Age-Tlag) 0.148 (95% CI 0.087-0.209)
    cov_race_black_ec50 <- 0.79
    label("Linear fractional effect of African American race on EC50 (unitless)") # Table 2: beta2 (Race-EC50), African American 0.79 (95% CI 0.13-1.44)
    cov_race_asian_ec50 <- 1.01
    label("Linear fractional effect of Asian race on EC50 (unitless)") # Table 2: beta2 (Race-EC50), Asian 1.01 (95% CI 0.08-1.92)

    # Exponential BSV retained for CLpar, E0 and Emax (Results); values are
    # variances of the log-normal etas (final-model column).
    etalcl ~ 0.42 # Table 2: 'omega2 - CLpar/F' final 0.42 (RSE 14.3%)
    etalrbase ~ 0.09 # Table 2: 'omega2 - E0' final 0.09 (RSE 26.1%)
    etalemax ~ 0.07 # Table 2: 'omega2 - Emax' final 0.07 (RSE 33.6%)

    # Additive residual error on the flux-unit response; sigma2 = 277 is a
    # variance, so the SD is sqrt(277) = 16.64 flux units.
    addSd <- sqrt(277)
    label("Additive residual error on the HILD response; laser-Doppler flux units (unitless)") # Table 2: 'sigma2 (additive)' final 277 (RSE 12.0%); SD = sqrt(277)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    rbase <- exp(lrbase + etalrbase)
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50)
    kel <- cl / vc

    # Power age effect on the lag, linear race effect on EC50 (Liu 2016
    # Methods covariate equations; final covariate model Table 2).
    tlag <- exp(ltlag) * (AGE / 12.2)^cov_age_tlag
    ec50cov <- ec50 * (1 + cov_race_black_ec50 * RACE_BLACK + cov_race_asian_ec50 * RACE_ASIAN)

    alag(depot) <- tlag
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    # Direct-response fractional Emax (gamma fixed to 1): the local blood-flow
    # response rises from the baseline E0 toward E0 * (1 + Emax) as the local
    # histamine concentration climbs above EC50.
    flux <- rbase * (1 + emax * Cc / (ec50cov + Cc))
    flux ~ add(addSd)
  })
}
