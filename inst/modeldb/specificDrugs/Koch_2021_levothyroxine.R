Koch_2021_levothyroxine <- function() {
  description <- paste(
    "One-compartment population PK model for oral levothyroxine (LT4) and",
    "endogenous thyroxine (T4) production predicting normalized free thyroxine",
    "(FT4) concentrations in newborns and infants with primary congenital",
    "hypothyroidism (Koch 2021). Includes first-order absorption, fixed",
    "bioavailability and first-order elimination, zero-order endogenous T4",
    "synthesis initialized at untreated equilibrium, and power-law scaling of",
    "central volume on time-varying body weight."
  )
  reference <- paste(
    "Koch G, Steffens B, Leroux S, Gotta V, Schropp J, Gaechter P, Bachmann F,",
    "Welzel T, Janner M, L'Allemand D, Konrad D, Szinnai G, Pfister M.",
    "Modeling of levothyroxine in newborns and infants with congenital",
    "hypothyroidism: challenges and opportunities of a rare disease",
    "multi-center study. J Pharmacokinet Pharmacodyn. 2021;48(5):711-723.",
    "doi:10.1007/s10928-021-09765-w",
    sep = " "
  )
  vignette <- "Koch_2021_levothyroxine"
  units <- list(time = "day", dosing = "ug", concentration = "pmol/L")

  compartmentData <- list(
    depot   = list(analyte = "levothyroxine", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "thyroxine",     units = "nmol", specimen = "plasma",              verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Time-varying body weight W(t) (474 measurements across 61 infants;",
        "daily values imputed by non-linear interpolation in the source study;",
        "median 3.3 kg at treatment start and 11.3 kg at last follow-up, Table 1).",
        "Scales central volume via V(W) = fV * (WT / 8.5)^beta_W (Eq. 7).",
        "The paper defines W_Ref as the median body weight of the underlying",
        "population without printing the numerical value; 8.5 kg is back-solved",
        "by the maintainers as the geometric mean of the untreated baseline",
        "anchor (10.26 kg) and steady-state follow-up anchor (7.07 kg)."
      ),
      source_name        = "W"
    )
  )

  covariatesDataExcluded <- list(
    PNA = list(
      description        = "Postnatal age (chronological time since birth)",
      units              = "months",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Screened as PNA at treatment start (days; median 7, IQR 6-9, range",
        "3-231, Table 1). Showed a weak effect on k_endo driven exclusively by",
        "4 patients with PNA > 50 days; excluded from the final model (Results)."
      )
    ),
    SEXF = list(
      description        = "Sex indicator (1 = female, 0 = male)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (male)",
      notes              = paste(
        "Screened as categorical sex (70% female, n = 61, Methods); showed no",
        "significant effect on any model parameter and was excluded from the",
        "final model (Results)."
      )
    ),
    GA = list(
      description        = "Gestational age at birth",
      units              = "weeks",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Summarized in Table 1 (median 40.5 weeks, IQR 38.0-41.3, range",
        "28.3-42.9; 13 values missing). Not tested as a covariate due to",
        "missingness and strong correlation with birth weight (Methods)."
      )
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 61L,
    n_studies      = 1L,
    age_range      = "PNA 3-231 days at start of LT4 treatment; last follow-up PNA 98-769 days (up to ~2 years)",
    age_median     = "PNA 7 days (IQR 6-9) at treatment start; 602 days (IQR 362-708) at last follow-up",
    ga_range       = "28.3-42.9 weeks (median 40.5, IQR 38.0-41.3; 13 missing)",
    weight_range   = "0.95-8.07 kg at treatment start; 4.3-15 kg at last follow-up",
    weight_median  = "3.3 kg (IQR 2.9-3.8) at treatment start; 11.3 kg (IQR 9.4-12.7) at last follow-up",
    sex_female_pct = 70,
    disease_state  = paste(
      "Primary (thyroidal) congenital hypothyroidism (18 severe FT4 < 5 pmol/L,",
      "17 moderate 5-10 pmol/L, 21 mild >= 10 pmol/L, 5 missing baseline FT4)"
    ),
    dose_range     = paste(
      "Oral LT4 10-50 ug/day at treatment start (median 25, IQR 25-37.5;",
      "median 8.8 ug/kg/day); 15-75 ug/day at last follow-up (median 50,",
      "IQR 37.5-50; median 3.8 ug/kg/day)"
    ),
    regions        = "Switzerland (4 pediatric centers: Basel, Bern, Zurich, St. Gallen; 1990-2018)",
    n_observations = "505 normalized FT4 measurements (mean 8 per patient, range 4-14), 510 TSH measurements, 474 body weight measurements",
    notes          = paste(
      "Table 1 summarizes demographics and laboratory values at treatment start",
      "and last follow-up; Table 3 summarizes normalized FT4 medians across time",
      "windows. Retrospective multi-center cohort (71 eligible, 61 with > 2 months",
      "treatment analyzed). Fitted in Monolix Suite 2020R1 to time-dependent",
      "scale/location-scale normalized FT4 data. Time-varying TSH feedback on",
      "endogenous T4 production (2- and 3-category groupings and 4 continuous",
      "functions) was tested and excluded due to lack of fit improvement."
    )
  )

  ini({
    # Structural PK and endogenous T4 production parameters (Table 4, Eqs. 4-7)
    lka     <- fixed(log(20));  label("Oral levothyroxine absorption rate constant (1/day)")            # Table 4: ka = 20 1/day (fix); Results p. 717 (peak FT4 at ~2 h)
    lkel    <- fixed(log(0.1)); label("First-order thyroxine elimination rate constant (1/day)")        # Table 4: kel = 0.1 1/day (fix); Results p. 717 (plasma T4 half-life ~7 days)
    lfdepot <- fixed(log(0.6)); label("Oral levothyroxine bioavailability (fraction)")                  # Results p. 717 (Eq. 4): F = 0.6 fixed; DrugBank range 40-80%
    lvc     <- log(4.96);       label("Central volume of distribution at 8.5 kg reference weight (L)")  # Table 4: fV = 4.96 L (RSE 3.7%); Eq. 7 V(W) = fV * (W / W_Ref)^betaW
    cov_wt_vc <- 0.753;           label("Power exponent of body weight on central volume (unitless)")     # Table 4: beta_W = 0.753 (RSE 6.6%); Eq. 7
    lksyn   <- log(3.66);       label("Endogenous zero-order thyroxine production rate (nmol/day)")     # Table 4: k_endo = 3.66 nmol/day (RSE 15.7%); Eq. 5

    # Inter-individual variability (Table 4 reports Monolix random-effect SDs omega;
    # nlmixr2 ini() uses variances omega^2). All three parameters were estimated with
    # log-normal distributions (Results p. 717).
    etalvc     ~ 0.249^2  # Table 4: omega_fV = 0.249 SD (RSE 11.9%); variance = 0.062001
    etacov_wt_vc ~ 0.404^2  # Table 4: omega_betaW = 0.404 SD (RSE 15.8%); variance = 0.163216
    etalksyn   ~ 1.12^2   # Table 4: omega_kendo = 1.12 SD (RSE 11.1%); variance = 1.2544

    # Residual error (Table 4)
    propSd <- 0.228; label("Proportional residual error SD on normalized FT4 (fraction)")  # Table 4: Prop. residual error = 0.228 (RSE 4.2%)
  })

  model({
    # Individual parameters (Eq. 7; log-normal IIV on fV, beta_W, and k_endo).
    # W_Ref = 8.5 kg is back-solved by the maintainers from Table 3 anchors
    # (not reported numerically in Koch 2021; see vignette Assumptions and deviations).
    ka      <- exp(lka)
    kel     <- exp(lkel)
    ksyn    <- exp(lksyn + etalksyn)
    beta_wt <- cov_wt_vc * exp(etacov_wt_vc)
    vc      <- exp(lvc + etalvc) * (WT / 8.5)^beta_wt

    # ODE system (Eqs. 4-5): depot (A_B) and central (A_C) hold T4 amounts in nmol.
    # Initial condition central(0) = ksyn / kel places the infant at untreated
    # endogenous equilibrium prior to LT4 initiation (Eq. 5).
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot + ksyn - kel * central
    central(0)    <-  ksyn / kel

    # Bioavailability (F = 0.6) multiplied by 1.29 nmol/ug dose conversion
    # (MW of thyroxine = 776.9 g/mol; Methods Part I, Eq. 4).
    f(depot) <- exp(lfdepot) * 1.29

    # Normalized free thyroxine (FT4) concentration in pmol/L (Eq. 6):
    # 0.03% of total T4 (nmol/L) * 1000 pmol/nmol = 0.3 * central / vc.
    Cc <- 0.3 * central / vc
    Cc ~ prop(propSd)
  })
}
