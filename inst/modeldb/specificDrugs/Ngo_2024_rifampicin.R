Ngo_2024_rifampicin <- function() {
  description <- paste(
    "One-compartment population PK model for oral rifampicin (600 mg flat",
    "once-daily dose) in adolescents and adults with drug-susceptible",
    "pulmonary tuberculosis in the control arm of the phase 3 trial Study",
    "31/ACTG A5349 (Ngo 2024), sampled in weeks 2-8 of treatment.",
    "Absorption through four transit compartments into an absorption",
    "compartment with ka equal to the transit rate (ktr = 5 / MTT), linear",
    "elimination, fixed allometric scaling of CL/F (exponent 0.75) and V/F",
    "(exponent 1) on body weight centred at 70 kg, lower CL/F in Asian",
    "participants and lower CL/F and V/F in women, a full 3 x 3",
    "between-subject variability block on CL/F, V/F and MTT, and additive",
    "error on log concentrations.",
    sep = " "
  )
  reference <- paste(
    "Ngo HX, Xu AY, Velasquez GE, Zhang N, Chang VK, Kurbatova EV,",
    "Whitworth WC, Sizemore E, Bryant K, Carr W, Weiner M, Dooley KE,",
    "Engle M, Dorman SE, Nahid P, Swindells S, Chaisson RE, Nsubuga P,",
    "Lourens M, Dawson R, Savic RM. Pharmacokinetic-Pharmacodynamic",
    "Evidence From a Phase 3 Trial to Support Flat-Dosing of Rifampicin for",
    "Tuberculosis. Clin Infect Dis. 2024;78(6):1680-1689.",
    "doi:10.1093/cid/ciae119.",
    sep = " "
  )
  vignette <- "Ngo_2024_rifampicin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifampicin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Standard (fixed-exponent) allometric scaling of CL/F (0.75) and V/F",
        "(1), normalised to 70 kg (Table 2 footnote a). Trial range 40-122 kg,",
        "median 53 kg (Table 1).",
        sep = " "
      ),
      source_name = "WT"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Table 2 'Female relative to male': -22.9% on CL/F and -20.7% on V/F.",
        "Male is the reference.",
        sep = " "
      ),
      source_name = "SEX"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator, 1 = Asian, 0 = other",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Table 2 'Asian relative to Black/mixed race': -10.1% on CL/F. The",
        "paper does not say how the 2% White participants were classified;",
        "they are taken as RACE_ASIAN = 0 (reference group) here.",
        sep = " "
      ),
      source_name = "RACE"
    )
  )

  # Screened in the stepwise covariate search (Methods, 'Model-Building
  # Procedures') and not retained in the final model (Table 2).
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in the stepwise covariate search (Methods); not retained."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened in the stepwise covariate search (Methods); not retained."
    ),
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Evaluated as an allometric size descriptor (Methods, after Svensson",
        "et al.); standard allometric scaling on body weight was selected",
        "(Results).",
        sep = " "
      )
    ),
    SMEAR_GRADE = list(
      description = "WHO sputum smear grade",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened in the stepwise covariate search (Methods); not retained."
    ),
    KARNOFSKY = list(
      description = "Karnofsky performance score",
      units = "(score)",
      type = "continuous",
      notes = "Screened in the stepwise covariate search (Methods); not retained."
    ),
    LUNG_CAVITY = list(
      description = "Cavitation on chest radiograph",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the stepwise covariate search (Methods); not retained."
    ),
    CXR_EXTENT = list(
      description = "Extent of disease on chest radiograph",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened in the stepwise covariate search (Methods); not retained."
    ),
    HIV_POS = list(
      description = "Living with HIV",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the stepwise covariate search (Methods); not retained."
    ),
    DIS_DIAB = list(
      description = "Living with diabetes",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the stepwise covariate search (Methods); not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 722L,
    n_studies = 1L,
    n_observations = 2108L,
    age_range = "13-77 years; median 31 (Table 1, full cohort)",
    weight_range = "40-122 kg; median 53 (Table 1, full cohort)",
    sex_female_pct = 29,
    race_ethnicity = "Black 71%, mixed/multiracial 15%, Asian 12%, White 2% (Table 1)",
    disease_state = paste(
      "Drug-susceptible pulmonary tuberculosis; 7% living with HIV, 4% with",
      "diabetes. Control arm of the phase 3 Study 31/ACTG A5349 trial",
      "(NCT02410772), sampled in weeks 2-8 of treatment, after rifampicin",
      "auto-induction has largely developed.",
      sep = " "
    ),
    dose_range = paste(
      "Rifampicin 600 mg once daily as a flat dose, without food, with",
      "isoniazid, pyrazinamide and ethambutol for 2 months, then with",
      "isoniazid for 4 months.",
      sep = " "
    ),
    regions = "13 countries, 34 sites; 74% of participants at sub-Saharan African sites",
    notes = paste(
      "Sparse sampling at about 0.5, 5.5 and 15.5 h post-dose; 480 of 2108",
      "samples (23%) below the 0.1 mg/L LLOQ, handled with the M3 method.",
      "The model was developed on a two-thirds analysis cohort (n = 490) and",
      "checked on a one-third validation cohort (n = 232); Table 2 reports",
      "the final estimates. NONMEM 7.5.1, SAEM followed by importance",
      "sampling.",
      sep = " "
    )
  )

  ini({
    # Table 2 typical values refer to a 70-kg man who is not Asian. The
    # Results text calls them the values of 'a typical participant with a
    # 53-kg body weight', but the Table 2 footnote normalises the allometry
    # to 70 kg and only the 70-kg reading reproduces the published median
    # exposures by sex and by weight band (see the vignette).
    lcl <- log(19.6) ; label("Apparent clearance CL/F, 70-kg non-Asian man (L/h)") # Table 2 row 'CL/F, L/h' = 19.6 (RSE 2.01%)
    lvc <- log(49.3) ; label("Apparent volume of distribution V/F, 70-kg man (L)") # Table 2 row 'V/F, L' = 49.3 (RSE 2.62%)
    lmtt <- log(2.06) ; label("Mean absorption transit time MTT (h)") # Table 2 row 'MTT, h' = 2.06 (RSE 2.36%)

    # Fixed allometric exponents: 'CL-WT cov = (WT/70)^0.75; V-WT cov =
    # (WT/70)^1' (Table 2 footnote a; 'standard allometric scaling', Results).
    cov_wt_cl <- fixed(0.75) ; label("Allometric exponent of body weight on CL/F (unitless)") # Table 2 footnote a
    cov_wt_vc <- fixed(1) ; label("Allometric exponent of body weight on V/F (unitless)") # Table 2 footnote a

    # Covariate effects as fractional changes from the reference group.
    cov_race_asian_cl <- -0.101 ; label("Fractional change in CL/F, Asian vs Black/mixed race (unitless)") # Table 2 row 'Asian relative to Black/mixed race' = -10.1% (RSE 21.9%)
    cov_sexf_cl <- -0.229 ; label("Fractional change in CL/F, female vs male (unitless)") # Table 2 row 'Female relative to male' (CL/F) = -22.9% (RSE 15.5%)
    cov_sexf_vc <- -0.207 ; label("Fractional change in V/F, female vs male (unitless)") # Table 2 row 'Female relative to male' (V/F) = -20.7% (RSE 17.2%)

    # Between-subject variability. Table 2 reports IIV as CV%, converted with
    # omega^2 = log(1 + CV^2); the correlations (printed as %) give the
    # covariances as r * omega_i * omega_j.
    # CV: CL/F 44.8%, V/F 32.1%, MTT 57.4% (Table 2 'Interindividual variability').
    # r: CL/F-V/F 0.505, CL/F-MTT 0.769, V/F-MTT 0.575 (Table 2 'Correlation').
    etalcl + etalvc + etalmtt ~ c(
      0.18291,
      0.067636, 0.098071,
      0.17551, 0.096094, 0.28478
    )

    # Residual error: Table 2 'eps_prop in log scale' = 0.256 (RSE 18.7%), an
    # additive error on log-transformed concentrations, i.e. lnorm() here. The
    # value is read as the standard deviation (see the vignette).
    expSd <- 0.256 ; label("Additive residual error on log concentration; SD (unitless)") # Table 2 row 'eps_prop in log scale' = 0.256 (RSE 18.7%)
  })
  model({
    # Allometric size scaling centred at 70 kg (Table 2 footnote a) with
    # fractional covariate shifts for sex and Asian race.
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (1 + cov_race_asian_cl * RACE_ASIAN) * (1 + cov_sexf_cl * SEXF)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc * (1 + cov_sexf_vc * SEXF)
    mtt <- exp(lmtt + etalmtt)

    # Supplementary Figure S1: dose -> 4 transit compartments -> absorption
    # compartment -> central, with every transfer at ktr = (n + 1) / MTT and
    # ka = ktr. The five equal-rate first-order steps are encoded as
    # depot -> transit1..transit4 -> central (the order of identical steps
    # does not change the input to central), so doses go into depot.
    ktr <- 5 / mtt
    ka <- ktr
    kel <- cl / vc

    d / dt(depot) <- -ktr * depot
    d / dt(transit1) <- ktr * depot - ktr * transit1
    d / dt(transit2) <- ktr * transit1 - ktr * transit2
    d / dt(transit3) <- ktr * transit2 - ktr * transit3
    d / dt(transit4) <- ktr * transit3 - ktr * transit4
    d / dt(central) <- ka * transit4 - kel * central

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
