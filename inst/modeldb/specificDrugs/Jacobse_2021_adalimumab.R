Jacobse_2021_adalimumab <- function() {
  description <- paste(
    "One-compartment population PK model for adalimumab comparing hollow",
    "microneedle intradermal (i.d.) vs. subcutaneous (s.c.) administration",
    "in healthy adults, with route-specific absorption (sequential MTIME",
    "switch for i.d. and parallel lagged/unlagged depots for s.c.) and",
    "time-varying anti-adalimumab antibody titre, age, and weight effects on CL"
  )
  reference <- paste(
    "Jacobse J, ten Voorde W, Tandon A, Romeijn SG, Grievink HW, van der",
    "Maaden K, van Esdonk MJ, Moes DJAR, Loeff F, Bloem K, de Vries A,",
    "Rispens T, Wolbink G, de Kam M, Ziagkos D, Moerland M, Jiskoot W,",
    "Bouwstra J, Burggraaf J, Schrier L, Rissmann R, ten Cate R (2021).",
    "Comprehensive evaluation of microneedle-based intradermal adalimumab",
    "delivery vs. subcutaneous administration: results of a randomized",
    "controlled clinical trial. Br J Clin Pharmacol 87(8):3162-3176.",
    "doi:10.1111/bcp.14729"
  )
  vignette <- "Jacobse_2021_adalimumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  # Route-specific dosing compartments (Figure 3E):
  # - Subcutaneous (s.c.): pass two simultaneous bolus records each carrying
  #   the FULL nominal dose (e.g. 40 mg) into `depot` (s.c. depot 1, fraction
  #   frel = 0.322 with lag time tlag = 0.075 day) and `depot2` (s.c. depot 2,
  #   fraction 1 - frel = 0.678 with no lag time).
  # - Intradermal (i.d.): pass a single bolus record carrying the FULL nominal
  #   dose (e.g. 40 mg) into `depot3` (i.d. depot, relative bioavailability
  #   fdepot = 1.29 vs. s.c., sequential absorption switch at tkacut = 0.078 day).
  dosing <- c("depot", "depot2", "depot3")

  covariateData <- list(
    AGE = list(
      description        = "Age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Power relationship on CL centred around 23 years: (AGE / 23)^cov_age_cl (Table 3 footnote a).",
      source_name        = "age"
    ),
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Power relationship on CL centred around 70 kg: (WT / 70)^cov_wt_cl (Table 3 footnote b).",
      source_name        = "weight"
    ),
    ADA_TITER = list(
      description        = "Time-varying serum anti-adalimumab antibody titre",
      units              = "AU/mL",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Time-varying anti-adalimumab antibody level measured by radioimmunoassay",
        "(LOD = 12 AU/mL; Methods). Zero-encoding convention: 0 AU/mL for",
        "ADA-negative / below-LOD records so (1 + cov_ada_titer_cl_i * ADA_TITER) = 1",
        "(Methods 'Population PK modelling', Figure 3A-C)."
      ),
      source_name        = "TITRE"
    )
  )

  # Screened during forward inclusion (P < 0.01) / backward elimination
  # (P <= 0.001) per Methods 'Population PK modelling' but not retained in
  # the final model (Table 3).
  covariatesDataExcluded <- list(
    BMI = list(
      description = "Body mass index",
      units       = "kg/m^2",
      type        = "continuous",
      notes       = "Screened in covariate analysis (Methods 'Population PK modelling'); not retained in final model (Table 3)."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units       = "(binary)",
      type        = "binary",
      notes       = "Screened as gender in covariate analysis (Methods 'Population PK modelling'); not retained in final model (Table 3)."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units       = "not stated",
      type        = "continuous",
      notes       = "Screened in covariate analysis (Methods 'Population PK modelling'); not retained in final model (Table 3)."
    ),
    ALB = list(
      description = "Serum albumin",
      units       = "not stated",
      type        = "continuous",
      notes       = "Screened in covariate analysis (Methods 'Population PK modelling'); not retained in final model (Table 3)."
    )
  )

  compartmentData <- list(
    depot   = list(analyte = "adalimumab", units = "mg", specimen = "administration site", verified = TRUE),
    depot2  = list(analyte = "adalimumab", units = "mg", specimen = "administration site", verified = TRUE),
    depot3  = list(analyte = "adalimumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "adalimumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species        = "human",
    n_subjects     = 19L,
    n_studies      = 1L,
    age_range      = "20-42 years (enrolled n = 24; i.d. 20-38 years, s.c. 20-42 years)",
    age_median     = "23 years (i.d., n = 12) and 23.5 years (s.c., n = 12); overall mean 26.1 years",
    weight_range   = "Not tabulated directly (BMI 19.3-29.3 kg/m^2, height 166.5-191.1 cm in Table 1)",
    weight_median  = "70 kg (model centering reference in Table 3 footnote b)",
    sex_female_pct = 50,
    race_ethnicity = c(Caucasian = 100),
    disease_state  = "Healthy immunocompetent adults (Fitzpatrick skin type I-II)",
    dose_range     = "40 mg (0.4 mL) single dose adalimumab, intradermal (MicronJet600 hollow microneedle) or subcutaneous (conventional needle)",
    regions        = "Netherlands (Centre for Human Drug Research, Leiden)",
    notes          = paste(
      "Demographics from Table 1 (all n = 24 randomized subjects; NCT03607903).",
      "Per Figure 1 and Results 'PK of i.d. and s.c. adalimumab administration',",
      "subjects with any injection spillage (2 s.c. minor spills, 2 i.d. minor",
      "spills, 1 i.d. major spill) were excluded from PK and popPK analyses,",
      "leaving n = 19 per-protocol subjects (10 s.c., 9 i.d.) contributing",
      "275 serum adalimumab observations above LOD (10 ng/mL; 4% BLQ excluded)",
      "over 70 days. Treatment-emergent anti-adalimumab antibodies (LOD 12 AU/mL)",
      "developed in 10/12 (83%) s.c. and 6/12 (50%) i.d. enrolled subjects."
    )
  )

  ini({
    # Intradermal relative bioavailability vs. s.c. reference (F_s.c. = 1)
    lfdepot   <- log(1.29);  label("Relative bioavailability of intradermal vs subcutaneous administration (unitless)")  # Table 3: Fi.d. = 1.29 (RSE 6.46%)

    # Intradermal absorption parameters (sequential switch at MTIME)
    lka_early <- log(3.54);  label("Intradermal absorption rate constant before MTIME switch (1/day)")                  # Table 3: ka-1 = 3.54 /d (RSE 10.1%)
    lka_late  <- log(0.96);  label("Intradermal absorption rate constant at or after MTIME switch (1/day)")             # Table 3: ka-2 = 0.96 /d (RSE 9.90%)
    tkacut    <- 0.078;      label("Intradermal absorption rate switch time MTIME (day)")                               # Table 3: MTIME = 0.078 d (RSE 9.32%)

    # Subcutaneous absorption parameters (parallel lagged depot 1 + unlagged depot 2)
    lka       <- log(0.514); label("Subcutaneous first-order absorption rate constant (1/day)")                         # Table 3: ka = 0.514 /d (RSE 9.64%)
    logitfrel <- log(0.322 / (1 - 0.322)); label("Logit fraction of subcutaneous dose entering lagged depot 1 (unitless)") # Table 3: Fs.c.Ratiodepot-1 = 0.322 (RSE 36.6%)
    ltlag     <- log(0.075); label("Absorption lag time for subcutaneous depot 1 (day)")                                # Table 3: Lag time = 0.075 d (RSE 36.7%)

    # Structural disposition parameters (apparent, referenced to s.c. F = 1)
    lvc       <- log(11.5);  label("Apparent central volume of distribution Vc/F for s.c. reference (L)")               # Table 3: Volume of distribution central = 11.5 L (RSE 8.02%)
    lcl       <- log(0.36);  label("Apparent clearance CL/F at 23 years, 70 kg, ADA titre 0 for s.c. reference (L/day)") # Table 3: CL = 0.36 L/d (RSE 4.31%)

    # Covariate effects on CL
    cov_age_cl       <- -0.70; label("Power exponent of age on clearance centred at 23 years (unitless)")                 # Table 3: CL-age exponent = -0.70 (RSE 24.3%), footnote a: centred around 23 years
    cov_wt_cl        <- 0.68;  label("Power exponent of body weight on clearance centred at 70 kg (unitless)")            # Table 3: CL-weight exponent = 0.68 (RSE 36.7%), footnote b: centred around 70 kg
    cov_ada_titer_cl <- 0.064; label("Linear slope of time-varying anti-adalimumab antibody titre on CL, per AU/mL (unitless)") # Table 3: TITRE-slope = 0.064 (RSE 25.1%); Methods: CL = TVCL * (1 + TITRE-slope * TITRE)

    # Interindividual variability (log-transformed IIV; Methods 'Population PK modelling')
    etalvc            ~ 0.069  # Table 3: omega^2 volume of distribution central = 0.069 (RSE 31.2%, shrinkage 0.56%)
    etacov_ada_titer_cl ~ 0.537  # Table 3: omega^2 TITRE-slope = 0.537 (RSE 37.1%, shrinkage 28.3%)

    # Residual variability (Table 3 reports proportional error variance sigma^2 = 0.054)
    propSd <- sqrt(0.054); label("Proportional residual error SD (fraction)")                                           # Table 3: sigma^2 proportional residual error = 0.054 (RSE 13.9%); SD = sqrt(0.054) = 0.2324
  })

  model({
    # 1. Derived terms
    frel     <- expit(logitfrel)
    fdepot   <- exp(lfdepot)
    ka       <- exp(lka)
    tlag     <- exp(ltlag)
    ka_early <- exp(lka_early)
    ka_late  <- exp(lka_late)

    # Sequential MTIME absorption switch for intradermal depot3 (Figure 3E)
    ka_id <- ka_early
    if (tad(depot3) >= tkacut) {
      ka_id <- ka_late
    }

    # 2. Individual PK parameters
    cov_ada_titer_cl_i <- cov_ada_titer_cl * exp(etacov_ada_titer_cl)
    cl <- exp(lcl) * (AGE / 23)^cov_age_cl * (WT / 70)^cov_wt_cl *
      (1 + cov_ada_titer_cl_i * ADA_TITER)
    vc <- exp(lvc + etalvc)

    # 3. Micro-constants
    kel <- cl / vc

    # 4. ODE system (Figure 3E: s.c. depot 1 lagged, s.c. depot 2 unlagged, i.d. depot3)
    d/dt(depot)   <- -ka * depot
    d/dt(depot2)  <- -ka * depot2
    d/dt(depot3)  <- -ka_id * depot3
    d/dt(central) <-  ka * depot + ka * depot2 + ka_id * depot3 - kel * central

    # 5. Route-specific bioavailability and lag time
    f(depot)    <- frel
    alag(depot) <- tlag
    f(depot2)   <- 1 - frel
    f(depot3)   <- fdepot

    # 6. Observation and residual error (dose in mg, V in L -> mg/L = ug/mL)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
