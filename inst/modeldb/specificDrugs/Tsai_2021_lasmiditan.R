Tsai_2021_lasmiditan <- function() {
  description <- paste(
    "Two-compartment population PK model for single oral doses of lasmiditan",
    "in pediatric patients (6 to <18 years, 15-55 kg) with migraine (Tsai 2021).",
    "Absorption is a Savic analytical transit chain (25.3 transit compartments,",
    "mean transit time 0.436 h) feeding a depot that empties at first-order",
    "rate ka into the central compartment. Apparent clearances (CL/F, Q/F) and",
    "apparent volumes (V2/F, V3/F) are scaled by body weight referenced to",
    "70 kg with estimated power exponents of 0.877 (clearances) and 1.15",
    "(volumes). Between-subject variability on CL/F, V2/F and mean transit",
    "time; proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Tsai M, Nery ESM, Kerr L, Khanna R, Komori M, Dennehy EB, Wilbraham D,",
    "Winner P. Pharmacokinetics, Safety, and Tolerability of Lasmiditan in",
    "Pediatric Patients with Migraine. Clin Pharmacokinet. 2021;60(6):819-828.",
    "doi:10.1007/s40262-020-00966-z.",
    sep = " "
  )
  vignette <- "Tsai_2021_lasmiditan"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Included a priori on the apparent clearance and volume parameters as",
        "power functions referenced to 70 kg (Methods; Table 3 footnotes b and",
        "c), with estimated exponents 0.877 (CL/F, shared by Q/F) and 1.15",
        "(V2/F, shared by V3/F). Table 3 prints the formulas for CL/F and V2/F",
        "only; applying the exponents to Q/F and V3/F as well is what",
        "reproduces the published terminal half-lives and Vz/F (see vignette).",
        "Observed range in the analysis cohort 19.7-54.1 kg (Table 1).",
        sep = " "
      ),
      source_name = "weight"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested by forward addition / backward elimination after body weight; not retained (no significant OFV reduction)."
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Tested in the stepwise covariate search; not retained."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Tested in the stepwise covariate search; not retained."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Tested in the stepwise covariate search; not retained."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Tested in the stepwise covariate search; not retained."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Tested in the stepwise covariate search; not retained."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (BSA-normalised renal function)",
      units = "mL/min/1.73m^2",
      type = "continuous",
      notes = "Source covariate eGFR; tested in the stepwise covariate search; not retained. Race, ethnicity and total protein were also tested and not retained."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "lasmiditan", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lasmiditan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "lasmiditan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 18L,
    n_studies = 1L,
    age_range = "6-17 years (mean 11)",
    weight_range = "19.7-54.1 kg",
    sex_female_pct = 66.7,
    race_ethnicity = c(Asian = 44.4, `Black or African American` = 33.3, White = 22.2),
    disease_state = paste(
      "Pediatric patients with migraine with or without aura (ICHD-3), 2-15",
      "migraine attacks per month, migraine-free at dosing.",
      sep = " "
    ),
    dose_range = paste(
      "Single oral lasmiditan tablet dose by weight band: 100 mg for 15 to",
      "<=40 kg (Cohort 1, n = 11) and 200 mg for >40 to <=55 kg (Cohort 2,",
      "n = 7). Light breakfast 2 h before dosing.",
      sep = " "
    ),
    regions = "United States and Japan (five sites)",
    notes = paste(
      "Phase I open-label two-cohort study NCT03988088. Plasma sampled",
      "pre-dose and 0.5, 1, 1.5, 2, 3, 4, 8, 12 and 24 h post dose. One",
      "Cohort 2 patient discontinued at 4 h. NONMEM 7.4.2, FOCE-I.",
      sep = " "
    )
  )

  ini({
    # Structural parameters: Tsai 2021 Table 3 'Population mean' column.
    lka <- log(0.295); label("First-order absorption rate constant from the depot, ka (1/h)") # Table 3 'Ka, 1/h' 0.295 (11.9 %SEE)
    lcl <- log(107); label("Apparent clearance CL/F at 70 kg (L/h)") # Table 3 'CL/F, L/h' 107 (12.24 %SEE)
    lvc <- log(127); label("Apparent central volume V2/F at 70 kg (L)") # Table 3 'V2/F, L' 127 (22.44 %SEE)
    lq <- log(21.2); label("Apparent intercompartmental clearance Q/F at 70 kg (L/h)") # Table 3 'Q/F, L/h' 21.2 (35.47 %SEE)
    lvp <- log(172); label("Apparent peripheral volume V3/F at 70 kg (L)") # Table 3 'V3/F, L' 172 (10.58 %SEE)
    lntr <- log(25.3); label("Number of absorption transit compartments Ntr, continuous (unitless)") # Table 3 'Ntr' 25.3 (40.71 %SEE)
    lmtt <- log(0.436); label("Mean transit time of the absorption chain, MTT (h)") # Table 3 'MTT, h' 0.436 (10.99 %SEE)

    # Weight power exponents, reference 70 kg (Table 3 footnotes b, c). The
    # clearance exponent also scales Q/F and the volume exponent V3/F.
    cov_wt_cl <- 0.877; label("Power exponent of body weight on CL/F and Q/F (unitless)") # Table 3 'Covariate for body weight on CL/F' 0.877 (17.79 %SEE)
    cov_wt_vc <- 1.15; label("Power exponent of body weight on V2/F and V3/F (unitless)") # Table 3 'Covariate for body weight on V2/F' 1.15 (17.39 %SEE)

    # IIV: Table 3 reports %CV = sqrt(exp(OMEGA) - 1) * 100 (footnote a), so
    # omega^2 = log(1 + CV^2). IIV on Ka, Q/F, V3/F and Ntr is 0 FIX (omitted).
    etalcl ~ 0.05024 # Table 3 IIV CL/F 22.7 %CV; log(1 + 0.227^2) = 0.05024
    etalvc ~ 0.58456 # Table 3 IIV V2/F 89.2 %CV; log(1 + 0.892^2) = 0.58456
    etalmtt ~ 0.12395 # Table 3 IIV MTT 36.3 %CV; log(1 + 0.363^2) = 0.12395

    # Residual error: additive 0 FIX (omitted); proportional 0.254 read as the
    # SD of the proportional error (see vignette 'Assumptions and deviations').
    propSd <- 0.254; label("Proportional residual error SD (fraction)") # Table 3 'Proportional error' 0.254 (20.91 %SEE)
  })

  model({
    # Weight-scaled apparent clearances and volumes (Table 3 footnotes b, c;
    # Q/F and V3/F share the CL/F and V2/F exponents).
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_cl
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc
    ka <- exp(lka)
    nn <- exp(lntr)
    mtt <- exp(lmtt + etalmtt)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Savic 2007 transit chain (ktr = (Ntr + 1) / MTT) ahead of a first-order
    # absorption compartment. With Ntr = 25.3 the Savic input rate is a pulse
    # about 0.09 h wide that an adaptive solver can step over on a sparse
    # observation grid, losing the dose. It is integrated exactly instead:
    # `depot` holds all unabsorbed drug (transit chain + absorption
    # compartment); the amount still in the chain is
    # podo * (1 - P(Ntr + 1, ktr * tad)), where gammap() is the regularised
    # lower incomplete gamma, and only the remainder is absorbed at ka.
    # Identical to the Savic density input for the most recent dose.
    ktr <- (nn + 1) / mtt
    tdose <- tad(depot)
    chain <- depot
    if (tdose > 0) {
      chain <- podo(depot) * (1 - gammap(nn + 1, ktr * tdose))
    }
    absorb <- depot - chain

    d/dt(depot) <- -ka * absorb
    d/dt(central) <- ka * absorb - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose mg / volume L = mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
