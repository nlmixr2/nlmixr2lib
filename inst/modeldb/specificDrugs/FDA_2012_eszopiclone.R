FDA_2012_eszopiclone <- function() {
  description <- paste(
    "One-compartment population PK model for oral eszopiclone in children",
    "(6-11 years) and adolescents (12-17 years) with ADHD-associated",
    "insomnia, fitted by the sponsor (Sunovion; population PK report",
    "008037, pooled single-dose Studies 190-201 and 190-202) and summarised",
    "in the FDA Pharmacometrics Review of the Lunesta pediatric supplement",
    "(NDA 021476). First-order absorption after an absorption lag time and",
    "first-order elimination. CL/F and V/F carry a power effect of body",
    "weight; the review does not print the reference weight, and the",
    "maintainers use 40 kg, which reproduces the review's own simulation",
    "summary (Table 3). Log-normal between-subject variability on ka, lag",
    "time, CL/F and V/F with ka-lag and CL/F-V/F covariances, and an",
    "additive residual error on log concentrations."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Clinical Pharmacology. NDA 021476 pediatric",
    "supplement (title page 'NDAs: 21-476/S0045'; Drugs@FDA lists the",
    "pediatric action as SUPPL-26, 2012-10-10) for Lunesta (eszopiclone)",
    "tablets, Sunovion Pharmaceuticals Inc. Clinical Pharmacology Review",
    "with Section VIII Pharmacometrics Review (reviewers Jagan Mohan",
    "Parepally and Joo-Yeon Lee; team leaders Venkatesh Bhattaram and",
    "Angela Men; signed 2012-08-19), Table 1 (covariates), Table 2",
    "(sponsor's final PK model) and Table 3 (simulation summary), review",
    "pp. 27-30. Sponsor report: Population PK report Study 008037. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/21476%20eszopiclone%20clinpharm%20bpca.pdf"
  )
  vignette <- "FDA_2012_eszopiclone"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  dosing <- "depot"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect (WT/40)^e on CL/F (exponent 0.425) and V/F (exponent",
        "0.720) (Table 2). The review prints no reference weight; 40 kg is",
        "the maintainers' choice, a rounded value at the centre of the pooled",
        "data (pooled mean 44.0 kg; study medians 30.8 and 56.95 kg) that",
        "reproduces the review's Table 3 simulated AUC, Cmax and half-life",
        "medians within 8%. A 70 kg reference would overpredict Table 3 AUC",
        "by 26-33%. Observed range 19.5-101.8 kg."
      ),
      source_name = "Weight"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "eszopiclone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "eszopiclone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 85L,
    age_range = "6-17 years",
    weight_range = "19.5-101.8 kg",
    sex_female_pct = 36.5,
    race_ethnicity = c(
      White = 72.9,
      Black = 20.0,
      `Native Hawaiian or Other Pacific Islander` = 1.2,
      Multiple = 4.7,
      Other = 1.2
    ),
    age_groups = c("children 6-11 years (Study 190-202)" = 49L, "adolescents 12-17 years (Study 190-201)" = 36L),
    disease_state = "Children and adolescents with attention deficit hyperactivity disorder (ADHD)-associated insomnia",
    dose_range = "Single oral doses of 1, 2 or 3 mg (adolescents) and 0.6, 1, 2 or 3 mg (children)",
    studies = "190-201 (adolescents) and 190-202 (children), pooled in sponsor population PK report 008037",
    regions = "Not reported in the review",
    notes = paste(
      "Table 1 of the Pharmacometrics Review (review p. 28): adolescents mean",
      "weight 58.29 kg (median 56.95), children mean 33.46 kg (median 30.80).",
      "About 43% took methylphenidate-like and 29% amphetamine-like agents",
      "concomitantly. Sampling to 18 h post-dose. Fitted by the sponsor; the",
      "FDA reviewer found it acceptable without re-estimation."
    )
  )

  ini({
    # Structural parameters (Table 2, typical values at the 40 kg reference)
    lka <- log(1.33); label("Absorption rate constant ka (1/h)") # Table 2 'Absorption rate constant - ka (1/h)' 1.33 (%SEM 13.8)
    ltlag <- log(0.295); label("Absorption lag time (h)") # Table 2 'Absorption lag time - Tlag (h)' 0.295 (%SEM 12.6)
    lcl <- log(13.1); label("Apparent clearance CL/F at 40 kg (L/h)") # Table 2 'Apparent clearance - CL/F (L/h)' 13.1 (%SEM 3.3); reference weight not printed, 40 kg chosen by the maintainers
    lvc <- log(89.8); label("Apparent volume V/F at 40 kg (L)") # Table 2 'Apparent volume of distribution - V/F (L)' 89.8 (%SEM 3.4); reference weight not printed, 40 kg chosen by the maintainers

    # Body weight power effects (Table 2)
    cov_wt_cl <- 0.425; label("Power exponent of WT/40 on CL/F (unitless)") # Table 2 'Effect of weight on CL/F as a power function' 0.425 (%SEM 13.7)
    cov_wt_vc <- 0.720; label("Power exponent of WT/40 on V/F (unitless)") # Table 2 'Effect of weight on V/F as a power function' 0.720 (%SEM 11.7)

    # Between-subject variability. Table 2 prints IIV as %CV = 100 *
    # sqrt(omega^2), the NONMEM convention, so omega^2 = (CV/100)^2. The
    # review's Table 3 absorption half-life spread (mean 0.82-0.91 h, SD
    # 1.03-1.39 h) matches omega^2(ka) = 1.054^2 and not log(1 + 1.054^2).
    # Covariances are printed directly on the variance scale.
    etalka + etaltlag ~ c(
      1.110916, # = 1.054^2; Table 2 IIV ka 105.4 %CV
      -0.196, 0.525625 # Table 2 'IIV covariance term (ka and Tlag)' -0.196; = 0.725^2, Table 2 IIV Tlag 72.5 %CV
    )
    etalcl + etalvc ~ c(
      0.082369, # = 0.287^2; Table 2 IIV CL/F 28.7 %CV
      0.0475, 0.0484 # Table 2 'IIV covariance term (CL/F and V/F)' 0.0475; = 0.220^2, Table 2 IIV V/F 22.0 %CV
    )

    # Residual error (Table 2 footnote: 'reported as standard deviation in log concentration units')
    expSd <- 0.21; label("Residual error SD on the log-concentration scale (unitless)") # Table 2 'Residual variability' 0.21 (%SEM 20.1)
  })
  model({
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)
    cl <- exp(lcl + etalcl) * (WT / 40)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 40)^cov_wt_vc
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    alag(depot) <- tlag

    # mg / L -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd)
  })
}
