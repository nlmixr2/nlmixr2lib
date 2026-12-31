FDA_2018_desvenlafaxine <- function() {
  description <- paste(
    "One-compartment population PK model for desvenlafaxine (DVS) after the",
    "sustained-release oral tablet in children (7-11 years) and adolescents",
    "(12-17 years) with major depressive disorder, with parallel first-order",
    "(lagged) and zero-order absorption, linear elimination, power effects of",
    "body weight on CL/F and V/F and of age on V/F, an emesis effect on the",
    "first-order fraction, and log-normal residual error (sponsor Wyeth/Pfizer",
    "NONMEM fit summarised in the FDA NDA 021992 SUPPL-42 Pediatric Clinical",
    "Pharmacology Review, 2018)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology.",
    "Pediatric Clinical Pharmacology Review (including Pharmacometrics Review):",
    "NDA 021992 SUPPL-42, Pristiq (desvenlafaxine succinate) sustained-release",
    "tablets, pediatric major depressive disorder. Reviewers H. Zhang,",
    "R. Baweja, K. Krudys, H. Zhu; signed 2018-01-11; Reference ID 4206315;",
    "decision date 2018-02-06. Sponsor population PK model (Wyeth/Pfizer;",
    "Studies B2061012, B2061014 and B2061032). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/256_021992s042%20desvenlaxafine%20clinpharm%20both.pdf"
  )
  vignette <- "FDA_2018_desvenlafaxine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "desvenlafaxine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "desvenlafaxine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect with one shared exponent (theta8 = 0.599) on CL/F and",
        "V/F. The review does not print the reference weight; 70 kg is read",
        "from the bootstrap median curves of Figures 5 and 6 (pp. 17-18), which",
        "pass through 23.4 L/h and 415 L at 70 kg and match",
        "23.4 * (WT/70)^0.599 and 415 * (WT/70)^0.599 from 20 to 130 kg."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on V/F (theta14 = 0.804). The reference age is not",
        "printed; 12 years is read from the bootstrap median curve of Figure 7",
        "(p. 19), which passes through 415 L at 12 years and matches",
        "415 * (AGE/12)^0.804 from 7 to 17 years."
      ),
      source_name = "AGE"
    ),
    AE_EMESIS = list(
      description = "Emesis indicator, 1 = emesis (vomiting), 0 = no emesis",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no emesis)",
      notes = paste(
        "Table 2 (p. 20) row 'Emesis on F1' (theta26 = 1.32). The review does",
        "not define the indicator or print its equation; it is applied as a",
        "multiplicative factor on the first-order fraction F1, capped at 1",
        "(0.727 * 1.32 = 0.960; the bootstrap upper 95% CI of 1.38 is close to",
        "1/0.727 = 1.376, the factor at which the cap is reached). Whether the",
        "sponsor coded it per dose record or per subject is not stated; the",
        "model reads it at each dose."
      ),
      source_name = "Emesis"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 342,
    n_observations = 1165,
    n_studies = 3,
    age_range = "7-17 years (children 7-11 and adolescents 12-17 years)",
    weight_range = "about 20-145 kg (x-axis of review Figures 5 and 6)",
    disease_state = "Major depressive disorder (outpatients)",
    dose_range = paste(
      "Study B2061012: single doses of 10, 25, 50 or 100 mg (children) and 25,",
      "50, 100 or 200 mg (adolescents), then the same dose once daily to week 8;",
      "Studies B2061014 and B2061032: 20-50 mg once daily by body-weight band",
      "(review Table 1, p. 3)."
    ),
    regions = "Not reported in the review",
    notes = paste(
      "Pooled PK data from Studies B2061012 (Phase 2, intensive single-dose",
      "sampling 0-72 h plus days 28 and 56), B2061014 and B2061032 (Phase 3,",
      "sparse sampling). B2061012 enrolled 29 children (mean age 9.6 y, mean",
      "weight 40.3 kg, 14 of 29 female) and 30 adolescents (mean age 14.1 y,",
      "mean weight 69.7 kg, 15 of 30 female) (review section 3.1, Table 2).",
      "Demographics of the pooled 342-subject PK data set are not printed."
    )
  )

  ini({
    # Structural parameters -- review Pharmacometrics Review Table 2 (p. 20), final PPK model
    lcl <- log(23.4); label("Apparent clearance CL/F at 70 kg (L/h)") # Table 2: theta1 CL/F = 23.4 L/h (SE 3.1%)
    lvc <- log(415); label("Apparent volume V/F at 70 kg and 12 years (L)") # Table 2: theta2 V/F = 415 L (SE 6.2%)
    lka <- fixed(log(0.486)); label("First-order absorption rate constant (1/h)") # Table 2: theta3 KA = 0.486 1/h FIXED
    logitf_first_order <- fixed(log(0.727 / (1 - 0.727))); label("Logit of the fraction of the dose absorbed first-order, F1 (unitless)") # Table 2: theta4 F1 = 0.727 FIXED
    ld2 <- fixed(log(25.6)); label("Duration of the zero-order absorption, D2 (h)") # Table 2: theta5 D2 = 25.6 h FIXED
    ltlag <- log(0.276); label("Lag time of the first-order absorption (h)") # Table 2: theta6 LAG = 0.276 h (SE 5.6%)

    # Covariate effects -- Table 2 (p. 20)
    cov_wt_cl_vc <- 0.599; label("Power exponent of WT/70 on CL/F and V/F (unitless)") # Table 2: theta8 'Weight on CL/F, V/F' = 0.599 (SE 11.2%)
    cov_age_vc <- 0.804; label("Power exponent of AGE/12 on V/F (unitless)") # Table 2: theta14 'Age on V/F' = 0.804 (SE 27.5%)
    cov_ae_emesis_f_first_order <- 1.32; label("Multiplicative factor on F1 with emesis (unitless)") # Table 2: theta26 'Emesis on F1' = 1.32 (SE 6.0%)

    # IIV -- Table 2 reports IIV as 100*sqrt(omega^2) (70.7% = sqrt(0.50); 10% = sqrt(0.01)),
    # so omega^2 = (CV)^2. Table 2 prints IIV F1, D2 and Lag as fractions (1.79, 0.1, 0.1)
    # that Table 1 (p. 15) prints as 179%, 10% and 10%.
    # Table 2: IIV CL 24%, IIV V 27.4%, Corr(CL,V) = -0.2 -> cov = -0.2 * 0.24 * 0.274
    etalcl + etalvc ~ c(0.0576, -0.013152, 0.075076)
    # Table 2: IIV Ka 70.7% FIXED, IIV F1 1.79 FIXED (logit scale), Corr(Ka,F1) = -0.712 FIXED -> cov = -0.712 * sqrt(0.5 * 3.2041)
    etalka + etalogitf_first_order ~ fixed(c(0.5, -0.9011935, 3.2041))
    etald2 ~ fixed(0.01) # Table 2: IIV D2 0.1 (Table 1: 10%)
    etaltlag ~ fixed(0.01) # Table 2: IIV Lag 0.1 (Table 1: 10%)

    # Residual error -- Table 2: theta7 'Residual Error (CV%)' = 0.582 (SE 5.5%), taken as the SD on the log scale
    expSd <- 0.582; label("Log-normal residual error SD on the log scale (unitless)") # Table 2: theta7 = 0.582
  })

  model({
    # Individual parameters; reference weight 70 kg and age 12 years (Figures 5-7)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_vc
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_cl_vc * (AGE / 12)^cov_age_vc
    ka <- exp(lka + etalka)
    d2 <- exp(ld2 + etald2)
    tlag <- exp(ltlag + etaltlag)

    # First-order fraction F1 on the logit scale, scaled by the emesis factor and capped at 1
    logitffo_ind <- logitf_first_order + etalogitf_first_order
    f_first_order <- min(1, expit(logitffo_ind) * cov_ae_emesis_f_first_order^AE_EMESIS)

    kel <- cl / vc

    # Parallel absorption: each dose is given twice at the same time with the same amount,
    # once into depot (bolus, first-order arm) and once into central with rate = -2
    # (zero-order arm over the modelled duration d2).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- f_first_order
    lag(depot) <- tlag
    f(central) <- 1 - f_first_order
    dur(central) <- d2

    # Dose in mg, volume in L: mg/L * 1000 = ng/mL
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
