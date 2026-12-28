FDA_2007_aripiprazole <- function() {
  description <- paste(
    "One-compartment population PK model for oral aripiprazole with first-order",
    "absorption in children and adolescents aged 10 to 17 years with",
    "schizophrenia or bipolar I disorder (FDA NDA 021436 pediatric written",
    "request review, 2007; sponsor Otsuka pediatric final model, Studies",
    "31-03-238, 31-03-239 and 31-03-240). Apparent clearance scales on lean",
    "body mass (fixed exponent 0.75, 50 kg reference) and apparent volume on",
    "total body weight (fixed exponent 1, 70 kg reference); full 3 x 3",
    "inter-individual covariance on CL/F, V/F and ka; combined additive and",
    "proportional residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clinical Pharmacology/Biopharmaceutics Review (Pediatric Written Request,",
    "BPCA), NDA 021436 (NDA 21-436/S018; Drugs@FDA lists the document under",
    "SUPPL-17), Abilify (aripiprazole) tablets, Otsuka; reviewer Andre Jackson,",
    "Pharmacometrics secondary reviewers Yaning Wang, Rajnikanth Madabushi and",
    "Yoga Gobburu, team leader Raman Baweja; submissions dated 2007-03-23 and",
    "2007-08-28, decision date 2007-10-29. Firm's Population PK Analysis,",
    "pp. 18-23: Eqs. 3-5 (p. 19), Table 8 'Pediatric Final Model' (p. 23;",
    "repeated as PKT-4 in Appendix I, p. 62).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021436S017_Aripiprazole_Clinpharm_BPCA.pdf.",
    "The same model and structural estimates are reprinted in the FDA Office of",
    "Clinical Pharmacology review of NDA 021436 for Tourette's disorder",
    "(Abilify, Otsuka; review dated 2014-12-12), Section 3.1.3, Table 3",
    "(reviewer Xiaofeng Wang).",
    sep = " "
  )
  vignette <- "FDA_2007_aripiprazole"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "aripiprazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "aripiprazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    LBM = list(
      description = "Lean body mass (review notation LBM / LBW), James formula",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Computed by the sponsor from total body weight, height and sex with the",
        "James formulae printed as Eqs. 3-4 on p. 19 of the review:",
        "LBM = 1.10 * WT - 128 * WT^2 / HT^2 (males) and",
        "LBM = 1.07 * WT - 148 * WT^2 / HT^2 (females), WT in kg, HT in cm.",
        "Power covariate on CL/F with the exponent fixed at 0.75 and a 50 kg",
        "reference ('reference covariates (70 kg weight and 50 kg lean body mass)',",
        "p. 22). Cohort median not printed."
      ),
      source_name = "LBM (text also says LBW, lean body weight)"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on V/F with the exponent fixed at 1.0 and a 70 kg",
        "reference (p. 19 Eq. 5 and p. 22). The review states the pediatric",
        "median weight was 61 kg (p. 3, p. 19); Study 31-03-240 weights were",
        "mean 61.57 (SD 19.71) kg, range 20.45-136.13 kg (Table 4)."
      ),
      source_name = "WT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 343,
    n_studies = 3,
    n_observations = 1444,
    age_range = "10-17 years",
    weight_range = "20.45-136.13 kg in Study 31-03-240 (Table 4); 31.3-100 kg in Study 31-03-238",
    weight_median = "61 kg (pooled pediatric PK database, p. 3 and p. 19)",
    sex_female_pct = 46.3,
    race_ethnicity = "Study 31-03-240: Caucasian 65.2%, Black 22.0%, Native Hawaiian or Other Pacific Islander 0.7%, other 12.2%; Hispanic/Latino 10.5% (Table 4)",
    disease_state = "Adolescents 13-17 years with schizophrenia (Study 31-03-239) and children and adolescents 10-17 years with mania associated with bipolar I disorder (Study 31-03-240); Study 31-03-238 enrolled patients with schizophrenia-spectrum or bipolar-spectrum disorder",
    dose_range = "Oral tablets once daily: 20, 25 or 30 mg after titration (Study 31-03-238); fixed 10 or 30 mg after a 2 mg start and forced titration (Studies 31-03-239 and 31-03-240)",
    regions = "United States (Study 31-03-240, 66 centres); Study 31-03-239 at 101 centres in the United States (93 randomized), Europe (141) and other regions (68: Argentina, India, Jamaica, Mexico, South Africa, South Korea)",
    notes = paste(
      "Table 6 (p. 21): 428 patients randomized to aripiprazole, 343 with PK, 1444",
      "plasma aripiprazole concentrations in the PK database (782 of 2226 samples",
      "excluded). Dense steady-state profiles (predose, 1-10 and 24 h on day 14)",
      "in Study 31-03-238; sparse predose / random samples in Studies 31-03-239",
      "and 31-03-240 (Table 2). Sex and age percentages are from the 296",
      "randomized patients of Study 31-03-240 (Table 4)."
    )
  )

  ini({
    # Structural parameters at the reference covariates (70 kg WT, 50 kg LBM).
    # Table 8 'Pediatric Final Model' (p. 23); footnote b: the estimates are
    # the bootstrap-based values (PKT-5).
    lcl <- log(3.44)
    label("Apparent oral clearance CL/F at 50 kg LBM (L/h)") # Table 8 CL/F = 3.44 (95% CI 3.26-3.63)
    lvc <- log(255)
    label("Apparent volume of distribution V/F at 70 kg WT (L)") # Table 8 V/F = 255 (95% CI 231-283)
    lka <- log(1.67)
    label("First-order absorption rate constant ka (1/h)") # Table 8 ka = 1.67 (95% CI 0.748-4.28)

    # Fixed allometric exponents (p. 19 Eq. 5 text; p. 47 comment 2).
    cov_lbm_cl <- fixed(0.75)
    label("Power exponent of LBM on CL/F (unitless)") # p. 19: theta_allo assigned 0.75 for CL/F
    cov_wt_vc <- fixed(1)
    label("Power exponent of WT on V/F (unitless)") # p. 19: theta_allo assigned 1 for V/F

    # Full block OMEGA on log-scale CL/F, V/F, ka (Table 8 OMEGA rows).
    etalcl + etalvc + etalka ~ c(
      0.208,
      0.051, 0.199,
      -0.038, 0.315, 2.57
    ) # Table 8: w2CL(1,1)=0.208; w2V,CL(2,1)=0.051; w2V(2,2)=0.199; w2Ka,CL(3,1)=-0.038; w2Ka,V(3,2)=0.315; w2Ka(3,3)=2.57

    # Residual error, Table 8 SIGMA rows: (1,1) = 319 (ng/mL)^2 additive
    # variance, SD 17.8 ng/mL; (2,2) = 0.0481 proportional variance, CV 21.9%.
    addSd <- 17.86
    label("Additive residual error SD (ng/mL)") # sqrt(319); Table 8 SIGMA 1,1 = 319, CV% column '17.8 (SD)'
    propSd <- 0.2193
    label("Proportional residual error SD (fraction)") # sqrt(0.0481); Table 8 SIGMA 2,2 = 0.0481, CV 21.9%
  })

  model({
    # Reference covariates (p. 22: '70 kg weight and 50 kg lean body mass').
    ref_lbm <- 50
    ref_wt <- 70

    cl <- exp(lcl + etalcl) * (LBM / ref_lbm)^cov_lbm_cl
    vc <- exp(lvc + etalvc) * (WT / ref_wt)^cov_wt_vc
    ka <- exp(lka + etalka)

    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    # Dose in mg and volume in L give mg/L; x 1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
