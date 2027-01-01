PlumMorschel_2023_icodec <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order subcutaneous",
    "absorption and first-order elimination for once-weekly basal insulin",
    "icodec in adults with type 2 diabetes mellitus (Plum-Morschel 2023;",
    "NCT04582448). Disposition parameters (CL/F, Vc/F, Q/F, Vp/F) are",
    "estimated per kg body weight and scaled linearly by WT. Subcutaneous",
    "injection region (thigh reference vs. abdomen and upper arm) acts",
    "multiplicatively on both absorption rate kA and relative bioavailability",
    "F. Includes log-normal inter-individual variability on CL/F, Vc/F, Q/F,",
    "and Vp/F (diagonal OMEGA because the published four-parameter block",
    "correlations were not tabulated), log-normal between-occasion",
    "variability across the three crossover periods on kA and F, and a",
    "combined additive plus proportional residual error model."
  )
  reference <- paste(
    "Plum-Morschel L, Andersen LR, Hansen S, Hovelmann U, Krawietz P,",
    "Kristensen NR, Lehrskov LL, Haahr H. Pharmacokinetic and",
    "Pharmacodynamic Characteristics of Insulin Icodec After Subcutaneous",
    "Administration in the Thigh, Abdomen or Upper Arm in Individuals with",
    "Type 2 Diabetes Mellitus. Clin Drug Investig. 2023;43(2):119-127.",
    "doi:10.1007/s40261-022-01243-6. PMID: 36631720. PMCID: PMC9902323.",
    "Parameter estimates from Online Resource Supplementary Table S3.",
    "Unit conversion 1 U insulin icodec = 6 nmol = 6000 pmol (700 U/mL =",
    "4200 nmol/mL; see Lin_2026_icodec_onwards1)."
  )
  vignette <- "PlumMorschel_2023_icodec"
  units <- list(time = "h", dosing = "U", concentration = "pmol/L")

  compartmentData <- list(
    depot = list(
      analyte = "insulin icodec",
      units = "U",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "insulin icodec",
      units = "U",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "insulin icodec",
      units = "U",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Required scaling covariate. Supplementary Table S3 reports all four",
        "disposition parameters per kg body weight (CL/F and Q/F in L/h/kg;",
        "Vc/F and Vp/F in L/kg), so each disposition parameter is multiplied",
        "by WT inside model() to give L/h and L for doses in U. Trial doses",
        "were weight-based at 5.6 U/kg (i.e. amt = 5.6 * WT in U). Cohort",
        "mean +/- SD: 94.2 +/- 17.2 kg (Table 1)."
      ),
      source_name = "Body weight"
    ),
    INJSITE_ARM = list(
      description = "Subcutaneous injection-site indicator: 1 = upper arm, 0 = other site",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (both INJSITE_ARM = 0 and INJSITE_THIGH = 0 denote abdomen; thigh is the paper's reference site with INJSITE_THIGH = 1 and INJSITE_ARM = 0)",
      notes = paste(
        "Per-dose-record covariate, mutually exclusive with INJSITE_THIGH.",
        "Follows the register convention that INJSITE_ARM = 0 and",
        "INJSITE_THIGH = 0 denotes abdomen; the abdomen indicator is formed",
        "inside model() as 1 - INJSITE_ARM - INJSITE_THIGH. The paper's",
        "reference site is thigh (F = 1, kA = 0.0273 1/h), so set",
        "INJSITE_THIGH = 1 and INJSITE_ARM = 0 for thigh, both 0 for",
        "abdomen (relative F = 1.02, relative kA = 1.33), and",
        "INJSITE_ARM = 1, INJSITE_THIGH = 0 for upper arm (relative F = 1.04,",
        "relative kA = 1.53)."
      ),
      source_name = "Injection region"
    ),
    INJSITE_THIGH = list(
      description = "Subcutaneous injection-site indicator: 1 = thigh, 0 = other site",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (both INJSITE_ARM = 0 and INJSITE_THIGH = 0 denote abdomen; set INJSITE_THIGH = 1 and INJSITE_ARM = 0 for the paper's thigh reference)",
      notes = paste(
        "Per-dose-record covariate, mutually exclusive with INJSITE_ARM.",
        "Enters model() through the abdomen indicator",
        "injsite_abdomen = 1 - INJSITE_ARM - INJSITE_THIGH so that thigh",
        "(INJSITE_THIGH = 1, INJSITE_ARM = 0) yields the paper's reference",
        "parameters (F = 1, kA = 0.0273 1/h)."
      ),
      source_name = "Injection region"
    ),
    OCC = list(
      description = "Integer crossover treatment-period occasion index (1, 2, or 3) for between-occasion variability on kA and F",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Each participant received single SC doses of insulin icodec in three",
        "5-week crossover periods separated by 9-13 weeks of washout (Fig. 1).",
        "Decomposed inside model() into oc1, oc2, oc3 to select per-occasion",
        "BOV random effects on kA and F with shared variance across occasions.",
        "For single-occasion simulations pass OCC = 1."
      ),
      source_name = "Treatment period"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 1L,
    trial = "NCT04582448 (randomised, open-label, three-period crossover)",
    age_range = "18-69 years (inclusion criterion); mean 59.9 +/- 7.2 years",
    weight_mean = "94.2 +/- 17.2 kg",
    height_mean = "1.75 +/- 0.07 m",
    bmi_range = "18.5-38.0 kg/m^2 (inclusion criterion); mean 30.7 +/- 4.6 kg/m^2",
    hba1c_mean = "60 +/- 7 mmol/mol (7.6 +/- 0.7%)",
    diabetes_duration_mean = "16.6 +/- 8.4 years",
    sex_female_pct = 12.0,
    race_ethnicity = c(White = 100.0),
    disease_state = paste(
      "Adults with type 2 diabetes mellitus (>= 180 days duration) on basal",
      "insulin (0.2-1.0 U/kg/day) +/- metformin (96%), GLP-1 receptor",
      "agonists (44%), SGLT2 inhibitors (36%), or DPP-4 inhibitors (24%)."
    ),
    dose_range = paste(
      "5.6 U/kg single SC dose (700 U/mL prefilled pen-injector) in the",
      "thigh, abdomen, or upper arm in randomised sequence separated by",
      "9-13 weeks washout; steady-state simulation used 5.6 U/kg once weekly",
      "for 10 weeks."
    ),
    regions = "Germany (single centre: Profil, Mainz)",
    notes = paste(
      "Demographics from Table 1 (N = 25 randomised and exposed: 3 female,",
      "22 male; 23 completers; 23 PK profiles for thigh and upper arm, 24",
      "for abdomen). Total serum icodec (free + albumin-bound) measured by",
      "validated LOCI assay (range 500-80,000 pmol/L, MRD 50) from pre-dose",
      "to 840 h (Table S1). Fitted in NONMEM 7.3 with FOCE+I."
    )
  )

  ini({
    # Structural PK parameters (Online Resource Supplementary Table S3).
    # Reference injection region is thigh (F fixed to 1). Clearances and
    # volumes are estimated per kg body weight.
    lka <- log(0.0273); label("First-order SC absorption rate constant for thigh reference injection (1/h)") # Table S3: kA = 0.0273 1/h [0.0137; 0.041], RSE 25.4%
    lcl <- log(0.000508); label("Apparent clearance per kg body weight CL/F (L/h/kg)") # Table S3: CL/F = 0.000508 L/h/kg [0.000472; 0.000544], RSE 3.61%
    lvc <- log(0.021); label("Apparent central volume of distribution per kg body weight Vc/F (L/kg)") # Table S3: Vc/F = 0.021 L/kg [0.00918; 0.0328], RSE 28.7%
    lq <- log(0.00232); label("Apparent intercompartmental clearance per kg body weight Q/F (L/h/kg)") # Table S3: Q/F = 0.00232 L/h/kg [0.00146; 0.00318], RSE 18.9%
    lvp <- log(0.077); label("Apparent peripheral volume of distribution per kg body weight Vp/F (L/kg)") # Table S3: Vp/F = 0.077 L/kg [0.071; 0.0831], RSE 4%
    lfdepot <- fixed(log(1)); label("Relative bioavailability for thigh reference injection F (fraction)") # Table S3: F = 1 (footnote c: Fixed; RSE NA)

    # Injection-region covariate effects relative to thigh (Table S3).
    cov_injsite_abdomen_fdepot <- 1.02; label("Relative bioavailability multiplier for abdomen vs thigh injection (unitless)") # Table S3: Relative F, abdomen vs. thigh = 1.02 [0.952; 1.09], RSE 3.4%
    cov_injsite_arm_fdepot <- 1.04; label("Relative bioavailability multiplier for upper arm vs thigh injection (unitless)") # Table S3: Relative F, upper arm vs. thigh = 1.04 [0.986; 1.1], RSE 2.84%
    cov_injsite_abdomen_ka <- 1.33; label("Relative absorption rate multiplier for abdomen vs thigh injection (unitless)") # Table S3: Relative kA, abdomen vs. thigh = 1.33 [1.17; 1.5], RSE 6.29%
    cov_injsite_arm_ka <- 1.53; label("Relative absorption rate multiplier for upper arm vs thigh injection (unitless)") # Table S3: Relative kA, upper arm vs. thigh = 1.53 [1.37; 1.69], RSE 5.27%

    # Inter-individual variability on disposition parameters (Methods prose:
    # 'Between-individual variability was included on CL/F, Q/F, Vc/F and Vp/F,
    # assuming a log-normal distribution with correlation between all four
    # parameters'). Note: Table S3 transposes footnote letters a/b relative to
    # the Methods prose; Methods is followed here. Off-diagonal correlations
    # were not tabulated, so a diagonal OMEGA is encoded; omega^2 = log(1 + CV^2).
    etalcl ~ 0.027833 # Table S3: CL/F IIV 16.8% CV (shrinkage 3.45%); log(1 + 0.168^2)
    etalvc ~ 0.022841 # Table S3: Vc/F IIV 15.2% CV (shrinkage 20.3%); log(1 + 0.152^2)
    etalq ~ 0.089510 # Table S3: Q/F IIV 30.6% CV (shrinkage 4.28%); log(1 + 0.306^2)
    etalvp ~ 0.020807 # Table S3: Vp/F IIV 14.5% CV (shrinkage 7.22%); log(1 + 0.145^2)

    # Between-occasion variability on kA and F across the 3 crossover periods
    # (Methods prose: 'Between-occasion variability was included on F and kA,
    # assuming a log-normal distribution with no correlation'); shared variance
    # across occasions (NONMEM SAME); omega^2 = log(1 + CV^2).
    etaiov_ka_1 ~ 0.029155 # Table S3: kA BOV 17.2% CV (shrinkage 17.3%); log(1 + 0.172^2)
    etaiov_ka_2 ~ fixed(0.029155) # Table S3: kA BOV occasion 2 shared variance
    etaiov_ka_3 ~ fixed(0.029155) # Table S3: kA BOV occasion 3 shared variance
    etaiov_fdepot_1 ~ 0.0083192 # Table S3: F BOV 9.14% CV (shrinkage 24.9%); log(1 + 0.0914^2)
    etaiov_fdepot_2 ~ fixed(0.0083192) # Table S3: F BOV occasion 2 shared variance
    etaiov_fdepot_3 ~ fixed(0.0083192) # Table S3: F BOV occasion 3 shared variance

    # Combined additive + proportional residual error (Table S3).
    addSd <- 4570; label("Additive residual error SD (pmol/L)") # Table S3: Additive error SD = 4570 pmol/L (shrinkage 6.2%)
    propSd <- 0.0923; label("Proportional residual error (fraction)") # Table S3: Proportional error = 9.23% CV (shrinkage 6.2%)
  })

  model({
    # 1. Derived covariate terms
    # Register convention: INJSITE_ARM = 0 and INJSITE_THIGH = 0 denotes abdomen.
    injsite_abdomen <- 1 - INJSITE_ARM - INJSITE_THIGH

    # Crossover occasion indicators (OCC = 1, 2, 3) for BOV on kA and F
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 + oc3 * etaiov_ka_3
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 + oc3 * etaiov_fdepot_3

    # 2. Individual PK parameters
    ka <- exp(lka + iov_ka) *
      cov_injsite_abdomen_ka^injsite_abdomen *
      cov_injsite_arm_ka^INJSITE_ARM
    fdepot <- exp(lfdepot + iov_fdepot) *
      cov_injsite_abdomen_fdepot^injsite_abdomen *
      cov_injsite_arm_fdepot^INJSITE_ARM

    # Disposition parameters scaled linearly by body weight (L/h and L)
    cl <- exp(lcl + etalcl) * WT
    vc <- exp(lvc + etalvc) * WT
    q <- exp(lq + etalq) * WT
    vp <- exp(lvp + etalvp) * WT

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment ODE system with first-order SC absorption
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Relative bioavailability on SC depot
    f(depot) <- fdepot

    # 6. Serum concentration (pmol/L) and combined residual error
    # Unit conversion: 1 U insulin icodec = 6 nmol = 6000 pmol (700 U/mL = 4200 nmol/mL).
    u_to_pmol <- 6000
    Cc <- u_to_pmol * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
