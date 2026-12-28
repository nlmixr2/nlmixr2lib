FDA_2009_ziprasidone_a1281132 <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption after",
    "an absorption lag time and linear elimination for oral ziprasidone",
    "(GEODON capsules) in children and adolescents (10-18 years) with",
    "bipolar I disorder (manic or mixed), fitted by the sponsor (Pfizer) in",
    "NONMEM (FOCE with interaction) to the sparse PK data of the 4-week",
    "placebo-controlled Phase 3 study A1281132 (128 subjects) and reviewed in",
    "the FDA Clinical Pharmacology review of the NDA 20-825 pediatric",
    "supplement (2009). Apparent clearance and apparent central volume scale",
    "allometrically on body weight normalised to 60 kg with fixed exponents",
    "0.75 and 1. Log-normal between-subject variability on CL/F and V2/F;",
    "the sponsor estimated their correlation, but the covariance is not",
    "printed in the review, so the two etas are independent here. Residual",
    "error was fitted on log-transformed data as a constant coefficient of",
    "variation plus an additive term, encoded as a lognormal residual whose",
    "log-scale SD is sqrt(CCV^2 + (additive/prediction)^2). Companion files",
    "FDA_2009_ziprasidone_pooled.R and FDA_2009_ziprasidone_pooled_susp.R",
    "(the sponsor's retrospective pooled adult + pediatric analysis) and",
    "FDA_2009_ziprasidone_qtcf.R (the FDA reviewer's concentration-QTcF",
    "model on the same study).",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology /",
    "Biopharmaceutics Review (with Pharmacometric review) of Geodon",
    "(ziprasidone) capsules, NDA 20-825 SE5-032 pediatric supplement (bipolar",
    "I disorder, children and adolescents 10-17 years), sponsor Pfizer,",
    "submitted October 21, 2008; reviewer Andre Jackson, pharmacometrics",
    "secondary reviewer Hao Zhu; signed April 6-8, 2009. Drugs@FDA",
    "application NDA020825 (original approval February 5, 2001). Section 3.1",
    "'Study A1281132', PDF pp. 52-53 (Table 1 'Parameter Estimates for Final",
    "Pharmacokinetic Model') and PDF pp. 64-65 (Table 2 'Effect of Body Weight",
    "on Apparent Clearance and Volume of Distribution').",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020825_Ziprasidone_Clinpharm_PREA.pdf",
    sep = " "
  )
  vignette <- "FDA_2009_ziprasidone"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot")

  compartmentData <- list(
    depot = list(
      analyte = "ziprasidone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ziprasidone",
      units = "mg",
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
        "Allometric scaling of CL/F (exponent 0.75, fixed) and V2/F (exponent",
        "1, fixed) normalised to 60 kg (review PDF p. 53 equations; the 60 kg",
        "row of Table 2, PDF p. 65, returns the typical values 55.1 L/h and",
        "439 L). Study population 28-86.6 kg (median 57.2 kg)."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened by the sponsor (review PDF p. 14 covariate list) but not",
        "retained in the A1281132 model; the review attributes the absence of",
        "the age effect found in the pooled analysis to the narrow 10-18 year",
        "age range (PDF p. 63)."
      )
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened by the sponsor (review PDF p. 14) and not retained."
    ),
    CRCL = list(
      description = "Creatinine clearance (Schwartz < 13 years, Cockcroft-Gault >= 13 years)",
      units = "mL/min",
      type = "continuous",
      notes = "Screened by the sponsor (review PDF p. 14) and not retained."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened by the sponsor (review PDF p. 14) and not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 128L,
    n_studies = 1L,
    age_range = "10-18 years (mean 13.5, SD 2.2; median 13)",
    weight_range = "28-86.6 kg (mean 56.6, SD 14.0; median 57.2)",
    sex_female_pct = 43.0,
    race_ethnicity = c(White = 82.0, Black = 12.5, Asian = 0.8, Other = 4.7),
    disease_state = "Children and adolescents with bipolar I disorder (manic or mixed episode).",
    dose_range = paste(
      "Ziprasidone capsules with food, flexibly dosed after titration from",
      "20 mg/day: 80-160 mg/day (40-80 mg BID) for subjects >= 45 kg and",
      "60-80 mg/day for subjects < 45 kg, over 4 weeks."
    ),
    regions = "Multinational (Pfizer study A1281132)",
    notes = paste(
      "Review Table 2 'Baseline Demographics for Population Pharmacokinetic",
      "Analysis (n=128)', PDF p. 11: 73 male / 55 female; White 105, Black",
      "16, Asian 1, Other 6. Sparse sampling: 0.5-1.5 h and 1.5-3 h after",
      "the first dose, and pre-dose, 0.75-3 h and 5-7 h after the morning",
      "dose at Week 4 (PDF pp. 8, 11)."
    )
  )

  ini({
    # Review Section 3.1, Table 1 'Parameter Estimates for Final
    # Pharmacokinetic Model', PDF p. 53 (sponsor report A1281132 p. 48).
    lcl <- log(55.1)
    label("Apparent clearance CL/F at 60 kg (L/h)") # Table 1 theta1 'CL/F (L/h)' 55.1 (SE 7.4%)
    lvc <- log(439)
    label("Apparent central volume V2/F at 60 kg (L)") # Table 1 theta2 'V2/F (L)' 439 (SE 14.6%)
    lka <- log(0.292)
    label("First-order absorption rate constant (1/h)") # Table 1 theta3 'Ka (1/h)' 0.292 (SE 13.1%)
    ltlag <- log(0.259)
    label("Absorption lag time (h)") # Table 1 theta4 'ALAG (h)' 0.259 (SE 24.3%)

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F (unitless)") # Table 1 'Effect of Weight' 0.75 FIX
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V2/F (unitless)") # Table 1 'Effect of Weight' 1 FIX

    # IIV: Table 1 '%CV Inter-Individual Variance'. The sponsor's methods
    # (PDF p. 14) define omega_P as the approximate coefficient of
    # variation, so variance = (CV/100)^2. The CL/F-V2/F covariance of the
    # OMEGA block is not printed (see vignette).
    etalcl ~ 0.544^2 # Table 1 CL/F 54.4 %CV (SE 19.8%)
    etalvc ~ 0.704^2 # Table 1 V2/F 70.4 %CV (SE 19.8%)

    # Residual error: Table 1 'LTBS (CCV + Additive) Residual Error'. On the
    # log scale the SD is sqrt(expSd^2 + (addSd / Cc)^2).
    expSd <- 0.569
    label("Residual SD on the log scale, CCV arm (unitless)") # Table 1 CCV 56.9 %CV (SE 15.9%)
    addSd <- 8.34
    label("Additive residual error SD (ng/mL)") # Table 1 Additive 8.34 (SE 27.1%)
    powExp <- fixed(-1)
    label("Exponent of the additive arm of the log-scale residual SD (unitless)")
  })

  model({
    # Review PDF p. 53 equations: CL/F = theta1*exp(eta1)*(WT/60)^0.75,
    # V2/F = theta2*exp(eta2)*(WT/60)^1, Ka = theta3, ALAG1 = theta4.
    cl <- exp(lcl + etalcl) * (WT / 60)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 60)^cov_wt_vc
    ka <- exp(lka)
    tlag <- exp(ltlag)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    alag(depot) <- tlag

    # Dose in mg, volume in L -> mg/L; x 1000 gives ng/mL (= ug/L).
    Cc <- 1000 * central / vc
    Cc ~ lnorm(expSd) + pow(addSd, powExp)
  })
}
