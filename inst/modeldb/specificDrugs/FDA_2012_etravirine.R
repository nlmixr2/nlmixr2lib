FDA_2012_etravirine <- function() {
  description <- paste(
    "One-compartment population PK model for oral etravirine (Intelence,",
    "TMC125) in antiretroviral treatment-experienced HIV-1 infected adults",
    "and pediatric patients aged 6 to <18 years, fitted by the sponsor",
    "(Janssen Pharmaceuticals Inc.) in NONMEM 7.1 (FOCE with interaction)",
    "and reported in the U.S. FDA Clinical Pharmacology and Pharmacometrics",
    "Review of NDA 022187/S-009 (signed 2012-03-05; indexed on Drugs@FDA",
    "under original NDA 022187 ORIG-1 approval date 2008-01-18). Oral",
    "absorption is sequential zero-order input into the depot over duration",
    "D1 (2.42 h) after a lag time ALAG1 (0.335 h), followed by first-order",
    "absorption ka (1.07 1/h) into the central compartment; dosing records",
    "into depot require rate = -2 so rxode2 applies the modelled duration.",
    "Body weight scales CL/F (46.3 L/h at 70 kg, exponent 0.273) and Vc/F",
    "(597 L at 70 kg, exponent 0.525), with exponential interindividual",
    "variability on CL/F (67.3% CV) and ka (174% CV) and proportional",
    "residual error (30.7% CV, originally log-additive).",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research. Clinical Pharmacology and Pharmacometrics Review,",
    "NDA 022187/S-009 (Intelence, etravirine tablets 25 mg, 100 mg, and",
    "200 mg; treatment of HIV-1 infection in antiretroviral-experienced",
    "pediatric patients 6 to <18 years), Janssen Pharmaceuticals Inc.;",
    "submission date 2011-09-29, electronically signed 2012-03-05 (Reviewers:",
    "Jenny H. Zheng, Ph.D., Jeffry Florian, Ph.D., Vikram Arya, Ph.D.;",
    "Reference ID 3096986; indexed on Drugs@FDA under original NDA 022187",
    "ORIG-1 approval date 2008-01-18). Available at:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/22187_etravirine_clinpharm_prea.pdf",
    sep = " "
  )
  vignette <- "FDA_2012_etravirine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "etravirine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "etravirine",
      units = "mg",
      specimen = "plasma",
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
        "Time-varying covariate centred at 70 kg in Equations 1 and 2",
        "(FDA review p. 18 / PDF p. 16): CL/F = 46.3 * (WT/70)^0.273 and",
        "Vc/F = 597 * (WT/70)^0.525. Pediatric Study TMC125-C213 enrolled",
        "patients >= 16 kg (weight-band dosing: 16-<20 kg 100 mg BID,",
        "20-<25 kg 125 mg BID, 25-<30 kg 150 mg BID, >=30 kg 200 mg BID;",
        "Figure 6 spans approximately 18-80 kg)."
      ),
      source_name = "WT / Weight"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened graphically against ETA(CL) and ETA(KA) in Study",
        "TMC125-C213 (Figure 6, p. 22 / PDF p. 20); not retained in the",
        "population PK model."
      ),
      source_name = "AGE"
    ),
    HT = list(
      description = "Body height",
      units = "m",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened graphically against ETA(CL) and ETA(KA) in Figure 6",
        "(p. 22 / PDF p. 20); not retained in the population PK model."
      ),
      source_name = "HT"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened graphically against ETA(CL) and ETA(KA) in Figure 6",
        "(p. 22 / PDF p. 20); not retained in the population PK model."
      ),
      source_name = "BMI"
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened graphically against ETA(CL) and ETA(KA) in Figure 7",
        "(p. 23 / PDF p. 21); not retained in the population PK model."
      ),
      source_name = "CRCL"
    ),
    DOSE = list(
      description = "Etravirine dose per administration",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened graphically against ETA(CL) and ETA(KA) in Figure 7",
        "(p. 23 / PDF p. 21); not retained in the population PK model."
      ),
      source_name = "DOSE"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Screened graphically against ETA(CL) and ETA(KA) in Figure 7",
        "(p. 23 / PDF p. 21); sex did not significantly influence",
        "etravirine AUC12h or C0h (p. 20 / PDF p. 18) and was not",
        "retained in the population PK model."
      ),
      source_name = "SEX"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = paste(
        "Screened graphically against ETA(CL) and ETA(KA) in Figure 7",
        "(p. 23 / PDF p. 21; RACE 1=White, 2=Black, 4=Asian, 5=Unknown);",
        "not retained in the population PK model. Lower observed AUC12h",
        "in Asian children was confounded by background PI/formulation",
        "(p. 30 / PDF p. 28)."
      ),
      source_name = "RACE"
    ),
    RACE_BLACK = list(
      description = "Black race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Black)",
      notes = paste(
        "Screened graphically against ETA(CL) and ETA(KA) in Figure 7",
        "(p. 23 / PDF p. 21; RACE 1=White, 2=Black, 4=Asian, 5=Unknown);",
        "not retained in the population PK model."
      ),
      source_name = "RACE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 141L,
    n_studies = 4L,
    n_observations = 1045L,
    age_range = "6 to <18 years (TMC125-C126 and TMC125-C213) plus adults (DUET-1 and DUET-2)",
    weight_range = "Approximately 18-80 kg in Study TMC125-C213 (eligibility >= 16 kg; Figure 6) plus adults in DUET-1 and DUET-2",
    sex_female_pct = 63.4,
    race_ethnicity = c(White = 48.5, Black = 29.7, Asian = 19.8, Unknown = 2.0),
    disease_state = paste(
      "Antiretroviral treatment-experienced HIV-1 infected adults (DUET-1,",
      "DUET-2) and pediatric patients aged 6 to <18 years (TMC125-C126,",
      "TMC125-C213) receiving oral etravirine with food alongside an",
      "optimized background regimen containing a ritonavir-boosted protease",
      "inhibitor"
    ),
    dose_range = paste(
      "100, 125, 150, 175, or 200 mg orally twice daily (BID) with food",
      "(Table 8); proposed pediatric weight-band dosing ~5.2 mg/kg up to",
      "200 mg BID (16-<20 kg: 100 mg, 20-<25 kg: 125 mg, 25-<30 kg:",
      "150 mg, >=30 kg: 200 mg BID; Tables 1 and 6)"
    ),
    co_medication = paste(
      "Optimized background regimen (OBR) with ritonavir-boosted PI:",
      "DRV/RTV in all adult DUET subjects and 52/101 (51%) C213 subjects;",
      "LPV/RTV (Kaletra tablets, solution, or capsules) in all C126",
      "subjects and 39/101 (39%) C213 subjects; other boosted PI in",
      "10/101 (10%) C213 subjects, plus N(t)RTIs and optional RAL or ENF"
    ),
    notes = paste(
      "Model built on 141 subjects (1,045 observations, 30 < LLOQ 2.00 ng/mL",
      "excluded; Table 8, p. 16 / PDF p. 14) pooling richly sampled DUET-1/-2",
      "adults, richly sampled Phase I TMC125-C126 pediatric subjects, and",
      "sparsely sampled Phase II TMC125-C213 Week 12 pediatric subjects.",
      "Applied via empirical Bayes estimation (MAXEVAL=0) to 101 Week 24",
      "TMC125-C213 pediatric subjects (467 observations, 50 < LLOQ; 41 aged",
      "6-<12 yr, 60 aged 12-<18 yr). Sex (64/101 = 63.4% female; Table 5)",
      "and race (49 White, 30 Black, 20 Asian, 2 Unknown; Table 11) reflect",
      "the N = 101 TMC125-C213 Week 24 cohort; baseline demographics for the",
      "pooled 141-subject model-building dataset are not tabulated separately",
      "in the FDA review."
    )
  )

  ini({
    # Structural PK parameters -- FDA review Table 9 and Equations 1-2,
    # printed p. 18 (PDF p. 16). Reference body weight = 70 kg.
    lcl <- log(46.3); label("Apparent clearance CL/F at 70 kg reference (L/h)") # Table 9, p. 18 (PDF p. 16): theta1 = 46.3 L/h (SE 11% CV)
    lvc <- log(597); label("Apparent central volume Vc/F at 70 kg reference (L)") # Table 9, p. 18 (PDF p. 16): theta2 = 597 L (SE 8.3% CV)
    lka <- log(1.07); label("First-order absorption rate constant KA (1/h)") # Table 9, p. 18 (PDF p. 16): theta3 = 1.07 /h (SE 34% CV)
    ld1 <- log(2.42); label("Duration of zero-order input into depot D1 (h)") # Table 9, p. 18 (PDF p. 16): theta4 = 2.42 h (SE 19% CV)
    ltlag <- log(0.335); label("Absorption lag time ALAG1 (h)") # Table 9, p. 18 (PDF p. 16): theta5 = 0.335 h (SE 47% CV)

    # Body-weight power exponents -- FDA review Equations 1-2 and Table 9, p. 18 (PDF p. 16)
    cov_wt_cl <- 0.273; label("Body-weight power exponent on CL/F (unitless)") # Table 9 and Eq. 1, p. 18 (PDF p. 16): theta6 'Influence of WT on CL/F' = 0.273 (SE 55% CV)
    cov_wt_vc <- 0.525; label("Body-weight power exponent on Vc/F (unitless)") # Table 9 and Eq. 2, p. 18 (PDF p. 16): theta7 'Influence of WT on Vc/F' = 0.525 (SE 25% CV)

    # Interindividual variability -- FDA review Table 9, p. 18 (PDF p. 16);
    # log-normal variance omega^2 = log(CV^2 + 1)
    etalcl ~ 0.373581 # Table 9, p. 18 (PDF p. 16): 'IIV estimate (CV%)' on CL/F = 67.3% (IIV SE 13% CV); omega^2 = log(0.673^2 + 1) = 0.373581
    etalka ~ 1.393171 # Table 9, p. 18 (PDF p. 16): 'IIV estimate (CV%)' on KA = 174% (IIV SE 34% CV); omega^2 = log(1.74^2 + 1) = 1.393171

    # Residual error -- FDA review pp. 17-18 (PDF pp. 15-16), Table 9:
    # additive on log-transformed data = proportional on linear scale
    propSd <- 0.307; label("Proportional residual error (fraction)") # Table 9, p. 18 (PDF p. 16): 'Residual error Phase I (CV%)' = 30.7% (SE 2.0% CV)
  })

  model({
    # Individual PK parameters (Equations 1 and 2, p. 18 / PDF p. 16)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    ka <- exp(lka + etalka)
    d1 <- exp(ld1)
    tlag <- exp(ltlag)

    # Micro-constant
    kel <- cl / vc

    # One-compartment ODE with sequential zero-order and first-order absorption
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Zero-order input into depot over d1 after lag time tlag;
    # dose records into depot must carry rate = -2 so rxode2 applies dur(depot).
    dur(depot) <- d1
    alag(depot) <- tlag

    # Dose in mg, vc in L -> mg/L (= ug/mL); multiply by 1000 for ng/mL
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
