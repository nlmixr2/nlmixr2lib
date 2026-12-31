FDA_2016_paricalcitol <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order oral absorption for",
    "paricalcitol (ZEMPLAR capsules) in pediatric patients 10 to 16 years of",
    "age with chronic kidney disease (CKD) Stages 3 and 4 (Study M10-149) or",
    "Stage 5 on hemodialysis or peritoneal dialysis (Study M11-612), fitted by",
    "the sponsor (Abbott Laboratories / AbbVie) and reviewed in the FDA Office",
    "of Clinical Pharmacology pediatric review of NDA 21-606 (signed",
    "2016-09-19). Body weight scales CL/F (fixed exponent 0.75) and V2/F",
    "(fixed exponent 1) around 46 kg; V2/F is 1.52-fold higher in females.",
    "Log-normal between-subject variability on CL/F only; proportional",
    "residual error estimated separately for each study.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Pediatric Clinical Pharmacology",
    "Review (PREA) of ZEMPLAR (paricalcitol) capsules, NDA 21-606 efficacy",
    "supplement (submissions June 18, 2015 to May 20, 2016; reviewers S.W.",
    "Johnny Lau, Lian Ma, Nitin Mehrotra, Jayabharathi Vaidyanathan; signed",
    "September 19, 2016; Reference ID 3987877). Section 3.2.1 Applicant's",
    "Population PK Analysis, Table 6 (PDF p. 15). Drugs@FDA lists the review",
    "under NDA 020819 (ZEMPLAR injection, originally approved April 17, 1998).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/29_21606%20paricalcitol%20clinpharm%20prea.pdf",
    sep = " "
  )
  vignette <- "FDA_2016_paricalcitol"
  units <- list(time = "day", dosing = "ug", concentration = "ng/mL")
  dosing <- c("depot")

  compartmentData <- list(
    depot = list(
      analyte = "paricalcitol",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "paricalcitol",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "paricalcitol",
      units = "ug",
      specimen = "tissue",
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
        "Power covariate on CL/F (exponent 0.75, fixed) and V2/F (exponent",
        "1.00, fixed), normalized to 46 kg. The 46 kg reference is the median",
        "weight of the pooled analysis population (Table 5) and is pinned by",
        "the review's statement that a 10 kg increase raises CL/F by 15.9% and",
        "V2/F by 21.7%: (56/46)^0.75 = 1.159 and (56/46)^1 = 1.217.",
        sep = " "
      ),
      source_name = "WTKG"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Multiplicative factor 1.52 on V2/F for females (Table 6 'SEX on",
        "V2/F'); the review states V2/F = 22.9 L for males and 34.8 L for",
        "females (22.9 x 1.52 = 34.8).",
        sep = " "
      ),
      source_name = "SEX"
    ),
    STUDY_M11612 = list(
      description = "Study M11-612 indicator (1 = M11-612, CKD Stage 5 on dialysis; 0 = M10-149, CKD Stages 3 and 4)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study M10-149)",
      notes = paste(
        "Selects the study-specific proportional residual error (Table 6:",
        "0.204 for M10-149, 0.533 for M11-612). M10-149 contributed serial",
        "single-dose profiles (Part 1) and sparse samples (Part 2); M11-612",
        "contributed sparse samples only.",
        sep = " "
      ),
      source_name = "study"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in the sponsor's covariate analysis (review Section 3.2.1) and not retained."
    ),
    RACE_WHITE = list(
      description = "White race indicator (white vs other race)",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the sponsor's covariate analysis (review Section 3.2.1) and not retained."
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened in the sponsor's covariate analysis (review Section 3.2.1) and not retained."
    ),
    CREAT = list(
      description = "Baseline serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened in the sponsor's covariate analysis (review Section 3.2.1) and not retained."
    ),
    PARATHYROID_HORMONE = list(
      description = "Baseline intact parathyroid hormone (iPTH)",
      units = "pg/mL",
      type = "continuous",
      notes = "Screened in the sponsor's covariate analysis (review Section 3.2.1) and not retained."
    ),
    PHOS = list(
      description = "Baseline serum phosphorus",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened in the sponsor's covariate analysis (review Section 3.2.1) and not retained."
    ),
    AST = list(
      description = "Baseline aspartate aminotransferase (GOT/AST)",
      units = "U/L",
      type = "continuous",
      notes = "Screened in the sponsor's covariate analysis (review Section 3.2.1) and not retained."
    ),
    ALT = list(
      description = "Baseline alanine aminotransferase (GPT/ALT)",
      units = "U/L",
      type = "continuous",
      notes = "Screened in the sponsor's covariate analysis (review Section 3.2.1) and not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 56L,
    n_studies = 2L,
    age_range = "10-17 years (mean 13.8, median 14)",
    weight_range = "27-108 kg (mean 48.6, median 46)",
    sex_female_pct = 37.5,
    race_ethnicity = c(
      White = 78.6,
      Black = 5.4,
      Asian = 7.1,
      `American Indian/Alaska Native` = 3.6,
      Other = 5.4
    ),
    disease_state = paste(
      "Secondary hyperparathyroidism in chronic kidney disease: Stages 3 and 4",
      "(Study M10-149, N = 43) or Stage 5 on hemodialysis or peritoneal",
      "dialysis (Study M11-612, N = 13)."
    ),
    dose_range = paste(
      "Oral paricalcitol capsules (1 and 2 ug strengths): single 3 ug dose",
      "(M10-149 Part 1) then 1 ug three times weekly for 24 weeks (M10-149",
      "Part 2); starting dose baseline iPTH (pg/mL)/120 ug three times weekly,",
      "titrated up to 16 ug, for 12 weeks (M11-612)."
    ),
    regions = "Multicenter (not stated in the review)",
    notes = paste(
      "Demographics from review Table 5 (sponsor's PKPD report of Study",
      "11612, Table 1). Baseline iPTH median 132 pg/mL (M10-149) and 833 pg/mL",
      "(M11-612). CKD stage and baseline serum calcium were also screened as",
      "covariates and not retained (no canonical covariate column for either,",
      "so they are recorded here rather than in covariatesDataExcluded)."
    )
  )

  ini({
    # Structural parameters (review Table 6, PDF p. 15); typical 46 kg male
    lka <- fixed(log(14.7)); label("Absorption rate constant ka (1/day)") # Table 6 'Ka (1/day)' = 14.7 (fixed; footnote b: determined from Study M10-149 data)
    lcl <- log(19.1); label("Apparent clearance CL/F (L/day)") # Table 6 'CL/F (L/day)' = 19.1 (SEE 1.43)
    lvc <- log(22.9); label("Apparent central volume V2/F, male (L)") # Table 6 'V2/F (L)' = 22.9 (SEE 1.29)
    lq <- log(11.1); label("Apparent intercompartmental clearance Q/F (L/day)") # Table 6 'Q/F (L/day)' = 11.1 (SEE 1.87)
    lvp <- log(182); label("Apparent peripheral volume V3/F (L)") # Table 6 'V3/F' = 182 (SEE 63.0)

    # Covariate effects (Table 6)
    cov_sexf_vc <- 1.52; label("Multiplicative factor on V2/F for females (unitless)") # Table 6 'SEX on V2/F' = 1.52 (SEE 0.161)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Table 6 'WTKG on CL/F' = 0.750 (fixed)
    cov_wt_vc <- fixed(1.00); label("Allometric exponent of body weight on V2/F (unitless)") # Table 6 'WTKG on V2/F' = 1.00 (fixed)

    # Inter-individual variability (Table 6, variance with %CV in parentheses)
    etalcl ~ 0.115 # Table 6 'IIV on CL' = 0.115 (34.9 %CV)

    # Residual error (Table 6); read as proportional SDs
    propSd_Cc_study10149 <- 0.204; label("Proportional residual SD, Study M10-149 (fraction)") # Table 6 'Proportional Error Term M10-149' = 0.204 (SEE 0.025)
    propSd_Cc_study11612 <- 0.533; label("Proportional residual SD, Study M11-612 (fraction)") # Table 6 'Proportional Error Term M11-612' = 0.533 (SEE 0.118)
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 46)^cov_wt_cl
    vc <- exp(lvc) * (WT / 46)^cov_wt_vc * cov_sexf_vc^SEXF
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ug / L = ng/mL
    Cc <- central / vc

    propSd <- propSd_Cc_study10149 * (1 - STUDY_M11612) + propSd_Cc_study11612 * STUDY_M11612
    Cc ~ prop(propSd)
  })
}
