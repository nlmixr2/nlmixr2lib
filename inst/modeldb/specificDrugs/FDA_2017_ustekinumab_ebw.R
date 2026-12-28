FDA_2017_ustekinumab_ebw <- function() {
  description <- paste(
    "One-compartment subcutaneous population PK model with first-order",
    "absorption and linear elimination for ustekinumab in pooled adult and",
    "adolescent patients with moderate-to-severe plaque psoriasis (N = 2047:",
    "C0743T08, C0743T09, and CNTO1275PSO3006/CADMUS), fitted by the Applicant",
    "(Janssen Biotech, Inc.) and reported in the FDA Clinical Pharmacology",
    "Review for BLA 125261 Supplement 138 (2017-10-13). Final Estimated Body",
    "Weight (EBW) model (Table 14, p. 21) with estimated allometric weight",
    "exponents (0.988 on CL/F, 0.784 on V/F about 88 kg), anti-drug antibody",
    "and diabetes mellitus effects on CL/F, and study/assay-stratified relative",
    "bioavailability (F1 = 0.654 for BioVeris studies C0743T08/C0743T09 vs",
    "F1 = 1 reference for MSD study CADMUS) and combined residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research",
    "(CDER), Office of Clinical Pharmacology. Clinical Pharmacology Review:",
    "BLA 125261 Supplement 138 (STELARA, ustekinumab; adolescent plaque",
    "psoriasis, 12 to <18 years), Reference ID 4139334, signed August 15, 2017,",
    "decision date October 13, 2017. Applicant (Janssen Biotech, Inc.)",
    "Population PK Report, Final EBW Model (Table 14, p. 21).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/203_125261%20ustekinumab%20clinpharm%20prea.pdf",
    sep = " "
  )
  vignette <- "FDA_2017_ustekinumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot")

  compartmentData <- list(
    depot = list(
      analyte = "ustekinumab",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ustekinumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric power scaling about an 88 kg reference weight (p. 20):",
        "CL/F = TVCL * (WT/88)^0.988 and V/F = TVV * (WT/88)^0.784 in the Final",
        "EBW model (Table 14, p. 21). Pooled median 88.4 kg (range 32.0-195 kg);",
        "adolescent CADMUS median 61.6 kg (range 32.0-174 kg), adult median",
        "89.8 kg (range 37.4-195 kg) (Table 12, p. 20)."
      ),
      source_name = "WGT"
    ),
    ADA_POS = list(
      description = "Anti-drug antibody (immune response) positive status indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA-negative / immune response negative)",
      notes = paste(
        "Source name IRPO (Table 14, p. 21; Table 11 'Immune Response Positive',",
        "EIA method). Multiplicative linear-deviation effect on CL/F:",
        "(1 + 0.724 * ADA_POS), giving 72.4% higher CL/F in ADA-positive",
        "subjects (p. 21). Pooled prevalence 3.1% (64/2047: 4.6% in C0743T08,",
        "2.3% in C0743T09, 1.8% [2/110] in CADMUS; Table 11, p. 19)."
      ),
      source_name = "IRPO"
    ),
    DIS_DIAB = list(
      description = "History of diabetes mellitus comorbidity indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no history of diabetes mellitus)",
      notes = paste(
        "Source name DIAB (Table 14, p. 21; Table 11 'History of Diabetes",
        "Mellitus'). Multiplicative linear-deviation effect on CL/F:",
        "(1 + 0.201 * DIS_DIAB), giving 20.1% higher CL/F in subjects with",
        "diabetes mellitus (p. 21). Pooled prevalence 10.1% (206/2047: 11.5% in",
        "C0743T08, 10.1% in C0743T09, 0% [0/110] in CADMUS; Table 11, p. 19)."
      ),
      source_name = "DIAB"
    ),
    STUDY_T08_T09 = list(
      description = "Adult Phase 3 studies C0743T08/C0743T09 (BioVeris ECLIA) vs adolescent CADMUS (MSD ECLIA) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Study CNTO1275PSO3006 / CADMUS, MSD ECLIA platform; F1 = 1)",
      notes = paste(
        "1 = adult Phase 3 studies C0743T08 (PHOENIX 1) or C0743T09 (PHOENIX 2)",
        "assayed on the discontinued BioVeris ECLIA platform; 0 = adolescent",
        "Phase 3 study CNTO1275PSO3006 (CADMUS) assayed on the current MSD",
        "ECLIA platform. Selects both relative bioavailability (F1 = 0.654 for",
        "T08/T09 vs F1 = 1 for CADMUS; TH 10) and study-stratified combined",
        "residual error (TH 4/6 vs TH 5/7). Assay platform is 100% confounded",
        "with study and age population (FDA reviewer comment, p. 23). Set",
        "STUDY_T08_T09 = 0 to simulate exposures on the current MSD ECLIA scale",
        "(as in Figure 5, p. 16)."
      ),
      source_name = "T08/T09"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      notes = "Screened in SCM (p. 20; pooled median 45.0 y, range 12.0-84.0 y, Table 12) but not retained in final EBW model."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in SCM (p. 20; 32.5% female overall, Table 11) but not retained in final EBW model."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (MDRD eGFR) / creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = "eGFR screened in SCM (p. 20; pooled median eGFR 89.2 mL/min, CrCL 120 mL/min, Table 12) but not retained in final EBW model."
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened in SCM (p. 20; pooled median 4.40 g/dL, range 2.60-5.50 g/dL, Table 12) but not retained in final EBW model."
    ),
    ALP = list(
      description = "Baseline serum alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      notes = "Screened in SCM (p. 20; pooled median 78.0 U/L, range 23.0-461 U/L, Table 12) but not retained in final EBW model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2047L,
    n_studies = 3L,
    n_observations = 10612L,
    age_range = "12.0-84.0 years",
    age_median = "45.0 years",
    weight_range = "32.0-195 kg",
    weight_median = "88.4 kg",
    sex_female_pct = 32.5,
    race_ethnicity = c(White = 92.4, Black = 2.0, Asian = 3.4, Other = 2.2),
    disease_state = "Moderate-to-severe chronic plaque psoriasis (1937 adults and 110 adolescents)",
    dose_range = paste(
      "Adults (C0743T08, C0743T09): 45 or 90 mg SC at Weeks 0 and 4, then",
      "q12w; Adolescents (CNTO1275PSO3006/CADMUS): 0.375 or 0.75 mg/kg",
      "(<=60 kg) or 22.5, 45, or 90 mg SC at Weeks 0 and 4, then q12w"
    ),
    immunogenicity = "3.1% ADA-positive (64/2047 by EIA: 4.6% C0743T08, 2.3% C0743T09, 1.8% CADMUS)",
    diabetes_mellitus = "10.1% with history of diabetes mellitus (206/2047: 11.5% C0743T08, 10.1% C0743T09, 0% CADMUS)",
    renal_function = "Median CrCL 120 mL/min (range 33.1-371); median MDRD eGFR 89.2 mL/min (range 29.2-271)",
    notes = paste(
      "Baseline demographics from FDA Clinical Pharmacology Review (BLA 125261",
      "SUPPL-138, 2017-10-13), Tables 10-12 (pp. 18-20). Pooled Phase 3 studies",
      "C0743T08 (N = 739 adults), C0743T09 (N = 1198 adults), and",
      "CNTO1275PSO3006/CADMUS (N = 110 adolescents); 10,612 non-BQL observations",
      "and 13,068 total records fitted with NONMEM M3 BQL handling by the",
      "Applicant (Janssen Biotech, Inc.). Used by the FDA reviewer for the",
      "independent bridging simulation in Figure 5 (p. 16, p. 24). Race and",
      "baseline PASI score were also screened in SCM (p. 20) and not retained."
    )
  )

  ini({
    # Structural PK parameters at 88 kg reference weight (CADMUS / MSD ECLIA F1 = 1 scale)
    lcl <- log(0.323); label("Apparent clearance at 88 kg reference weight (L/day)")               # Table 14 (p. 21): TH 1 CL/F = 0.323 L/day (RSE 4.98%)
    lvc <- log(10.2);  label("Apparent central volume of distribution at 88 kg reference weight (L)") # Table 14 (p. 21): TH 2 V/F = 10.2 L (RSE 5.02%)
    lka <- log(0.264); label("First-order subcutaneous absorption rate constant (1/day)")          # Table 14 (p. 21): TH 3 KA = 0.264 1/day (RSE 12.5%)

    # Estimated allometric body weight exponents (p. 20 equations; Table 14)
    cov_wt_cl <- 0.988; label("Allometric body weight exponent on CL/F (unitless)")                  # Table 14 (p. 21): TH 8 WGT on CL/F = 0.988 (RSE 4.53%)
    cov_wt_vc <- 0.784; label("Allometric body weight exponent on V/F (unitless)")                   # Table 14 (p. 21): TH 9 WGT on V/F = 0.784 (RSE 5.57%)

    # Study/assay relative bioavailability adjustment (BioVeris T08/T09 vs MSD CADMUS)
    lfdepot_t08_t09 <- log(0.654); label("Relative bioavailability for studies C0743T08/C0743T09 vs CADMUS (fraction)") # Table 14 (p. 21): TH 10 Assay bias (F1, T08/T09) = 0.654 (RSE 4.68%)

    # Covariate effects on CL/F (multiplicative linear-deviation form; p. 21 text and Table 14)
    cov_ada_pos_cl  <- 0.724; label("Fractional change in CL/F for anti-drug antibody positive status (unitless)") # Table 14 (p. 21): TH 11 IRPO on CL/F = 0.724 (RSE 13.4%; 72.4% higher CL/F)
    cov_dis_diab_cl <- 0.201; label("Fractional change in CL/F for history of diabetes mellitus (unitless)")       # Table 14 (p. 21): TH 12 DIAB on CL/F = 0.201 (RSE 17.3%; 20.1% higher CL/F)

    # Between-subject variability: log-normal variance = log(CV^2 + 1)
    etalcl ~ 0.167486  # Table 14 (p. 21): IIV CL/F = 42.7% CV (RSE 7.86%, shrinkage 5.72%); log(0.427^2 + 1)
    etalvc ~ 0.093462  # Table 14 (p. 21): IIV V/F = 31.3% CV (RSE 15.5%, shrinkage 29.3%); log(0.313^2 + 1)

    # Study-stratified combined residual error SDs (Table 14: EPS1 variance = 1 FIX)
    propSd_Cc_t08_t09 <- 0.313;         label("Proportional residual SD for studies C0743T08/C0743T09 (fraction)") # Table 14 (p. 21): TH 4 Prop error (T08/T09) = 0.313 (RSE 2.1%)
    propSd_Cc_cadmus  <- 0.319;         label("Proportional residual SD for study CADMUS (fraction)")              # Table 14 (p. 21): TH 5 Prop error (CADMUS) = 0.319 (RSE 13.1%)
    addSd_Cc_t08_t09  <- fixed(0.0001); label("Additive residual SD for studies C0743T08/C0743T09 (ug/mL)")        # Table 14 (p. 21): TH 6 Add error (T08/T09) = 0.0001 FIX
    addSd_Cc_cadmus   <- fixed(0.0001); label("Additive residual SD for study CADMUS (ug/mL)")                     # Table 14 (p. 21): TH 7 Add error (CADMUS) = 0.0001 FIX
  })

  model({
    # 1. Derived covariate scaling terms
    wt_cl <- (WT / 88)^cov_wt_cl
    wt_vc <- (WT / 88)^cov_wt_vc
    ada_cl <- 1 + cov_ada_pos_cl * ADA_POS
    diab_cl <- 1 + cov_dis_diab_cl * DIS_DIAB

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl) * wt_cl * ada_cl * diab_cl
    vc <- exp(lvc + etalvc) * wt_vc
    ka <- exp(lka)
    fdepot <- (1 - STUDY_T08_T09) + exp(lfdepot_t08_t09) * STUDY_T08_T09

    # 3. Micro-constant
    kel <- cl / vc

    # 4. ODE system (one-compartment SC model with first-order absorption)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 5. Relative bioavailability (assay bias factor for T08/T09 BioVeris vs CADMUS MSD)
    f(depot) <- fdepot

    # 6. Observation (mg / L = ug/mL) and study-stratified combined residual error
    Cc <- central / vc
    propSd <- propSd_Cc_t08_t09 * STUDY_T08_T09 + propSd_Cc_cadmus * (1 - STUDY_T08_T09)
    addSd  <- addSd_Cc_t08_t09  * STUDY_T08_T09 + addSd_Cc_cadmus  * (1 - STUDY_T08_T09)
    Cc ~ prop(propSd) + add(addSd)
  })
}
