FDA_2010_fulvestrant <- function() {
  description <- "Two-compartment population PK model for intramuscular fulvestrant with first-order absorption and body-weight power effects on apparent clearance and central volume in postmenopausal women with ER-positive advanced breast cancer (FDA 2010 NDA 021344 SUPPL-12)"
  reference <- paste(
    "U.S. Food and Drug Administration (FDA). Clinical Pharmacology and",
    "Biopharmaceutics Review (including Pharmacometrics Review): FASLODEX",
    "(fulvestrant) injection, NDA 021344 SUPPL-12 (021344Orig1s012), approved",
    "September 9, 2010 (review signed August 18, 2010).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2010/021344Orig1s012.pdf",
    sep = " "
  )
  vignette <- "FDA_2010_fulvestrant"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot       = list(analyte = "fulvestrant", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "fulvestrant", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fulvestrant", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline body weight; power-scaled relative to 61 kg on CL/F and Vc/F (Pharmacometrics Review Section 3.1.4, p. 9).",
      source_name        = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description        = "Age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL/F and V1/F and not retained (Clinical Pharmacology Review Section 2.3.1, p. 9).",
      source_name        = "AGE"
    ),
    BMI = list(
      description        = "Body mass index",
      units              = "kg/m^2",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL/F and V1/F and not retained (Clinical Pharmacology Review Section 2.3.1, p. 9).",
      source_name        = "BMI"
    ),
    IBW = list(
      description        = "Ideal body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened on CL/F and V1/F and not retained (Clinical Pharmacology Review Section 2.3.1, p. 9).",
      source_name        = "IBW"
    ),
    RACE_JAPANESE = list(
      description        = "Japanese race indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (Caucasian)",
      notes              = "Screened between FINDER1 (Japanese) and FINDER2 (Caucasian) cohorts; no difference in CL/F or V1/F (Clinical Pharmacology Review Section 2.3.1, p. 9; Pharmacometrics Review Section 1.1.2).",
      source_name        = "Race"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 142L,
    n_studies      = 2L,
    weight_median  = "61 kg (reference weight in covariate model; Figure 7 spans approx. 40-115 kg)",
    sex_female_pct = 100,
    race_ethnicity = c(Japanese = 49.3, Caucasian = 50.7),
    disease_state  = "Postmenopausal women with estrogen receptor-positive (ER+) advanced breast cancer progressing or relapsing after previous endocrine therapy",
    dose_range     = "250 mg IM monthly; 250 mg + AD (500 mg Day 0, 250 mg Days 14 and 28, monthly); 500 mg + AD (500 mg Days 0, 14, and 28, monthly)",
    regions        = "Japan (FINDER1) and North America / Europe (FINDER2)",
    notes          = "Sparse PK dataset of 142 patients (788 observations) pooled from Phase 2 studies FINDER1 (D6997C00004 / 9238IL/0066, n = 70 Japanese) and FINDER2 (D6997C00006 / 8238IL/0068, n = 72 Caucasian); Pharmacometrics Review Table 2 (p. 6; PDF p. 177). Baseline age and weight summary tables for the 142-patient PK subset are not printed in the FDA review. Model fitted by the FDA pharmacometrics reviewer (Model 7 in Pharmacometrics Review Table 6, p. 10; also printed in Clinical Pharmacology Review Table 3, p. 9)."
  )

  ini({
    # Structural PK parameters -- reference values for a 61 kg patient
    # Clinical Pharmacology Review Table 3 (p. 9; PDF p. 167) and
    # Pharmacometrics Review Table 6, column 'model 7 (reviewer's final)' (p. 10; PDF p. 181)
    lka <- fixed(log(0.02)); label("First-order intramuscular absorption rate constant (1/h)") # Table 3 (PDF p. 167) & Table 6 Model 7 (PDF p. 181): Ka = 0.02 h^-1 (fixed)
    lcl <- log(30.7);        label("Apparent clearance at 61 kg body weight (L/h)")            # Table 3 (PDF p. 167) & Table 6 Model 7 (PDF p. 181): CL/F = 30.7 L/h
    lvc <- log(20400);       label("Apparent central volume at 61 kg body weight (L)")         # Table 3 (PDF p. 167) & Table 6 Model 7 (PDF p. 181): V1/F = 20400 L
    lq  <- log(29.6);        label("Apparent intercompartmental clearance (L/h)")              # Table 3 (PDF p. 167) & Table 6 Model 7 (PDF p. 181): Q = 29.6 L/h
    lvp <- fixed(log(35700)); label("Apparent peripheral volume of distribution (L)")          # Table 3 (PDF p. 167) & Table 6 Model 7 (PDF p. 181): V2/F = 35700 L; confirmed fixed in Reviewer Comment 3 (PDF p. 178)

    # Body-weight power exponents (reference weight 61 kg, Pharmacometrics Review Section 3.1.4, p. 9; PDF p. 180)
    cov_wt_cl <- 0.49; label("Body weight power exponent on apparent clearance (unitless)")      # Table 3 (PDF p. 167) & Table 6 Model 7 (PDF p. 181): CLWT = 0.49 (estimated)
    cov_wt_vc <- 1;    label("Body weight power exponent on apparent central volume (unitless)") # Table 3 (PDF p. 167): V1WT = 1; Table 5 & Table 6 Model 7 (PDF pp. 180-181): V2WT = 1 (estimated; cf. Model 8 where fixed)

    # Correlated inter-individual variability: omega^2 = log(CV^2 + 1), cov = r * sqrt(var_cl * var_vc)
    # Table 3 (PDF p. 167) & Table 6 Model 7 (PDF p. 181): IIV(CL/F) = 36.2% (var = 0.123140),
    # IIV(V1/F) = 37.8% (var = 0.133554), Corr(CL/F-V/F) = 96.4% (cov = 0.123627)
    etalcl + etalvc ~ c(0.123140, 0.123627, 0.133554) # Table 3 (PDF p. 167) & Table 6 Model 7 (PDF p. 181): IIV CL 36.2%, V1 37.8%, r = 0.964

    # Residual error (proportional per Pharmacometrics Review Section 2.1, p. 6; PDF p. 177)
    propSd <- 0.224; label("Proportional residual error (fraction)") # Table 3 (PDF p. 167) & Table 6 Model 7 (PDF p. 181): Residual error 22.4% CV
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 61)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 61)^cov_wt_vc
    q  <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Dose is in mg and volume in L -> central/vc is mg/L (= ug/mL); multiply by 1000 for ng/mL
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
