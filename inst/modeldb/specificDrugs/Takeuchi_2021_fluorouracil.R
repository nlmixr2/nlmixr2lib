Takeuchi_2021_fluorouracil <- function() {
  description <- "One-compartment population PK model with first-order absorption and an absorption lag time for fluorouracil (5-FU) formed from tegafur after a single oral dose of S-1 (tegafur / gimeracil / oteracil) in Japanese adults with solid tumours and Cockcroft-Gault creatinine clearance 15.9-108.8 mL/min (Takeuchi 2021, pooled with the 16 patients of Booka 2016). The model input is the S-1 dose expressed as tegafur (mg), so CL/F and V/F are apparent values per mg of tegafur. CL/F is linear in creatinine clearance with an additive increase for men, and the whole expression is proportional to body surface area; V/F is proportional to body surface area. This CL/F is the basis of the paper's refined S-1 dosage formula, recommended daily dose = target AUC x (14.5 + 0.301 x CLcr + 8.23 x SEX) x BSA."
  reference <- paste(
    "Takeuchi M, Imamura CK, Booka E, Takeuchi H, Mizukami T, Kawakami T,",
    "Funakoshi T, Wakuda K, Aoki Y, Hamamoto Y, Kitago M, Kawakubo H,",
    "Boku N, Tanigawara Y, Kitagawa Y. Prospective evaluation and",
    "refinement of an S-1 dosage formula based on renal function for",
    "clinical application. Cancer Sci. 2021;112(2):751-759.",
    "doi:10.1111/cas.14758 (PMCID PMC7894007).",
    "Parameter estimates are from Table 3 (final population PK model,",
    "46 patients). The earlier formula from the first 16 patients is",
    "modellib('Booka_2016_fluorouracil').",
    sep = " "
  )
  vignette <- "Takeuchi_2021_fluorouracil"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance estimated by the Cockcroft-Gault equation, raw mL/min (NOT BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters CL/F linearly with no centring: CL/F = (14.5 + 0.301 x CLcr + 8.23 x SEX) x BSA (Table 3, Eq. 1). Observed range 15.9-108.8 mL/min across the 46 pooled patients (Table 1). The paper cites Cockcroft and Gault without stating which body weight was used inside the equation.",
      source_name = "CLcr"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Multiplies the whole CL/F expression and V/F (per-m^2 parameters x BSA). Observed range 1.14-2.02 m^2 across the 46 pooled patients (Table 1). The BSA formula is not stated in the paper.",
      source_name = "BSA"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "female (SEXF = 1); men carry the additive CL/F increase",
      notes = "The paper codes SEX = 0 for female and 1 for male (Table 3, Eq. 1). Stored here as the canonical SEXF with SEX = 1 - SEXF, so the coefficient keeps its published sign: CL/F is 8.23 L/h/m^2 higher in men than in women with the same CLcr and BSA.",
      source_name = "SEX"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened on CL/F and not retained (Table S1, -2 log-likelihood difference 0.170)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened on CL/F and not retained (Table S1, -2 log-likelihood difference 0.004)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened on CL/F and not retained (Table S1, -2 log-likelihood difference 0.094)."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened on CL/F and not retained (Table S1, -2 log-likelihood difference 0.288)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened on CL/F and not retained (Table S1, -2 log-likelihood difference 1.748)."
    ),
    PRIOR_GAST = list(
      description = "History of gastrectomy",
      units = "(binary)",
      type = "binary",
      notes = "Screened on CL/F and not retained (Table S1, -2 log-likelihood difference 0.340)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tegafur", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "fluorouracil", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 46L,
    n_studies = 2L,
    age_range = "45-92 years",
    age_median = "65.5 years (Booka 2016 cohort, n = 16); 74.5 years (prospective cohort, n = 30)",
    weight_range = "30.2-87.0 kg",
    bsa_range = "1.14-2.02 m^2",
    sex_female_pct = 26.1,
    race_ethnicity = c(Asian = 100),
    disease_state = "Adults with solid tumours treated with S-1 monotherapy (22 gastric, 9 pancreatic, 6 oesophageal, 3 oesophagogastric, 3 lung, 2 biliary tract, 1 colorectal, 1 thymic; one patient with gastric and pancreatic cancer), ECOG PS 0-2; 21 of 46 had a history of gastrectomy and 23 received adjuvant therapy.",
    dose_range = "Single oral dose of S-1 after breakfast on day 1. Prospective cohort: daily dose 50-140 mg as tegafur from the Booka 2016 renal-function nomogram, given as half the daily dose (40-70 mg) when the daily dose was >= 80 mg and as the full daily dose (50 or 60 mg) when it was <= 60 mg. Booka 2016 cohort: 40-60 mg (about 40 mg/m^2).",
    regions = "Japan (7 institutions; UMIN000023880, plus the 3-institution Booka 2016 study)",
    renal_function = "Cockcroft-Gault CLcr 15.9-108.8 mL/min; prospective cohort median 51.4 (2 normal >= 80, 9 mild 60-79, 16 moderate 30-59, 3 severe < 30), Booka 2016 cohort median 63.0 (Table 1).",
    notes = "34 men and 12 women. Plasma 5-FU sampled pre-dose and 2, 4, 7, 12 and 24 h after the first dose (plus 1 h in the Booka 2016 cohort); UPLC-MS/MS assay. Phoenix NLME 7.0 with the first-order (FO) method; one-compartment model with first-order absorption and lag time. Three of 33 enrolled prospective patients were excluded (two dosing errors, one outlier with daily AUC 108.4 ng*h/mL)."
  )

  ini({
    # Structural parameters -- Table 3 and Eq. 1:
    # CL/F (L/h/m^2) = (14.5 + 0.301 x CLcr + 8.23 x SEX) x BSA, SEX 1 = male;
    # V/F (L/m^2) = 290 x BSA. Both expressions are in L/h and L once
    # multiplied by BSA (Eqs. 2-3: Dose/AUC = CL/F).
    lka <- log(0.548); label("First-order absorption rate constant Ka (1/h)") # Table 3: Ka 0.548 1/h
    lcl_nonrenal <- log(14.5); label("CLcr-independent (intercept) arm of CL/F per m^2 BSA in women (L/h/m^2)") # Table 3 / Eq. 1: intercept 14.5
    cov_crcl_cl_renal <- 0.301; label("Slope of CL/F per m^2 BSA on Cockcroft-Gault CLcr (L/h/m^2/(mL/min))") # Table 3 / Eq. 1: slope 0.301 x CLcr
    cov_sex_cl <- 8.23; label("Additive CL/F increase per m^2 BSA for men, applied as (1 - SEXF) (L/h/m^2)") # Table 3 / Eq. 1: 8.23 x SEX (0 female, 1 male)
    lvc <- log(290); label("Apparent volume of distribution V/F per m^2 BSA (L/m^2)") # Table 3: V/F 290 x BSA
    ltlag <- log(0.489); label("Absorption lag time Tlag (h)") # Table 3: Tlag 0.489 h

    # Inter-individual variability -- Table 3 'Interindividual variability
    # (as variance omega^2)', log-normal theta_j = theta x exp(eta_j) (Methods).
    etalka ~ 1.42 # Table 3: omega^2(Ka) 1.42
    etalvc ~ 0.638 # Table 3: omega^2(V/F) 0.638
    etalcl ~ 0.0714 # Table 3: omega^2(CL/F) 0.0714
    etaltlag ~ 2.94 # Table 3: omega^2(Tlag) 2.94

    # Residual error -- proportional, C = Cpred x (1 + eps) (Methods).
    propSd <- 0.373; label("Proportional residual error (fraction)") # Table 3: residual variability 37.3%
  })

  model({
    # 1. Individual parameters (apparent, per mg of tegafur dosed)
    ka <- exp(lka + etalka)
    cl <- (exp(lcl_nonrenal) + cov_crcl_cl_renal * CRCL + cov_sex_cl * (1 - SEXF)) *
      BSA * exp(etalcl)
    vc <- exp(lvc + etalvc) * BSA
    tlag <- exp(ltlag + etaltlag)

    # 2. Micro-constant
    kel <- cl / vc

    # 3. ODE system: the S-1 dose (mg tegafur) enters depot after the lag;
    #    the central state is the apparent 5-FU amount in tegafur-dose units.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    alag(depot) <- tlag

    # 4. Observation and error: mg / L x 1000 = ng/mL
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
