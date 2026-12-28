FDA_2022_tecovirimat_iv <- function() {
  description <- "Two-compartment population PK model for intravenous tecovirimat (TPOXX Injection) in healthy adult subjects, fitted by the sponsor (SIGA Technologies) in FDA NDA 208627 SUPPL-7 (Table 14), with estimated body-weight allometric scaling about 84 kg, binary IV dose-level effects (>= 200 mg vs < 200 mg) on CL and Vp, and combined additive plus proportional residual error."
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and Research (CDER).",
    "TPOXX (tecovirimat), NDA 208627 SUPPL-7 (208627Orig1s007),",
    "Combined Cross-Discipline Team Leader, Clinical, Clinical Pharmacology, and Division Director Review",
    "(Multi-Discipline Review, Appendix 2 Section 3.3.1, Table 14),",
    "Approval Date May 18, 2022.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2025/208627Orig1s007.pdf.",
    "Related prior oral-only model: modellib('Leeds_2013_tecovirimat_human').",
    sep = " "
  )
  vignette <- "FDA_2022_tecovirimat"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "tecovirimat", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tecovirimat", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling about 84 kg with model-estimated exponents (0.96 on CL, 1.32 on CL2, 0.49 on V, 0.87 on V2) as reported in FDA NDA 208627 SUPPL-7 Table 14 (review p. 43). Note that in pediatric/adult dose-selection simulations (Sections 3.3.2 and 3.3.4.1), the Applicant and FDA review team substituted fixed theory-based allometric exponents (0.75 for CL/CL2, 1.0 for V/V2).",
      source_name = "BWt"
    ),
    DOSE = list(
      description = "Administered intravenous tecovirimat dose per administration",
      units = "mg",
      type = "continuous",
      notes = paste(
        "Used as a binary threshold indicator (DOSE >= 200 mg vs < 200 mg) per FDA NDA 208627 SUPPL-7 Table 14 (review p. 43). Doses >= 200 mg reduce typical CL by approximately 23% (12.8 vs 16.6 L/h) and typical V2 by approximately 41% (147.4 vs 250.8 L).",
        "Reference: < 200 mg.",
        sep = " "
      ),
      source_name = "Dose (mg BID)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 69L,
    n_studies = 2L,
    age_range = "20-62 years",
    weight_range = "51.7-117 kg",
    weight_mean = "84.7 kg (reference 84 kg)",
    sex_female_pct = 60.9,
    disease_state = "Healthy adult subjects",
    dose_range = "37.5-240 mg IV 6-h infusion (single doses of 37.5, 75, 150, or 200 mg; multiple doses of 240 mg BID for 7 days)",
    notes = "Sponsor-fitted (SIGA Technologies) original IV popPK model based on two Phase 1 healthy-volunteer trials: SIGA-246-IV-201 (N = 24 active; single 6-h IV infusions of 37.5, 75, 150, or 200 mg; n = 6 per cohort) and SIGA-246-IV-202 (N = 45 contributing IV PK; single 200 mg 6-h IV infusion and 240 mg BID 6-h IV infusion for 7 days). Baseline demographics from FDA NDA 208627 SUPPL-7 Table 16 (review p. 51) and Section 3.3.1 (review p. 42). Age, sex, and race/ethnicity were evaluated and not retained as covariates."
  )

  ini({
    # Structural PK parameters at WT = 84 kg -- FDA NDA 208627 SUPPL-7 Table 14 (review p. 43)
    lcl <- log(16.6)  ; label("Clearance for IV doses < 200 mg at WT = 84 kg (L/h)")                       # Table 14 row 'CL (L/h), < 200' = 16.6 (CV 8.1%)
    lq  <- log(17.5)  ; label("Inter-compartmental clearance CL2 at WT = 84 kg (L/h)")                     # Table 14 row 'CL2 (L/h), 37.5 - 240' = 17.5 (CV 4.8%)
    lvc <- log(52.3)  ; label("Central volume of distribution V at WT = 84 kg (L)")                        # Table 14 row 'V (L), 37.5 - 240' = 52.3 (CV 2.9%)
    lvp <- log(250.8) ; label("Peripheral volume of distribution V2 for IV doses < 200 mg at WT = 84 kg (L)") # Table 14 row 'V2 (L), < 200' = 250.8 (CV 13.8%)

    # Estimated body-weight allometric exponents -- Table 14 (review p. 43)
    cov_wt_cl <- 0.96 ; label("Allometric exponent of body weight on CL (unitless)")  # Table 14 CL formula: x [BWt/84]^0.96
    cov_wt_q  <- 1.32 ; label("Allometric exponent of body weight on CL2 (unitless)") # Table 14 CL2 formula: x [BWt/84]^1.32
    cov_wt_vc <- 0.49 ; label("Allometric exponent of body weight on V (unitless)")   # Table 14 V formula: x [BWt/84]^0.49
    cov_wt_vp <- 0.87 ; label("Allometric exponent of body weight on V2 (unitless)")  # Table 14 V2 formula: x [BWt/84]^0.87

    # Binary IV dose-level effects (>= 200 mg vs < 200 mg) -- Table 14 (review p. 43)
    cov_dose_cl <- log(12.8 / 16.6)   ; label("Log-additive effect of IV dose >= 200 mg on CL (unitless)") # Table 14 row 'CL (L/h), >= 200' = 12.8 vs 16.6 L/h (footnote a: ~23% less)
    cov_dose_vp <- log(147.4 / 250.8) ; label("Log-additive effect of IV dose >= 200 mg on V2 (unitless)") # Table 14 row 'V2 (L), >= 200' = 147.4 vs 250.8 L (footnote b: ~41% less)

    # Inter-individual variability -- Table 14 column 'Between Subject Variability (eta-Shrinkage)%'
    # Converted from %CV to log-normal variance via omega^2 = log((CV/100)^2 + 1)
    etalcl ~ 0.028822 # Table 14 BSV CL = 17.1% (eta-shrinkage 7.5%); log(0.171^2 + 1)
    etalq  ~ 0.100411 # Table 14 BSV CL2 = 32.5% (eta-shrinkage 13.9%); log(0.325^2 + 1)
    etalvc ~ 0.035831 # Table 14 BSV V = 19.1% (eta-shrinkage 17.6%); log(0.191^2 + 1)
    etalvp ~ 0.083988 # Table 14 BSV V2 = 29.6% (eta-shrinkage 13.0%); log(0.296^2 + 1)

    # Combined residual error -- Table 14 row 'Error Model' (review p. 43)
    addSd  <- 6.7   ; label("Additive residual error SD (ng/mL)")       # Table 14 Additive Error = 6.7 ng/mL
    propSd <- 0.166 ; label("Proportional residual error SD (fraction)") # Table 14 Proportional Error = 16.6%
  })

  model({
    # 1. Derived covariate terms
    dose_ge200 <- ifelse(DOSE >= 200, 1, 0)

    # 2. Individual PK parameters
    cl <- exp(lcl + cov_dose_cl * dose_ge200 + etalcl) * (WT / 84)^cov_wt_cl
    q  <- exp(lq + etalq) * (WT / 84)^cov_wt_q
    vc <- exp(lvc + etalvc) * (WT / 84)^cov_wt_vc
    vp <- exp(lvp + cov_dose_vp * dose_ge200 + etalvp) * (WT / 84)^cov_wt_vp

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment IV ODE system
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Observation (mg / L * 1000 = ng/mL) and residual error
    Cc <- central / vc * 1000
    Cc ~ add(addSd) + prop(propSd)
  })
}
