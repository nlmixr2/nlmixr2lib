FDA_2004_clofarabine_sponsor <- function() {
  description <- "Two-compartment population PK model with zero-order (IV infusion) input and first-order elimination for intravenous clofarabine (Clolar) in children and adolescents (2-19 years) with relapsed or refractory acute lymphoblastic or acute myelogenous leukaemia (sponsor's final model as summarised in the FDA Clinical Pharmacology and Biopharmaceutics Review of NDA 21-673, Pharmacometrics Review Appendix C, Table PM2 'Final model'; 32 patients). Body weight scales all four structural parameters allometrically about a 40 kg reference (fixed exponents 0.75 on CL and Q, 1 on V1 and V2), and baseline white blood cell count scales the central volume as a power function about 10 x 10^3/uL (exponent 0.128). IIV on CL, V1, Q and V2; combined proportional and (fixed, negligible) additive residual error. The FDA reviewer refitted this model without the WBC term (see FDA_2004_clofarabine_reviewer)."
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clolar (clofarabine) injection, NDA 21-673 (ORIG-1; Genzyme / Ilex",
    "Oncology), pediatric indication relapsed or refractory acute lymphoblastic",
    "leukemia: Clinical Pharmacology and Biopharmaceutics Review (primary",
    "reviewer R. Ramchandani; team leaders J. Gobburu and B. Booth), Appendix C",
    "Pharmacometrics Review, Results I-II, Table PM2 'Final model summary for",
    "plasma clofarabine developed by the applicant' (review p. 83) and Table III",
    "(p. 14). Submissions dated 2003-10-03 to 2004-08-05; Drugs@FDA decision",
    "date 2004-12-28.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021673_clofarabine_Clolar-ClinPharmRev.pdf",
    sep = " "
  )
  vignette <- "FDA_2004_clofarabine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "clofarabine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "clofarabine",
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
      notes = "Allometric power effect on all four structural parameters about a 40 kg reference: (WT/40)^0.75 on CL and Q, (WT/40)^1.00 on V1 and V2 (Table PM2, review p. 83). Weight was included a priori and the exponents carry no standard error, so they are fixed. BSA and age in place of weight gave larger OFV (Table PM1).",
      source_name = "Weight"
    ),
    WBC = list(
      description = "Baseline total white blood cell count",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the central volume about 10 x 10^3 cells/uL (= 10 x 10^9 cells/L): (WBC/10)^0.128 (Table PM2, review p. 83). The covariate screen used baseline values (Appendix C, Results II); the sponsor's simulations also varied WBC within a cycle to mimic leukocyte depletion (review p. 14), so the column may be supplied as time-varying for that use. One patient (ID 103) had an extremely high baseline WBC count and was retained in this fit.",
      source_name = "WBCcount"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened on V1 (p < 0.05 at forward selection) and as a replacement size descriptor for weight (Table PM1); not retained (Appendix C, Results II)."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Tried in place of weight (Table PM1, OFV 3385 vs 3378); not retained."
    ),
    ALT = list(
      description = "Serum alanine aminotransferase (SGPT)",
      units = "U/L",
      type = "continuous",
      notes = "Screened on V1 and CL at forward selection; not retained (Appendix C, Results II)."
    ),
    TBILI = list(
      description = "Serum total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened on CL, V2 and Q2 at forward selection; not retained (Appendix C, Results II)."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Screened graphically; no effect (Appendix C, Results II; review Q.B19)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 32L,
    n_studies = 3L,
    age_range = "2-19 years (40-patient PK population)",
    weight_range = "14.1-129.8 kg in the 28 phase 2 patients with PK listed in the review's study synopses (CLO-212, CLO-222)",
    sex_female_pct = round(19 / 40 * 100, 1),
    race_ethnicity = "Phase 2 PK patients listed in the review: Caucasian, Black, Hispanic, Asian and Other",
    disease_state = "Children and adolescents with relapsed or refractory acute lymphoblastic leukaemia (ALL) or acute myelogenous leukaemia (AML)",
    dose_range = "Clofarabine 11.25-70 mg/m^2/day as a 1-3 h IV infusion daily x 5 days (phase 1 ID99-383) or 52 mg/m^2/day as a 2 h IV infusion daily x 5 days (phase 2 CLO-212, CLO-222), every 2-6 weeks",
    regions = "United States (multi-centre)",
    notes = "Pooled from ID99-383 (12 patients with sparse PK: pre-dose, end of infusion, +1 h, 24 h), CLO-212 (14 ALL patients) and CLO-222 (14 AML patients; rich sampling on days 1 and 5 at 0, 2, 3, 4, 5, 10 and 24 h). Of the 40 patients with PK (21 male, 19 female), 8 lacked covariate values, leaving 32 in the sponsor's model-building dataset (Appendix C, Methods). NONMEM, FOCE with interaction."
  )

  ini({
    lcl <- log(32.8)
    label("Clearance CL for a 40 kg patient (L/h)") # Table PM2 (p. 83): CL = 32.8 +/- 1.55 x (Weight/40 kg)^0.75; Table III (p. 14) 32.8 L/hr
    lvc <- log(115)
    label("Central volume V1 for a 40 kg patient with WBC 10 x 10^3/uL (L)") # Table PM2 (p. 83): V1 = 115 +/- 19.6 x (Weight/40 kg)^1.00 x (WBCcount / 10 x 10^3 per uL)^0.128
    lq <- log(20.5)
    label("Intercompartmental clearance Q2 for a 40 kg patient (L/h)") # Table PM2 (p. 83): Q2 = 20.5 +/- 3.39 x (Weight/40 kg)^0.75
    lvp <- log(94.5)
    label("Peripheral volume V2 for a 40 kg patient (L)") # Table PM2 (p. 83): V2 = 94.5 +/- 9.80 x (Weight/40 kg)^1.00

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of (WT/40) on CL (unitless)") # Table PM2 (p. 83): exponent 0.75, no SE (weight included a priori, Results I)
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of (WT/40) on V1 (unitless)") # Table PM2 (p. 83): exponent 1.00, no SE
    cov_wt_q <- fixed(0.75)
    label("Allometric exponent of (WT/40) on Q2 (unitless)") # Table PM2 (p. 83): exponent 0.75, no SE
    cov_wt_vp <- fixed(1)
    label("Allometric exponent of (WT/40) on V2 (unitless)") # Table PM2 (p. 83): exponent 1.00, no SE
    cov_wbc_vc <- 0.128
    label("Power exponent of (WBC/10) on V1 (unitless)") # Table PM2 (p. 83): exponent 0.128 +/- 0.0316

    # Log-normal IIV; Table PM2 prints the variability as a percentage. The
    # same table prints the residual variance as '0.0691 (27%)', i.e.
    # sqrt(exp(0.0691) - 1) = 26.7%, so the percentages are exact log-normal
    # CVs and omega^2 = log(1 + CV^2).
    etalcl ~ 0.07037 # Table PM2 (p. 83): CL population variance 27%; log(1 + 0.27^2)
    etalvc ~ 0.27277 # Table PM2 (p. 83): V1 population variance 56%; log(1 + 0.56^2)
    etalq ~ 0.07037 # Table PM2 (p. 83): Q2 population variance 27%; log(1 + 0.27^2)
    etalvp ~ 0.14159 # Table PM2 (p. 83): V2 population variance 39%; log(1 + 0.39^2)

    propSd <- 0.26287
    label("Proportional residual error SD (fraction)") # Table PM2 footnote (p. 83): 'Residual variance: Proportional, 0.0691 (27%)'; sqrt(0.0691)
    addSd <- fixed(0.00316)
    label("Additive residual error SD (ng/mL)") # Table PM2 footnote (p. 83): 'Additive, 0.00001 Fixed'; sqrt(0.00001)
  })
  model({
    cl <- exp(lcl + etalcl) * (WT / 40)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 40)^cov_wt_vc * (WBC / 10)^cov_wbc_vc
    q <- exp(lq + etalq) * (WT / 40)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / 40)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L x 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
