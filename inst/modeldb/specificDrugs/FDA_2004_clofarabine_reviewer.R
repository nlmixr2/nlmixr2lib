FDA_2004_clofarabine_reviewer <- function() {
  description <- "Two-compartment population PK model with zero-order (IV infusion) input and first-order elimination for intravenous clofarabine (Clolar) in children and adolescents (2-19 years) with relapsed or refractory acute lymphoblastic or acute myelogenous leukaemia (FDA pharmacometrics reviewer's final model: the sponsor's model refitted without the white-blood-cell-count effect on the central volume, on 30 patients after excluding two outliers; FDA Clinical Pharmacology and Biopharmaceutics Review of NDA 21-673, Appendix C Table PM3 and Table IV). Body weight scales all four structural parameters allometrically about a 40 kg reference (fixed exponents 0.75 on CL and Q, 1 on V1 and V2). IIV on CL, V1, Q and V2; combined proportional and (fixed, negligible) additive residual error."
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clolar (clofarabine) injection, NDA 21-673 (ORIG-1; Genzyme / Ilex",
    "Oncology), pediatric indication relapsed or refractory acute lymphoblastic",
    "leukemia: Clinical Pharmacology and Biopharmaceutics Review (primary",
    "reviewer R. Ramchandani; team leaders J. Gobburu and B. Booth), Appendix C",
    "Pharmacometrics Review, Agency's Analysis I, Table PM3 'Parameter",
    "estimates, including variance, for PK model with and without WBC counts",
    "(30 patients)', model excluding WBC (review p. 87), restated in Table IV",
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
      notes = "Allometric power effect on all four structural parameters about a 40 kg reference: (WT/40)^0.75 on CL and Q, (WT/40)^1.00 on V1 and V2 (Table PM3 model excluding WBC, review p. 87; Table IV, p. 14). Weight was included a priori and the exponents carry no standard error, so they are fixed. BSA and age in place of weight gave larger OFV (Table PM1).",
      source_name = "Weight"
    )
  )

  covariatesDataExcluded <- list(
    WBC = list(
      description = "Baseline total white blood cell count",
      units = "10^9 cells/L",
      type = "continuous",
      notes = "The sponsor's final model scaled V1 by (WBC/10)^0.128 (FDA_2004_clofarabine_sponsor). The reviewer refitted with and without that term on 30 patients (Table PM3, p. 87): the V1 variance did not fall with WBC in the model (56% vs 57%), there was no physiological rationale, and the association rested on one outlying patient, so the reviewer's final model omits it (Agency's Analysis I; Conclusions)."
    ),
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
    n_subjects = 30L,
    n_studies = 3L,
    age_range = "2-19 years (40-patient PK population)",
    weight_range = "14.1-129.8 kg in the 28 phase 2 patients with PK listed in the review's study synopses (CLO-212, CLO-222)",
    sex_female_pct = round(19 / 40 * 100, 1),
    race_ethnicity = "Phase 2 PK patients listed in the review: Caucasian, Black, Hispanic, Asian and Other",
    disease_state = "Children and adolescents with relapsed or refractory acute lymphoblastic leukaemia (ALL) or acute myelogenous leukaemia (AML)",
    dose_range = "Clofarabine 11.25-70 mg/m^2/day as a 1-3 h IV infusion daily x 5 days (phase 1 ID99-383) or 52 mg/m^2/day as a 2 h IV infusion daily x 5 days (phase 2 CLO-212, CLO-222), every 2-6 weeks",
    regions = "United States (multi-centre)",
    notes = "Pooled from ID99-383 (12 patients with sparse PK: pre-dose, end of infusion, +1 h, 24 h), CLO-212 (14 ALL patients) and CLO-222 (14 AML patients; rich sampling on days 1 and 5 at 0, 2, 3, 4, 5, 10 and 24 h). Of the 40 patients with PK (21 male, 19 female), 8 lacked covariate values, leaving 32 in the sponsor's model-building dataset (Appendix C, Methods). The FDA reviewer further excluded patient 103 (extremely high baseline WBC count) and patient 205 (a single post-dose concentration and an outlying ETA(CL)), giving the 30-patient dataset of this refit (Agency's Analysis, 'Dataset modification'). NONMEM (Visual Fortran 6.5)."
  )

  ini({
    lcl <- log(32.5)
    label("Clearance CL for a 40 kg patient (L/h)") # Table PM3 (p. 87), model excluding WBC: CL = 32.5 x (Wt/40)^0.75; Table IV (p. 14) 32.5 L/hr
    lvc <- log(76.3)
    label("Central volume V1 for a 40 kg patient (L)") # Table PM3 (p. 87), model excluding WBC: V1 = 76.3 x (Wt/40)^1.0; Table IV 76.3 L
    lq <- log(25.3)
    label("Intercompartmental clearance Q2 for a 40 kg patient (L/h)") # Table PM3 (p. 87), model excluding WBC: Q2 = 25.3 x (Wt/40)^0.75; Table IV 25.3 L/hr
    lvp <- log(103)
    label("Peripheral volume V2 for a 40 kg patient (L)") # Table PM3 (p. 87), model excluding WBC: V2 = 103 x (Wt/40)^1.0; Table IV 103 L

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of (WT/40) on CL (unitless)") # Table PM3 / Table IV: exponent 0.75, carried fixed from the sponsor's model
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of (WT/40) on V1 (unitless)") # Table PM3 / Table IV: exponent 1.0, fixed
    cov_wt_q <- fixed(0.75)
    label("Allometric exponent of (WT/40) on Q2 (unitless)") # Table PM3 / Table IV: exponent 0.75, fixed
    cov_wt_vp <- fixed(1)
    label("Allometric exponent of (WT/40) on V2 (unitless)") # Table PM3 / Table IV: exponent 1.0, fixed

    # Log-normal IIV. Table PM3 prints 'Population Variance [%]' in the same
    # convention as the sponsor's Table PM2 (exact log-normal CV), so
    # omega^2 = log(1 + CV^2).
    etalcl ~ 0.03922 # Table PM3 (p. 87), model excluding WBC: CL 20%; Table IV BSV 20%; log(1 + 0.20^2)
    etalvc ~ 0.28134 # Table PM3 (p. 87), model excluding WBC: V1 57%; Table IV BSV 57%; log(1 + 0.57^2)
    etalq ~ 0.02225 # Table PM3 (p. 87), model excluding WBC: Q2 15%; Table IV BSV 15%; log(1 + 0.15^2)
    etalvp ~ 0.12831 # Table PM3 (p. 87), model excluding WBC: V2 37%; Table IV BSV 37%; log(1 + 0.37^2)

    propSd <- 0.26458
    label("Proportional residual error SD (fraction)") # Table PM3 (p. 87), model excluding WBC: 'ERR 7%' read as the proportional residual variance 0.07 (see vignette); sqrt(0.07)
    addSd <- fixed(0.00316)
    label("Additive residual error SD (ng/mL)") # Not printed for the refit; the sponsor's fixed additive variance 0.00001 (Table PM2 footnote, p. 83) carried, sqrt(0.00001)
  })
  model({
    cl <- exp(lcl + etalcl) * (WT / 40)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 40)^cov_wt_vc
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
