FDA_2017_daptomycin <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous daptomycin in pediatric",
    "patients aged 1 to 17 years with complicated skin and skin-structure",
    "infections (cSSSI) or other Gram-positive infections (sponsor study",
    "CUBI-PCS-106, reviewed in FDA NDA 21-572 S-055, 2017). Allometric body-weight",
    "scaling on all disposition parameters (estimated exponent 0.635 on CL; 1 on",
    "Vc and V2; 0.75 on Q, referenced to 70 kg). Total clearance is split into a",
    "fixed 40% non-renal arm and a fixed 60% renal arm that matures with",
    "postmenstrual age (Rhodin sigmoid, TM50 47.7 weeks, Hill 3.4); Vc carries",
    "a declining sigmoid of postmenstrual age (Hill -0.299, TM50 30 weeks).",
    "Correlated log-normal IIV on CL and Vc; combined proportional and additive",
    "residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and Research (CDER),",
    "Office of Clinical Pharmacology. Pediatric Clinical Pharmacology Review (PREA):",
    "NDA 21-572 / SUPPL-55, CUBICIN (daptomycin for injection) for complicated skin and",
    "skin structure infections in pediatric patients 1 to 17 years of age",
    "(sponsor: Cubist Pharmaceuticals LLC, a subsidiary of Merck & Co.).",
    "Reviewers: Sonia Pahwa, Dakshina M. Chilukuri, Seong H. Jang; signed 2016-11-15;",
    "supplement approval 2017-03-29. Reference ID: 4014194.",
    "Appendix 4.3 'Population PK model of daptomycin' (sponsor study CUBI-PCS-106),",
    "Table 2 'Final Population PK Parameters of Daptomycin' (review p. 72).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/95_21572s055-daptomycin-clinpharm-prea.pdf",
    sep = " "
  )
  vignette <- "FDA_2017_daptomycin"
  paper_specific_parameters <- c("page50_cl_renal", "tm50_vc")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "daptomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "daptomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling referenced to 70 kg on CL (estimated exponent 0.635), Vc and V2 (exponent 1) and CL2 (exponent 0.75) (review Appendix 4.3 Table 2, p. 72). The review lists 'Body weight at baseline in kg (WT)' among the covariates (p. 69). No weight summary of the 101-patient analysis set is printed.",
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "WEEKS, not the register default of months: both maturation functions are written in weeks (Table 2: PMA^3.4/(PMA^3.4 + 47.7^3.4) on the renal arm of CL and PMA^-0.299/(PMA^-0.299 + 30^-0.299) on Vc). The sponsor derived PMA from postnatal age as 'PMA = Age_year x 52 weeks/year + 40 weeks of pregnancy' (review p. 68), i.e. every child was taken as born at term; supply PAGE the same way. The studied children were 3 months to 17 years old (PMA about 53 to 924 weeks).",
      source_name = "PMA"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      notes = "Screened (review p. 69, 'Post-natal age in years (AGE)'); enters the final model only through the derived PMA (PAGE = AGE x 52 + 40 weeks)."
    ),
    CRCL = list(
      description = "Creatinine clearance (Schwartz GFR in mL/min/1.73 m^2 and Cockcroft-Gault CRCL)",
      units = "mL/min/1.73m^2",
      type = "continuous",
      notes = "Schwartz GFR and Cockcroft-Gault creatinine clearance were screened (review p. 69) but not retained; renal maturation is carried by the PMA sigmoid instead."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened as 'Sex (male = 1, female = 0)' (review p. 69); not retained."
    ),
    RACE_BLACK = list(
      description = "Black race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Race (1 = Caucasian, 2 = Black, 3 = Others) was screened (review p. 69). The previous model carried a race effect on CL; the updated base model dropped it ('block OMEGA between CL and Vc, no BSV V2 and without race effect on CL', p. 70), and the review states 'No race difference was identified in pediatric patients in Study CUBI-PCS-106' (Section 2.3.2.1)."
    ),
    DIS_CSSSI = list(
      description = "Complicated skin and skin-structure infection indicator",
      units = "(binary)",
      type = "binary",
      notes = "Infection (0 = other infections in the three Phase 1 studies; 1 = cSSSI in DAP-PEDS-07-03) and cSSSI type (major abscess, complicated cellulitis, other) were screened (review p. 69); no difference in PK was found between them (p. 72)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 101L,
    n_studies = 4L,
    n_observations = 514L,
    age_range = "3 months to 17 years (Table 1 age bands 1 to <2, 2-6, 7-11, 12-17 years; 17 patients were under 1 year)",
    weight_range = "Not reported in the review",
    disease_state = "Pediatric patients with complicated skin and skin-structure infections (cSSSI, Phase 4 study DAP-PEDS-07-03, n = 42) or with suspected or diagnosed Gram-positive infections receiving standard antibacterial therapy (Phase 1 studies DAP-PEDS-05-01 n = 24, DAP-PEDS-07-02 n = 12, DAP-PEDS-09-01 n = 23).",
    dose_range = "Single 4 mg/kg (0.5 h infusion; DAP-PEDS-05-01), single 8 or 10 mg/kg (1 h; DAP-PEDS-07-02), single 4 or 6 mg/kg (0.5 h; DAP-PEDS-09-01), and multiple once-daily 5, 7, 9 or 10 mg/kg by age group for up to 14 days (0.5 h for 7-17 years, 1 h for 1-6 years; DAP-PEDS-07-03).",
    regions = "Multinational (not detailed in the review)",
    notes = paste(
      "Review Appendix 4.3 Table 1 (p. 67): 50 patients 1 to <2 years (49.5%), 27 aged 2-6",
      "(26.7%), 10 aged 7-11 (9.9%), 14 aged 12-17 (13.9%). Sex, race and weight",
      "distributions of the analysis set are not printed in the review. Model fitted by",
      "the sponsor in Phoenix NLME v1.2 (FOCE-ELS) and reviewed as acceptable by the FDA",
      "Office of Clinical Pharmacology."
    )
  )

  ini({
    # Structural parameters: FDA review Appendix 4.3 Table 2 'Final Population PK
    # Parameters of Daptomycin' (review p. 72), column 'Final model'.
    lcl <- log(0.829); label("Total clearance CL of a 70-kg mature subject before the renal/non-renal split (L/h)") # Table 2, row 'CL (L/h)' = 0.829 x (WT/70)^0.635
    lvc <- log(16.7); label("Central volume Vc at 70 kg before the PMA factor (L)") # Table 2, row 'Vc (L)' = 16.7 x (WT/70) x (PMA^-0.299/(PMA^-0.299 + 30^-0.299))
    lvp <- log(3.53); label("Peripheral volume V2 at 70 kg (L)") # Table 2, row 'V2 (L)' = 3.53 x (WT/70)
    lq <- log(2.36); label("Intercompartmental clearance CL2 at 70 kg (L/h)") # Table 2, row 'CL2 (L/h)' = 2.36 x (WT/70)^0.75

    # Allometric exponents on WT/70. The CL exponent was estimated (review p. 70:
    # 'The estimated allometric scaling exponent, 0.635, was still close to the
    # typically fixed value of 0.75'); the others are the conventional values the
    # table prints without estimation.
    cov_wt_cl <- 0.635; label("Allometric exponent of WT/70 on CL (unitless)") # Table 2, row 'CL (L/h)' exponent 0.635; p. 70 'estimated allometric scaling exponent, 0.635'
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT/70 on Vc (unitless)") # Table 2, row 'Vc (L)' = 16.7 x (WT/70)
    cov_wt_vp <- fixed(1); label("Allometric exponent of WT/70 on V2 (unitless)") # Table 2, row 'V2 (L)' = 3.53 x (WT/70)
    cov_wt_q <- fixed(0.75); label("Allometric exponent of WT/70 on CL2 (unitless)") # Table 2, row 'CL2 (L/h)' = 2.36 x (WT/70)^0.75

    # Renal / non-renal split of CL. Table 2 note: 'the fractions of CLr and
    # CLnr were fixed at 0.6 and 0.4 of systemic clearance, respectively'
    # (p. 67: 'Fixed asymptotic fraction (0.60) of CLr reflected total urinary
    # excretion fraction of daptomycin observed in pediatric patients from 2 to 17
    # years of age'). The non-renal fraction is 1 - fe.
    fe <- fixed(0.6); label("Renal fraction of mature clearance (unitless)") # Table 2, rows 'CLr (L/h)' = 0.6 x CL x ... and 'CLnr (L/h)' = 0.4 x CL; note 'fixed at 0.6 and 0.4'

    # Rhodin sigmoid maturation of the renal arm, PMA in weeks. Fixed: p. 68 'the
    # gamma and maturation half-time included in CL were fixed at 3.4 and 47
    # weeks'; Table 2 prints the half-time as 47.7, which is used here.
    page50_cl_renal <- fixed(47.7); label("Postmenstrual age at half-maximal renal maturation of CL (week)") # Table 2, row 'CLr (L/h)' = 0.6 x CL x (PMA^3.4/(PMA^3.4 + 47.7^3.4))
    hill_cl <- fixed(3.4); label("Hill coefficient of renal maturation of CL (unitless)") # Table 2, row 'CLr (L/h)' exponent 3.4; p. 68 'gamma ... fixed at 3.4'

    # Declining sigmoid of PMA on Vc. The Hill coefficient was estimated (p. 68:
    # 'gamma ... included in Vc was estimated to be equal to -0.247' in the
    # previous model; -0.299 in the final model). The 30-week half-time is the
    # same round value in the previous and the final model while the coefficient
    # moved; the review does not state whether it was estimated, and it is
    # carried as fixed (see the vignette's Assumptions and deviations).
    hill_vc <- -0.299; label("Hill coefficient of the PMA factor on Vc (unitless)") # Table 2, row 'Vc (L)' exponent -0.299
    tm50_vc <- fixed(30); label("Postmenstrual age at the midpoint of the PMA factor on Vc (week)") # Table 2, row 'Vc (L)' term 30^-0.299; p. 67 previous-model equation 30^-0.247

    # IIV: Table 2 'BSV Vc (%)' = 33.0 and 'BSV CL (%)' = 28.3, with 'Correlation
    # between BSV Vc and BSV CL: 0.725' (p. 72); log-normal BSV per p. 68
    # (theta_i = theta_TV * exp(eta_i), MVN(0, Omega)). Percentages taken as the
    # log-normal CV, omega^2 = log(1 + CV^2): CL 0.07704, Vc 0.10337; covariance
    # 0.725 * sqrt(0.07704 * 0.10337) = 0.06470. BSV V2 and BSV CL2 '0 Fixed'
    # (no eta).
    etalcl + etalvc ~ c(
      0.07704,
      0.06470, 0.10337
    ) # Table 2 'BSV CL (%)' 28.3, 'BSV Vc (%)' 33.0, correlation 0.725

    # Residual error: y = yhat * (1 + eps1) + eps2 (p. 68).
    propSd <- 0.153; label("Proportional residual error (fraction)") # Table 2, row 'Error Prop (%)' = 15.3
    addSd <- 0.025; label("Additive residual error (mg/L)") # Table 2, row 'Error Additive (ug/mL)' = 0.025
  })
  model({
    # Covariate functions -- review Appendix 4.3 Table 2 (p. 72). PAGE in weeks.
    fmat_cl <- PAGE^hill_cl / (PAGE^hill_cl + page50_cl_renal^hill_cl)
    fmat_vc <- PAGE^hill_vc / (PAGE^hill_vc + tm50_vc^hill_vc)

    # CL = CLnr + CLr = 0.4 x CL + 0.6 x CL x fmat_cl (Table 2 rows 'CLnr' and
    # 'CLr'; previous-model form on p. 67: CL = 0.871 x (WT/70)^0.75 x (0.40 +
    # 0.60 x PMA^3.4/(47^3.4 + PMA^3.4))).
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * ((1 - fe) + fe * fmat_cl)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc * fmat_vc
    vp <- exp(lvp) * (WT / 70)^cov_wt_vp
    q <- exp(lq) * (WT / 70)^cov_wt_q

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L -> mg/L (= ug/mL).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
