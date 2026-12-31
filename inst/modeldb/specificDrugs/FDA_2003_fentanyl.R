FDA_2003_fentanyl <- function() {
  description <- paste(
    "One-compartment population PK model for fentanyl after transdermal",
    "application (Duragesic) in pediatric patients aged 2-16 years with",
    "chronic pain, fitted in NONMEM by FDA Office of Clinical Pharmacology and",
    "Biopharmaceutics reviewers to the pooled sparse serum data of studies",
    "FEN-USA-87 and FEN-INT-24. Apparent clearance is linear in body surface",
    "area (CL/F = 10.8 + 13.5 * BSA, L/h) and apparent volume is linear in",
    "body weight (V/F = 36.2 + 10.4 * WT, L). The review prints only these",
    "two typical-value relationships: IIV, residual error and the transdermal",
    "input model are not reported, so the model is typical-value only and the",
    "patch is represented as a zero-order input at its nominal delivery rate",
    "(dose = rate * 72 h, given with rate = nominal ug/h), whose steady state",
    "is the reviewers' Css = (dosing rate) / (CL/F)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). NDA 19-813 Supplement 036 (Duragesic, fentanyl",
    "transdermal system; ALZA Corporation), Approval Package, approval date",
    "2003-05-20. Clinical Pharmacology and Biopharmaceutics Review (reviewer David",
    "Lee, with He Sun, Pharmacometrics; team leader Suresh Doddapaneni;",
    "signed 2003-05-14), section",
    "'Nonmem analysis', review pp. 10-12 (PDF pp. 146-148): CL/f and Vd/f",
    "relationships (PDF p. 147) and post hoc parameter table (PDF p. 147).",
    "Demographics: Medical Review Table 3 (review p. 25, PDF p. 67). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2003/019813_S036_DURAGESIC.pdf"
  )
  vignette <- "FDA_2003_fentanyl"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  dosing <- "central"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the apparent volume as a linear additive slope with no",
        "centring: V/F = 36.2 + 10.4 * WT (L). Fitted range: medical review",
        "Table 3 (PDF p. 67) gives 11-139 kg (median 31 kg)."
      ),
      source_name = "wt"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the apparent clearance as a linear additive slope with no",
        "centring: CL/F = 10.8 + 13.5 * BSA (L/h). The pooled analysis",
        "dataset computed BSA by the Haycock formula, BSA = 0.024265 *",
        "WT^0.5378 * HT^0.3964 (HT in cm; review p. 12, PDF p. 148). Fitted",
        "range: 0.5-2.4 m^2 (median 1.08 m^2; medical review Table 3)."
      ),
      source_name = "BSA"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Screened in the FDA NONMEM analysis; the reviewers report that the",
        "correlation of apparent CL with age was similar to that with BSA,",
        "and retained BSA because it 'produced more robust curve fitting'",
        "(review p. 11, PDF p. 147). No age coefficient is printed."
      )
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "fentanyl",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 273L,
    n_studies = 2L,
    studies = paste(
      "FEN-USA-87 (199 enrolled, aged 2 to <16 years) and FEN-INT-24 (53",
      "enrolled, aged 2-12 years); single-arm, open-label, dose-titration",
      "trials of Duragesic patches replaced every 72 h for 15 days, with",
      "five sparse serum samples per subject."
    ),
    age_range = "2-16 years",
    weight_range = "11-139 kg",
    weight_median = "31 kg",
    bsa_range = "0.5-2.4 m^2",
    bsa_median = "1.08 m^2",
    sex_female_pct = 41.5,
    race_ethnicity = c(White = 61.0, Hispanic = 18.3, Black = 17.0, Asian = 1.2, Other = 2.5),
    disease_state = paste(
      "Pediatric patients with chronic pain of malignant or nonmalignant",
      "origin requiring continuous opioid therapy (about 70% with malignancy)."
    ),
    dose_range = paste(
      "Transdermal fentanyl 12.5 (starting dose), 25, 50, 75 and 100 ug/h",
      "patches, titrated to pain control; patches applied every 72 h."
    ),
    regions = "Not stated (multi-center trials FEN-USA-87 and FEN-INT-24)",
    notes = paste(
      "The FDA reviewers' NONMEM post hoc table counts 273 subjects (56 aged",
      "2-5, 75 aged 6-10, 142 aged 11-16 years; review p. 11, PDF p. 147).",
      "The sponsor's pooled PK dataset used for its own linear mixed-effects",
      "analysis held 242 subjects and 886 evaluable serum concentrations",
      "(review p. 12, PDF p. 148); demographics above are from that dataset",
      "(medical review Table 3, PDF p. 67: weight 35 +/- 19 kg, BSA 1.12 +/-",
      "0.39 m^2, 141 male and 100 female, race White 147 / Hispanic 44 /",
      "Black 41 / Asian 3 / Other 6). The review does not reconcile the 273",
      "and 242 counts. Serum fentanyl was assayed by radioimmunoassay (LOQ",
      "0.1 ng/mL in FEN-INT-24)."
    )
  )

  ini({
    # Typical-value relationships, FDA Clin Pharm review p. 11 (PDF p. 147):
    #   Vd/f = 36.2 + 10.4*wt
    #   CL/f = 10.8 + 13.5*BSA
    lcl <- log(10.8); label("BSA-independent intercept of apparent clearance CL/F (L/h)") # FDA review p. 11 (PDF p. 147): 'CL/f = 10.8 + 13.5*BSA'
    cov_bsa_cl <- 13.5; label("Linear BSA slope on apparent clearance CL/F (L/h/m^2)") # FDA review p. 11 (PDF p. 147): 'CL/f = 10.8 + 13.5*BSA'
    lvc <- log(36.2); label("Weight-independent intercept of apparent volume V/F (L)") # FDA review p. 11 (PDF p. 147): 'Vd/f = 36.2 + 10.4*wt'
    cov_wt_vc <- 10.4; label("Linear WT slope on apparent volume V/F (L/kg)") # FDA review p. 11 (PDF p. 147): 'Vd/f = 36.2 + 10.4*wt'

    # Residual error is not reported in the review (the NONMEM appendix 6.4
    # listed in its table of contents is not part of the released package).
    propSd <- fixed(0); label("Proportional residual error; ZERO - not reported in source (fraction)") # not reported: FDA review prints no residual-error estimate
  })
  model({
    # Apparent clearance and volume (FDA review p. 11, PDF p. 147); both are
    # apparent (divided by the unknown transdermal bioavailability).
    cl <- exp(lcl) + cov_bsa_cl * BSA
    vc <- exp(lvc) + cov_wt_vc * WT

    kel <- cl / vc

    # The patch is dosed into central as a zero-order input at its nominal
    # delivery rate (for example amt = 25 * 72 ug with rate = 25 ug/h for a
    # 25 ug/h patch worn 72 h). Its steady state is the reviewers'
    # Css = (dosing rate) / (CL/f) (review p. 12, PDF p. 148, footnote 2).
    d/dt(central) <- -kel * central

    # ug / L = ng/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
