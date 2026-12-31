Pariser_2021_glycopyrronium_anticholinergic_ae <- function() {
  description <- paste(
    "Binomial logistic exposure-safety model for the probability of ANY",
    "anticholinergic adverse event (any severity) versus the peak plasma",
    "glycopyrronium concentration (CMAX, ng/mL = ug/L) in adults with",
    "primary axillary hyperhidrosis applying topical glycopyrronium",
    "(bromide 0.8-3.2% or tosylate 1.6-2.4%) or vehicle once daily for",
    "4 weeks in two pooled phase II trials (Pariser 2021, n = 137). The",
    "probability is expit(-1.78 + 5.41 * CMAX). Pariser 2021 prints no",
    "coefficients: both were recovered from the plotted model curve of",
    "Figure 2. There is no PK layer and no ODE; the exposure metric is",
    "supplied as a data column (in the source the observed peak",
    "concentration for 'absorbers', the assay LLOQ of 0.02 ng/mL for",
    "'non-absorbers' and 0 for vehicle). The companion",
    "Pariser_2021_glycopyrronium_anticholinergic_ae_grade is the",
    "ordered-categorical severity model of Figure 3."
  )
  reference <- paste(
    "Pariser DM, Lain EL, Mamelok RD, Drew J, Mould DR. Limited Systemic",
    "Exposure with Topical Glycopyrronium Tosylate in Primary Axillary",
    "Hyperhidrosis. Clin Pharmacokinet. 2021;60(5):665-676.",
    "doi:10.1007/s40262-020-00975-y. PMCID PMC8113176.",
    "Coefficients recovered from the model curve of Figure 2."
  )
  vignette <- "Pariser_2021_glycopyrronium"
  units <- list(
    time = "n/a (static landmark exposure-safety regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CMAX data column)",
    concentration = "prob_anticholinergic_ae (probability of any anticholinergic adverse event, 0-1)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Peak plasma glycopyrronium concentration used as the exposure metric of the exposure-safety analysis",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "ng/mL is identical to the ug/L of Pariser 2021 Figure 2. TOTAL plasma glycopyrronium cation. Derivation (Pariser 2021",
        "Methods, 'Population PK Model Development'): a mixture model",
        "classified each actively treated patient as an 'absorber' (71",
        "patients) or a 'non-absorber' (37). For absorbers CMAX is the",
        "highest OBSERVED concentration over the 4-week treatment period",
        "(not a model prediction); for non-absorbers CMAX is set to the",
        "assay LLOQ, 0.02 ng/mL; for vehicle patients CMAX = 0. Repeated",
        "once-daily topical dosing with no accumulation, so the value is",
        "effectively a steady-state peak. Enters LINEARLY and UNCENTRED.",
        "Distribution in the 108 actively treated patients: mean 0.0985",
        "(SD 0.213), median 0.026 (range 0-1.67) ug/L; 85.2 percent below",
        "0.2 ug/L (Pariser 2021 Results)."
      ),
      source_name = "Cmax"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Listed among the covariates tested on the adverse-event",
        "probability (Pariser 2021 supplement, Table 11: exposure, age,",
        "weight, BMI, sex, race, bilirubin, albumin, ALT, AST). The",
        "final-model covariate content is not reported; the published",
        "curve (Figure 2) is a function of Cmax alone, so no covariate is",
        "encoded. The same applies to WT, BMI, SEXF, race, TBILI, ALB,",
        "ALT and AST."
      )
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested (supplement Table 11); not encoded, see AGE."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Tested (supplement Table 11); not encoded, see AGE."
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Tested (supplement Table 11); not encoded, see AGE."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Tested (supplement Table 11, 'BILI'); not encoded, see AGE."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Tested (supplement Table 11); not encoded, see AGE."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Tested (supplement Table 11); not encoded, see AGE."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Tested (supplement Table 11); not encoded, see AGE."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 137L,
    n_studies = 2L,
    age_range = "18-72 years (mean 32.8)",
    weight_range = "45.4-153 kg (mean 83.4)",
    sex_female_pct = 46.7,
    race_ethnicity = "Caucasian 88.3 percent, Black 8.8 percent, Asian 0.7 percent, other 2.2 percent",
    disease_state = "Primary axillary hyperhidrosis (HDSS grade 3 or 4, gravimetric sweat production >= 50 mg/5 min per axilla)",
    dose_range = "Topical glycopyrronium bromide 0.8, 1.6, 2.4 or 3.2 percent, glycopyrronium tosylate 1.6 or 2.4 percent, or vehicle, applied to both axillae once daily for 4 weeks",
    regions = "USA and Canada",
    notes = paste(
      "Pop PK AE and PD database of Pariser 2021 Table 5 (108 actively",
      "treated patients plus 29 vehicle) from the randomized,",
      "double-blind, vehicle-controlled phase II trials DRM04-HH01",
      "(NCT02016885) and DRM04-HH02 (NCT02129660). Endpoint: the most",
      "severe grade over the study of any adverse event that could be",
      "due to anticholinergic activity (dry mouth, blurred vision,",
      "urinary retention, dry eye, mydriasis, urinary hesitation,",
      "decreased urine flow, dry tongue, constipation, nasal dryness,",
      "vulvovaginal dryness). One observation per patient."
    )
  )

  ini({
    # ==================================================================
    # Source: Figure 2 of Pariser 2021, 'Probability of Event' line of
    # the binomial logit exposure-safety model (supplement section
    # 4.3.2: 'A binomial logit model describing the probability of any
    # grade of adverse event'). No coefficient is printed anywhere in
    # the paper or its supplement, so both are recovered from the
    # drawing.
    #
    # Method: the 751 x 414 px figure was calibrated on the y-axis ticks
    # (0-1.0 every 0.1) and the x-axis ticks (0, 0.5, 1.0, 1.5 ug/L);
    # the line was isolated by colour and traced column by column (620
    # columns after dropping the legend swatch). The drawn line is a
    # polyline through model predictions at Cmax = 0, 0.1, 0.25, 0.375,
    # 0.5, 0.75, 1.0, 1.3 and 1.7 ug/L (visible kinks), so the two
    # coefficients were fitted to the polyline of expit(a + b * Cmax)
    # through those nodes, in probability space: RMS residual 0.0036
    # (about 1.3 px). Moving the nodes changes a by <= 0.006 and b by
    # <= 0.004. A direct logistic fit to the trace (ignoring the chords)
    # gives a = -1.72, b = 5.20 with a larger RMS of 0.0051.
    #
    # Curve readings that anchor the fit: probability 0.14 at Cmax = 0
    # (vehicle level), 0.715 at 0.5 ug/L, 0.974 at 1.0 ug/L.
    # ==================================================================
    logit_ref <- -1.78; label("Logit of the probability of any anticholinergic adverse event at CMAX = 0 (unitless)") # digitised from Figure 2 (polyline fit of the model curve; see comment block above)
    cov_cmax_logit <- 5.41; label("Log-odds of any anticholinergic adverse event per ng/mL (= ug/L) increase in CMAX (mL/ng)") # digitised from Figure 2 (polyline fit of the model curve; see comment block above)

    # No between-subject variability and no residual error: one
    # observation per patient, Bernoulli likelihood ('the stochastic model
    # elements were not estimated and were fixed to zero', supplement
    # section 4.3.2). The placeholder additive term exists only because
    # rxode2 requires an observation declaration.
    addSd_prob_anticholinergic_ae <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor, linear and uncentred in the peak concentration.
    logit_anticholinergic_ae <- logit_ref + cov_cmax_logit * CMAX
    prob_anticholinergic_ae <- expit(logit_anticholinergic_ae)

    # Deterministic event probability; binary outcomes can be sampled with
    # rbinom(n, 1, prob_anticholinergic_ae) on the rxSolve output.
    prob_anticholinergic_ae ~ add(addSd_prob_anticholinergic_ae)
  })
}
