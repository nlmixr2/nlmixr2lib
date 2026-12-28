Pariser_2021_glycopyrronium_anticholinergic_ae_grade <- function() {
  description <- paste(
    "Ordered-categorical (proportional-odds) logistic exposure-safety",
    "model for the most severe anticholinergic adverse event (none, mild,",
    "moderate or severe; moderate and severe combined) versus the peak",
    "plasma glycopyrronium concentration (CMAX, ng/mL = ug/L) in adults",
    "with primary axillary hyperhidrosis applying topical glycopyrronium",
    "or vehicle once daily for 4 weeks in two pooled phase II trials",
    "(Pariser 2021, n = 137). Cumulative logits: logit P(>= mild) =",
    "-1.73 + 4.56 * CMAX and logit P(>= moderate) = -3.42 + 4.56 * CMAX;",
    "P(mild) is their difference. Pariser 2021 prints no coefficients:",
    "all three were recovered from the plotted model curves of Figure 3.",
    "There is no PK layer and no ODE; the exposure metric is supplied as",
    "a data column. The companion",
    "Pariser_2021_glycopyrronium_anticholinergic_ae is the binomial",
    "any-severity model of Figure 2."
  )
  reference <- paste(
    "Pariser DM, Lain EL, Mamelok RD, Drew J, Mould DR. Limited Systemic",
    "Exposure with Topical Glycopyrronium Tosylate in Primary Axillary",
    "Hyperhidrosis. Clin Pharmacokinet. 2021;60(5):665-676.",
    "doi:10.1007/s40262-020-00975-y. PMCID PMC8113176.",
    "Coefficients recovered from the model curves of Figure 3."
  )
  vignette <- "Pariser_2021_glycopyrronium"
  units <- list(
    time = "n/a (static landmark exposure-safety regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CMAX data column)",
    concentration = "prob_anticholinergic_ae and prob_anticholinergic_ae_grade2 (cumulative probabilities of a mild-or-worse and a moderate-or-worse anticholinergic adverse event, 0-1)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Peak plasma glycopyrronium concentration used as the exposure metric of the exposure-safety analysis",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Same column and derivation as the companion model",
        "Pariser_2021_glycopyrronium_anticholinergic_ae: TOTAL plasma",
        "glycopyrronium; the highest OBSERVED concentration over the",
        "4-week treatment period for mixture-model 'absorbers', the assay",
        "LLOQ (0.02 ng/mL) for 'non-absorbers' and 0 for vehicle. Enters",
        "LINEARLY and UNCENTRED with one slope shared by both thresholds.",
        "85.2 percent of the 108 actively treated patients had CMAX below",
        "0.2 ug/L (Pariser 2021 Figure 3 annotation)."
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
        "probability (Pariser 2021 supplement, Table 11). The final-model",
        "covariate content is not reported; the published curves (Figure",
        "3) are functions of Cmax alone, so no covariate is encoded. The",
        "same applies to WT, BMI, SEXF, race, TBILI, ALB, ALT and AST."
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
      "treated patients plus 29 vehicle) from DRM04-HH01 (NCT02016885)",
      "and DRM04-HH02 (NCT02129660). Severity was coded 0 (no event), 1",
      "(mild), 2 (moderate) or 3 (severe) by the investigator; because",
      "severe events were few, moderate and severe were combined",
      "(supplement section 4.3.2). One observation per patient: the most",
      "severe anticholinergic adverse event over the study."
    )
  )

  ini({
    # ==================================================================
    # Source: Figure 3 of Pariser 2021, the 'Probability of Moderate or
    # Severe Event' (navy) and 'Probability of Mild Event' (green) lines
    # of the ordered-categorical logistic regression (supplement section
    # 4.3.2). No coefficient is printed anywhere in the paper or its
    # supplement, so all three are recovered from the drawing.
    #
    # Method: the 751 x 466 px figure was calibrated on the y-axis ticks
    # (0-1.0 every 0.1) and the x-axis ticks (0, 0.2, 0.5, 1.0, 1.5
    # ug/L); both lines were isolated by colour and traced column by
    # column, excluding the legend region. Both drawn lines are
    # polylines through predictions at Cmax = 0, 0.1, 0.25, 0.5, 0.75,
    # 1.0, 1.25, 1.5 and 1.7 ug/L. The model was fitted jointly to both
    # traces in probability space, with P(moderate or severe) =
    # expit(a2 + b * Cmax) and P(mild) = expit(a1 + b * Cmax) -
    # P(moderate or severe): RMS residual 0.0037 (about 1.3 px).
    #
    # The shared slope is the standard proportional-odds form of an
    # ordered-categorical logistic model. Letting each threshold have
    # its own slope gives b1 = 4.44, b2 = 4.60 (a 4 percent difference)
    # and RMS 0.0023; the figure cannot distinguish a real difference
    # from the digitisation error, so the shared-slope form is used.
    #
    # Curve readings that anchor the fit: moderate-or-severe 0.025 at
    # Cmax = 0, 0.225 at 0.5 ug/L, 0.77 at 1.0 ug/L; mild 0.12 at 0,
    # maximum about 0.385 near 0.5 ug/L.
    # ==================================================================
    logit_ref_grade1 <- -1.73; label("Logit of P(mild or worse anticholinergic adverse event) at CMAX = 0 (unitless)") # digitised from Figure 3 (joint polyline fit of both model curves; see comment block above)
    logit_ref_grade2 <- -3.42; label("Logit of P(moderate or severe anticholinergic adverse event) at CMAX = 0 (unitless)") # digitised from Figure 3 (joint polyline fit of both model curves; see comment block above)
    cov_cmax_logit <- 4.56; label("Log-odds per ng/mL (= ug/L) increase in CMAX, shared by both severity thresholds (mL/ng)") # digitised from Figure 3 (joint polyline fit of both model curves; see comment block above)

    # No between-subject variability and no residual error: one
    # observation per patient ('the stochastic model elements were not
    # estimated and were fixed to zero', supplement section 4.3.2). The
    # placeholder additive terms exist only because rxode2 requires an
    # observation declaration.
    addSd_prob_anticholinergic_ae <- fixed(0.001); label("Placeholder additive residual SD on prob_anticholinergic_ae; the source likelihood is ordered categorical (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_anticholinergic_ae_grade2 <- fixed(0.001); label("Placeholder additive residual SD on prob_anticholinergic_ae_grade2; the source likelihood is ordered categorical (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Nested cumulative logits sharing one exposure slope, so
    # P(>= moderate) <= P(>= mild) at every exposure.
    logit_anticholinergic_ae <- logit_ref_grade1 + cov_cmax_logit * CMAX
    logit_anticholinergic_ae_grade2 <- logit_ref_grade2 + cov_cmax_logit * CMAX

    prob_anticholinergic_ae <- expit(logit_anticholinergic_ae)
    prob_anticholinergic_ae_grade2 <- expit(logit_anticholinergic_ae_grade2)
    # Probability that the most severe event is mild (Figure 3 green line).
    prob_mild <- prob_anticholinergic_ae - prob_anticholinergic_ae_grade2

    prob_anticholinergic_ae ~ add(addSd_prob_anticholinergic_ae)
    prob_anticholinergic_ae_grade2 ~ add(addSd_prob_anticholinergic_ae_grade2)
  })
}
