FDA_2017_abatacept_jiaacr <- function() {
  description <- paste(
    "Landmark proportional-odds exposure-response model for the cumulative",
    "probability of achieving ACR Pediatric 30, 50, 70, and 100 responses",
    "(JIAACR30, JIAACR50, JIAACR70, JIAACR100) at Month 4 (Day 113) in",
    "pediatric patients aged 6-17 years with polyarticular juvenile",
    "idiopathic arthritis receiving IV or SC abatacept (n = 357; FDA BLA",
    "125118 SUPPL-211 Pediatric Clinical Pharmacology Review, 2017; sponsor",
    "Bristol-Myers Squibb Study Report POH0428). Cumulative logits share a",
    "log-linear exposure effect centered at Cminss = 20.23 ug/mL, supplied",
    "as CTROUGH from the companion population PK model FDA_2017_abatacept."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology,",
    "Division of Pharmacometrics. Pediatric Clinical Pharmacology Review:",
    "BLA 125118 SUPPL-211 (Orencia / abatacept, subcutaneous injection in",
    "polyarticular juvenile idiopathic arthritis). Reference ID 4066547;",
    "signed 2017-03-08; decision date 2017-03-30. Sponsor popPK-ER report",
    "POH0428 (Bristol-Myers Squibb), Section 2.2 / Table 19 (pp. 40-42).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/100_125118%20abatacept%20clinpharm%20bpca.pdf"
  )
  vignette <- "FDA_2017_abatacept"
  units <- list(
    time = "day (static landmark model evaluated at Month 4 / Day 113)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "prob_jiaacr30 / prob_jiaacr50 / prob_jiaacr70 / prob_jiaacr100 (cumulative responder probability at Month 4, 0-1)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Individual steady-state trough serum abatacept concentration (Cminss) predicted from the companion population PK model",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Model-predicted steady-state trough serum concentration (Cminss,",
        "ug/mL) from the sponsor population PK model packaged as",
        "FDA_2017_abatacept. Enters on the natural-log scale centered at",
        "20.23 ug/mL: EFF = 0.678 * (log(CTROUGH) - log(20.23)) (p. 42).",
        "Must be strictly positive; typical ranges are ~10-15 ug/mL for",
        "10 mg/kg IV Q4W and ~25-50 ug/mL for weekly weight-tiered SC",
        "(Figure 13, p. 42)."
      ),
      source_name = "CMINSS"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      notes = "Tested in Table 18 (p. 41); no covariates significantly influenced the E-R relationship (Section 2.2.3, p. 41).",
      source_name = "Age"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested in Table 18 (p. 41); not retained.",
      source_name = "Body weight"
    ),
    SEXF = list(
      description = "Biological sex (female vs. male)",
      units = "(binary)",
      type = "binary",
      notes = "Tested in Table 18 (p. 41); not retained.",
      source_name = "Sex"
    ),
    RACE_WHITE = list(
      description = "Race (White vs. non-White)",
      units = "(binary)",
      type = "binary",
      notes = "Tested in Table 18 (p. 41); not retained.",
      source_name = "Race"
    ),
    ROUTE_SC = list(
      description = "Route of administration (subcutaneous vs. intravenous)",
      units = "(binary)",
      type = "binary",
      notes = "Tested in Table 18 (p. 41); not retained.",
      source_name = "Route"
    ),
    CONMED_MTX = list(
      description = "Baseline concomitant methotrexate use",
      units = "(binary)",
      type = "binary",
      notes = "Tested in Table 18 (p. 41); not retained.",
      source_name = "Baseline Concomitant Methotrexate Use"
    ),
    CONMED_STEROID = list(
      description = "Baseline concomitant corticosteroid use",
      units = "(binary)",
      type = "binary",
      notes = "Tested in Table 18 (p. 41); not retained.",
      source_name = "Baseline Concomitant Corticosteroid Use (STER)"
    ),
    CONMED_NSAID = list(
      description = "Baseline concomitant NSAID use",
      units = "(binary)",
      type = "binary",
      notes = "Tested in Table 18 (p. 41); not retained.",
      source_name = "Baseline Concomitant Non-steroidal Anti-Inflammatory Drug Use (NSAIDs)"
    ),
    PRIOR_TNF = list(
      description = "Prior experience with anti-TNF-alpha treatment",
      units = "(binary)",
      type = "binary",
      notes = "Tested in Table 18 (p. 41); not retained.",
      source_name = "Prior Experience With anti-TNF-alpha Treatment"
    ),
    TEND_28JOINT = list(
      description = "Baseline tender joint count",
      units = "(count)",
      type = "continuous",
      notes = "Tested in Table 18 (p. 41); not retained.",
      source_name = "Baseline Tender Joint Count"
    ),
    SWOL_28JOINT = list(
      description = "Baseline swollen joint count",
      units = "(count)",
      type = "continuous",
      notes = "Tested in Table 18 (p. 41); not retained.",
      source_name = "Baseline Swollen Joint Count"
    ),
    CRP = list(
      description = "Baseline C-reactive protein",
      units = "mg/L",
      type = "continuous",
      notes = "Tested in Table 18 (p. 41); not retained.",
      source_name = "Baseline C-reactive Protein (CRP)"
    ),
    ADA_POS = list(
      description = "Immunogenicity (anti-drug antibody positive vs. negative)",
      units = "(binary)",
      type = "binary",
      notes = "Tested in Table 18 (p. 41); not retained.",
      source_name = "Immunogenicity (ADA)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 357L,
    n_observations = 357L,
    n_studies = 2L,
    age_range = "6-17 years (IM101301 SC cohort: mean 12.3, median 13.0 years, Table 12 p. 24)",
    weight_range = "16.0-146.3 kg in IM101301 SC cohort (median 45.0 kg, Table 12 p. 24)",
    sex_female_pct = 78.6,
    race_ethnicity = "IM101301 SC cohort (n = 173, Table 12 p. 24): White 83.2%, Black/African American 8.1%, Other 8.7%",
    disease_state = "Pediatric patients aged 6-17 years with active polyarticular juvenile idiopathic arthritis (pJIA).",
    dose_range = "Study IM101033 Period A (n = 184): 10 mg/kg IV monthly for 4 months; Study IM101301 short-term period (n = 173): weekly weight-tiered SC 50 mg (10-<25 kg), 87.5 mg (25-<50 kg), or 125 mg (>=50 kg) for 4 months.",
    regions = "Multinational (IM101301: Europe 45.1%, South America 32.4%, North America 12.7%, Rest of World 9.8%; Table 12 p. 24)",
    notes = paste(
      "Sponsor proportional-odds exposure-response analysis (Bristol-Myers",
      "Squibb, Study Report POH0428) reviewed in Appendix 2 Section 2.2 of",
      "FDA BLA 125118 SUPPL-211 (pp. 40-42). One ordered-categorical",
      "JIAACR efficacy assessment per patient at Month 4 (Day 113)."
    )
  )

  ini({
    # Cumulative-logit proportional-odds parameters -- Table 19 (p. 42, Source:
    # Table 5.2.1.3-1 of sponsor popPK-ER report POH0428). AL1 is the JIAACR30
    # logit intercept at Cminss = 20.23 ug/mL; AL2, AL3, and AL4 are negative
    # incremental step-downs across the ordered response thresholds so that
    # logit_50 = AL1 + AL2, logit_70 = AL1 + AL2 + AL3, and logit_100 =
    # AL1 + AL2 + AL3 + AL4 (reproducing Figure 13, p. 42; see vignette
    # Assumptions and deviations). No IIV variance is reported in Table 19.
    logite0         <-  1.13;  label("Logit intercept for JIAACR30 response at Cminss = 20.23 ug/mL (unitless)")     # Table 19, p. 42: 'AL1: Intercept for JIAACR30 (logit)' = 1.13 (%SEM 11.2)
    logitstep1      <- -0.598; label("Logit decrement from JIAACR30 to JIAACR50 threshold (unitless)")                # Table 19, p. 42: 'AL2: Intercept for JIAACR50 (logit)' = -0.598 (%SEM 14.3)
    logitstep2      <- -0.794; label("Logit decrement from JIAACR50 to JIAACR70 threshold (unitless)")                # Table 19, p. 42: 'AL3: Intercept for JIAACR70 (logit)' = -0.794 (%SEM 11.6)
    logitstep3      <- -2.03;  label("Logit decrement from JIAACR70 to JIAACR100 threshold (unitless)")               # Table 19, p. 42: 'AL4: Intercept for JIAACR100 (logit)' = -2.03 (%SEM 8.78)
    cov_ctrough_logit <-  0.678; label("Log-odds slope on log(CTROUGH / 20.23 ug/mL) for JIAACR response (unitless)")   # Table 19, p. 42: 'BCONC: Slope for log(Cminss) (1/[ug/mL])' = 0.678 (%SEM 16.4)

    # The source likelihood is ordered-categorical (multinomial) and estimates
    # no residual error; these fixed placeholders satisfy the nlmixr2
    # observation syntax and are not published quantities.
    addSd_prob_jiaacr30  <- fixed(0.001); label("Placeholder additive residual SD on prob_jiaacr30; not published (fraction)")  # not from source; see vignette Assumptions and deviations
    addSd_prob_jiaacr50  <- fixed(0.001); label("Placeholder additive residual SD on prob_jiaacr50; not published (fraction)")  # not from source; see vignette Assumptions and deviations
    addSd_prob_jiaacr70  <- fixed(0.001); label("Placeholder additive residual SD on prob_jiaacr70; not published (fraction)")  # not from source; see vignette Assumptions and deviations
    addSd_prob_jiaacr100 <- fixed(0.001); label("Placeholder additive residual SD on prob_jiaacr100; not published (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Exposure effect centered at Cminss = 20.23 ug/mL (p. 42:
    # EFF = BCONC * (LOG(CMINSS) - LOG(20.23))).
    eff <- cov_ctrough_logit * (log(CTROUGH) - log(20.23))

    # Cumulative logits for JIAACR30, JIAACR50, JIAACR70, and JIAACR100.
    logit_jiaacr30  <- logite0 + eff
    logit_jiaacr50  <- logit_jiaacr30 + logitstep1
    logit_jiaacr70  <- logit_jiaacr50 + logitstep2
    logit_jiaacr100 <- logit_jiaacr70 + logitstep3

    prob_jiaacr30  <- expit(logit_jiaacr30)
    prob_jiaacr50  <- expit(logit_jiaacr50)
    prob_jiaacr70  <- expit(logit_jiaacr70)
    prob_jiaacr100 <- expit(logit_jiaacr100)

    prob_jiaacr30  ~ add(addSd_prob_jiaacr30)
    prob_jiaacr50  ~ add(addSd_prob_jiaacr50)
    prob_jiaacr70  ~ add(addSd_prob_jiaacr70)
    prob_jiaacr100 ~ add(addSd_prob_jiaacr100)
  })
}
