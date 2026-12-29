Park_2021_acute_ischemic_stroke_mrs <- function() {
  description <- paste(
    "Drug-free disease-progression model of the modified Rankin Scale (mRS)",
    "over 1 to 24 months after acute ischemic stroke (Park 2021, 193 Korean",
    "patients). A proportional-odds cumulative-logit model of the six mRS",
    "categories 0, 1, 2, 3, 4 and 5-6 (grades 5 and 6 pooled) whose",
    "cumulative logits are multiplied by an inhibitory Emax disease-progression",
    "term DP = 1 - emax * (t - 1) / (t50max + t - 1), t in months since onset,",
    "with a parallel y-axis translation (logitshift) so that logit P(mRS <= m)",
    "= L_m * DP + logitshift * (1 - DP), where L_m are the month-1 cumulative",
    "logits. The Emax is DM-specific and falls linearly with early infarct",
    "growth (follow-up minus initial MRI lesion volume, + 20 cm3) and with",
    "baseline NIHSS, so a larger lesion growth or a more severe stroke slows",
    "recovery. Typical-value model: the paper reports no random effects. No",
    "PK layer and no ODE; the probabilities are algebraic in time."
  )
  reference <- paste(
    "Park SI, Kang DW, Lim HS.",
    "Modeling and simulation to predict the degree of disability over time in",
    "acute ischemic stroke patients. Clin Transl Sci. 2021;14(5):1988-1996.",
    "doi:10.1111/cts.13056"
  )
  vignette <- "Park_2021_acute_ischemic_stroke_mrs"
  units <- list(
    time = "month (months since stroke onset; the model is defined from month 1, the first mRS assessment)",
    dosing = "n/a (no dose events; drug-free disease-progression model)",
    concentration = "unitless probabilities (0-1) for prob_modified_rankin<k> / prob_modified_rankin_le<k>; modified_rankin is an ordinal category"
  )

  covariateData <- list(
    INFARCT_VOLUME_DELTA = list(
      description = "Early infarct growth: follow-up MRI lesion volume (day 5 +/- 1 after onset) minus initial MRI lesion volume (within 24 h of onset).",
      units = "cm3",
      type = "continuous",
      reference_category = NULL,
      notes = "Park 2021 'difference in lesion volume' (DLV). Enters model() as the transformed TDLV = INFARCT_VOLUME_DELTA + 20 cm3 (Methods: 'to ensure that values remained positive'), normalised by 21 cm3 (Equation for TVEmax). Cohort median 0.6 cm3, range -7.0 to 152.0 (Table 1). Time-fixed per subject.",
      source_name = "DLV"
    ),
    SCORE_NIHSS = list(
      description = "Baseline (admission) NIHSS total score, raw 0-42 scale (lower is better).",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "NIHSS points on the raw 0-42 scale. Baseline value, time-fixed per subject. Normalised by 4 points (the cohort median) in the TVEmax equation; cohort median 4, range 0-21 (Table 1).",
      source_name = "NIHSS"
    ),
    DIS_DIAB = list(
      description = "Comorbid diabetes mellitus (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no diabetes mellitus)",
      notes = "Selects the DM-specific typical Emax (Table 3 rows 'Emax, DM(-)' and 'Emax, DM(+)'). 54 of 193 patients (28.0%) had DM (Table 1).",
      source_name = "DM"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened on Emax and ET50 (Park 2021 Table 2) but not retained."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Screened on Emax and ET50 (Park 2021 Table 2) but not retained."
    ),
    DIS_HYPERT = list(
      description = "Hypertension",
      units = "(binary)",
      type = "binary",
      notes = "Screened on Emax and ET50 (Park 2021 Table 2) but not retained."
    )
  )

  paper_specific_parameters <- c("logitshift")

  population <- list(
    species = "human",
    n_subjects = 193L,
    n_studies = 1L,
    n_observations = "mRS at 1, 3, 6, 9, 12, 15, 18, 21 and 24 months after onset",
    age_range = "median 61.0 years, range 31-86 (Table 1)",
    sex_female_pct = 62.2,
    race_ethnicity = "Not reported; single-centre cohort at the Asan Medical Center, Republic of Korea",
    disease_state = paste(
      "Acute ischemic stroke confirmed by MRI within 24 h of symptom onset;",
      "baseline NIHSS median 4 (range 0-21); initial lesion volume median",
      "0.9 cm3 (0-138.9), follow-up (day 5 +/- 1) 2.2 cm3 (0-267.0),",
      "difference 0.6 cm3 (-7.0 to 152.0); diabetes 28.0%, hypertension",
      "71.0%, hyperlipidemia 43.0%, previous stroke 23.3%, smoking 33.7%;",
      "TOAST subtype 0/1/2/3 = 22.8/32.1/25.9/19.2% (Table 1)."
    ),
    dose_range = "none -- natural history under usual care; no drug was modelled",
    regions = "Republic of Korea",
    notes = paste(
      "193 of 405 prospectively enrolled patients with longitudinal mRS data.",
      "Fitted in NONMEM 7.4.0; final MOFV 4608.183 (Table 2)."
    )
  )

  ini({
    # All values: Park 2021 Table 3 (final model). The paper models
    # logit P(mRS >= m) = (SHIFT + sum_{k<=m} beta_k) * DP - SHIFT for
    # m = 1..5. The library convention is the cumulative logit of the LOWER
    # grades, logit P(mRS <= m) = -logit P(mRS >= m + 1), so the betas are
    # sign-flipped: logite0 = -beta1 and logitstep<m> = -beta<m+1>.
    logite0 <- -1.27
    label("Cumulative logit of P(mRS = 0) at month 1, before disease progression (unitless)")
    # Table 3 'beta1' = 1.27 (RSE 11.7%), sign-flipped: logit P(mRS <= 0) = -beta1
    logitstep1 <- 0.868
    label("Increment from logit P(mRS <= 0) to logit P(mRS <= 1) (unitless)")
    # Table 3 'beta2' = -0.868 (RSE 6.5%), sign-flipped
    logitstep2 <- 1.44
    label("Increment from logit P(mRS <= 1) to logit P(mRS <= 2) (unitless)")
    # Table 3 'beta3' = -1.44 (RSE 4.9%), sign-flipped
    logitstep3 <- 1.05
    label("Increment from logit P(mRS <= 2) to logit P(mRS <= 3) (unitless)")
    # Table 3 'beta4' = -1.05 (RSE 7.2%), sign-flipped
    logitstep4 <- 1.45
    label("Increment from logit P(mRS <= 3) to logit P(mRS <= 4) (unitless)")
    # Table 3 'beta5' = -1.45 (RSE 9.7%), sign-flipped
    logitshift <- 6.27
    label("Parallel y-axis translation of the cumulative logits under disease progression (unitless)")
    # Table 3 'SHIFT' = 6.27 (RSE 16.4%)

    emax_nodiab <- 0.445
    label("Maximum fractional decrease of the disease-progression multiplier in patients without diabetes (unitless)")
    # Table 3 'Emax, DM(-)' = 0.445 (RSE 19.8%)
    emax_diab <- 0.322
    label("Maximum fractional decrease of the disease-progression multiplier in patients with diabetes (unitless)")
    # Table 3 'Emax, DM(+)' = 0.322 (RSE 22.3%)
    cov_infarct_volume_delta_emax <- -0.102
    label("Additive effect of transformed infarct growth (TDLV / 21 cm3) on Emax (unitless)")
    # Table 3 'Theta Emax-TDLV' = -0.102 (RSE 34.2%)
    cov_score_nihss_emax <- -0.149
    label("Additive effect of baseline NIHSS (NIHSS / 4) on Emax (unitless)")
    # Table 3 'Theta Emax-NIHSS' = -0.149 (RSE 17.0%)
    lt50max <- log(0.713)
    label("Time after month 1 to half of the maximum disease-progression change (month)")
    # Table 3 'ET50' = 0.713 (RSE 58.3%; 95% CI -0.1 to 1.53)
  })

  model({
    # Time since the first mRS assessment (month 1). The source equation
    # uses TIME - 1 directly; the floor at 0 keeps the model at its month-1
    # value before month 1, where the source has no data and the Emax
    # fraction (TIME - 1) / (ET50 + TIME - 1) would pass through a pole at
    # TIME = 1 - ET50.
    tpost <- max(time - 1, 0)

    # Transformed infarct growth, Park 2021 Methods: TDLV = DLV + 20 cm3.
    tdlv <- INFARCT_VOLUME_DELTA + 20

    # Park 2021 equation for TVEmax: EmaxDM(-) is 0 in patients with DM and
    # EmaxDM(+) is 0 in patients without DM (Table 3 footnote).
    emax <- emax_nodiab * (1 - DIS_DIAB) + emax_diab * DIS_DIAB +
      cov_infarct_volume_delta_emax * (tdlv / 21) +
      cov_score_nihss_emax * (SCORE_NIHSS / 4)
    t50max <- exp(lt50max)

    # Inhibitory Emax disease progression, Park 2021 Equation 2.
    dp <- 1 - emax * tpost / (t50max + tpost)

    # Month-1 cumulative logits of the lower grades.
    lp_le0 <- logite0
    lp_le1 <- lp_le0 + logitstep1
    lp_le2 <- lp_le1 + logitstep2
    lp_le3 <- lp_le2 + logitstep3
    lp_le4 <- lp_le3 + logitstep4

    # Equation 2 rewritten for P(mRS <= m) = 1 - P(mRS >= m + 1):
    # logit P(mRS <= m) = SHIFT - (SHIFT - L_m) * DP.
    prob_modified_rankin_le0 <- expit(logitshift - (logitshift - lp_le0) * dp)
    prob_modified_rankin_le1 <- expit(logitshift - (logitshift - lp_le1) * dp)
    prob_modified_rankin_le2 <- expit(logitshift - (logitshift - lp_le2) * dp)
    prob_modified_rankin_le3 <- expit(logitshift - (logitshift - lp_le3) * dp)
    prob_modified_rankin_le4 <- expit(logitshift - (logitshift - lp_le4) * dp)

    # Category probabilities, Park 2021 Equation 1. prob_modified_rankin5 is the pooled
    # mRS 5-6 (severe disability or death) category.
    prob_modified_rankin0 <- prob_modified_rankin_le0
    prob_modified_rankin1 <- prob_modified_rankin_le1 - prob_modified_rankin_le0
    prob_modified_rankin2 <- prob_modified_rankin_le2 - prob_modified_rankin_le1
    prob_modified_rankin3 <- prob_modified_rankin_le3 - prob_modified_rankin_le2
    prob_modified_rankin4 <- prob_modified_rankin_le4 - prob_modified_rankin_le3
    prob_modified_rankin5 <- 1 - prob_modified_rankin_le4

    # Ordinal endpoint: simulated category k is mRS k - 1, and category 6 is
    # the pooled mRS 5-6.
    modified_rankin ~ c(prob_modified_rankin0, prob_modified_rankin1, prob_modified_rankin2, prob_modified_rankin3, prob_modified_rankin4)
  })
}
