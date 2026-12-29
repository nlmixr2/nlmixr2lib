Laffont_2022_buprenorphine_hydromorphoneReinforcement <- function() {
  description <- paste(
    "Proportional-odds (cumulative-logit) mixed-effects exposure-response",
    "model of the blockade by buprenorphine of hydromorphone reinforcing",
    "effects, from the phase 2 opioid-blockade study NCT02044094 (39",
    "non-treatment-seeking adults with moderate-to-severe opioid use",
    "disorder on transmucosal buprenorphine then two monthly 300-mg BUP-XR",
    "injections). The endpoint is the number of hydromorphone dose units (of",
    "12) a participant chose over money in an afternoon progressive-ratio",
    "choice session after a morning intramuscular challenge with placebo, 6",
    "mg or 18 mg hydromorphone, categorised 0, 1-3, 4-6, 7-11 and 12 units.",
    "logit P(category <= m) = alpha_m - BASE * (1 - fd) + eta, where BASE is",
    "the hydromorphone effect in the absence of buprenorphine (0 after a",
    "placebo challenge) and fd = C^gamma / (EC50^gamma + C^gamma) is the",
    "buprenorphine fractional blockade (Emax fixed to 1). BASE and EC50 are",
    "estimated separately for the 6-mg and 18-mg challenges; the higher",
    "challenge needs twice the buprenorphine concentration for half",
    "blockade. The model has no PK ODE: the buprenorphine plasma",
    "concentration CP_BPN_NGML is a required time-varying input (the authors",
    "used individual predictions from the Jones 2021 popPK model, packaged as",
    "modellib('Jones_2021_buprenorphine'))."
  )
  reference <- paste(
    "Laffont CM, Ngaimisi E, Gopalakrishnan M, Ivaturi V, Young M,",
    "Greenwald MK, Heidbreder C (2022). Buprenorphine exposure levels to",
    "optimize treatment outcomes in opioid use disorder. Front Pharmacol.",
    "13:1052113. doi:10.3389/fphar.2022.1052113.",
    "Parameter estimates from Table 1; model equations from the",
    "Supplementary Material ('Modeling of hydromorphone reinforcing effects",
    "(Phase 2 study)').",
    "Sister models from the same paper:",
    "modellib('Laffont_2022_buprenorphine_opioidUse'),",
    "modellib('Laffont_2022_buprenorphine_craving'),",
    "modellib('Laffont_2022_buprenorphine_dropout')."
  )
  vignette <- "Laffont_2022_buprenorphine"

  depends <- c("CP_BPN_NGML")

  paper_specific_parameters <- c(
    "lbase_hydromorphone_6mg",
    "lbase_hydromorphone_18mg",
    "lec50_hydromorphone_6mg",
    "lec50_hydromorphone_18mg",
    "etalbase_hydromorphone"
  )

  units <- list(
    time = "h",
    dosing = "N/A (PD-only; buprenorphine plasma concentration and the hydromorphone challenge dose are required input covariates)",
    concentration = "ng/mL (CP_BPN_NGML input covariate); the observation is an ordinal category of hydromorphone units chosen"
  )

  covariateData <- list(
    CP_BPN_NGML = list(
      description = "Buprenorphine plasma concentration at the morning challenge, driving the fractional blockade fd. Time-varying; supplied per record.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Methods 2.3: individual predicted concentrations from the Jones 2021 popPK model (EBEs), used as a time-varying covariate. 0 = no buprenorphine (screening).",
      source_name = "C_p,ij (Supplementary Material)"
    ),
    DOSE_HYDROMORPHONE_MG = list(
      description = "Intramuscular hydromorphone challenge dose given that morning: 0 (placebo), 6 or 18 mg.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Selects BASE and EC50 (Table 1 rows '6 mg HYD' and '18 mg HYD'). A placebo challenge (0 mg) has no hydromorphone effect to block, so BASE = 0 and the category probabilities are the intercepts alone. Any value above 12 mg is read as the 18-mg challenge.",
      source_name = "HYD dose (6 mg / 18 mg)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    age_range = "18-55 years",
    age_mean = "34.6 years (SD 8.9)",
    weight_mean = "79.6 kg (SD 11.2)",
    sex_female_pct = 10.3,
    race_ethnicity = c(White = 64.1, `Black/African American` = 30.8, Other = 5.1),
    disease_state = "Non-treatment-seeking adults with moderate-to-severe opioid use disorder (DSM-5), 74.4% using opioids by injection, required to show a positive response to 18 mg hydromorphone at screening.",
    dose_range = "Transmucosal buprenorphine 8-24 mg/day for 2 weeks, then BUP-XR 300 mg subcutaneously on Day 1 and Day 29; hydromorphone challenges (placebo, 6 mg, 18 mg IM) on 3 consecutive days each week through 8 weeks after the second injection.",
    regions = "USA (single centre)",
    biomarkers = "Hydromorphone dose units (1/12 of the morning challenge dose each) chosen over $2.00 on each of 12 progressive-ratio trials (5 to 2,160 mouse clicks per unit).",
    notes = "Phase 2 study NCT02044094 (Nasser 2016). Baseline characteristics in Supplementary Table S3; schedule of clicks in Supplementary Table S1."
  )

  ini({
    # Cumulative logit of the lowest category (0 units) and its increments
    logite0 <- -0.273; label("Intercept alpha_1, cumulative logit of 0 hydromorphone units (unitless)") # Table 1 'alpha1' = -0.273 (RSE 127%)
    logitstep1 <- 1.55; label("Increment delta_1 from alpha_1 to alpha_2 (<= 3 units); logit scale (unitless)") # Table 1 'delta1' = 1.55 (RSE 17%)
    logitstep2 <- 1.91; label("Increment delta_2 from alpha_2 to alpha_3 (<= 6 units); logit scale (unitless)") # Table 1 'delta2' = 1.91 (RSE 16%)
    logitstep3 <- 1.46; label("Increment delta_3 from alpha_3 to alpha_4 (<= 11 units); logit scale (unitless)") # Table 1 'delta3' = 1.46 (RSE 18%)

    # Hydromorphone effect in the absence of buprenorphine (logit scale)
    lbase_hydromorphone_6mg <- log(5.19); label("Hydromorphone 6-mg effect BASE on the cumulative logits without buprenorphine (unitless)") # Table 1 'BASE 6 mg HYD' = 5.19 (RSE 12%)
    lbase_hydromorphone_18mg <- log(4.80); label("Hydromorphone 18-mg effect BASE on the cumulative logits without buprenorphine (unitless)") # Table 1 'BASE 18 mg HYD' = 4.80 (RSE 13%)

    # Buprenorphine fractional blockade fd (sigmoid Emax)
    lec50_hydromorphone_6mg <- log(0.720); label("Buprenorphine concentration giving half blockade of the 6-mg challenge (ng/mL)") # Table 1 'EC50 6 mg HYD' = 0.720 ng/mL (RSE 26%)
    lec50_hydromorphone_18mg <- log(1.44); label("Buprenorphine concentration giving half blockade of the 18-mg challenge (ng/mL)") # Table 1 'EC50 18 mg HYD' = 1.44 ng/mL (RSE 15%)
    hill <- 2.04; label("Hill coefficient of the buprenorphine blockade (unitless)") # Table 1 'gamma' = 2.04 (RSE 27%)
    lemax <- fixed(log(1)); label("Maximal buprenorphine blockade Emax (unitless)") # Table 1 'Emax' = 1 fixed

    # IIV: normal on the intercept (SD shown), log-normal on BASE and EC50
    # (CV% = 100 * sqrt(exp(omega^2) - 1), Table 1 footnote), one random effect
    # each shared by the 6-mg and 18-mg challenges.
    etalogite0 ~ 2.6569 # Table 1 'IIV alpha1' SD = 1.63 (RSE 15%); variance 1.63^2
    etalbase_hydromorphone ~ 0.26516 # Table 1 'IIV BASE' = 55.1 CV% (RSE 26%); log(1 + 0.551^2)
    etalec50 ~ 0.22152 # Table 1 'IIV EC50' = 49.8 CV% (RSE 24%); log(1 + 0.498^2)
  })

  model({
    # Challenge indicators: a placebo challenge carries no hydromorphone
    # effect; 6 mg and 18 mg each have their own BASE and EC50.
    hydromorphone_any <- 0
    if (DOSE_HYDROMORPHONE_MG > 0) hydromorphone_any <- 1
    hydromorphone_18mg <- 0
    if (DOSE_HYDROMORPHONE_MG > 12) hydromorphone_18mg <- 1

    base <- hydromorphone_any *
      (exp(lbase_hydromorphone_6mg) * (1 - hydromorphone_18mg) +
        exp(lbase_hydromorphone_18mg) * hydromorphone_18mg) *
      exp(etalbase_hydromorphone)
    ec50 <- (exp(lec50_hydromorphone_6mg) * (1 - hydromorphone_18mg) +
      exp(lec50_hydromorphone_18mg) * hydromorphone_18mg) *
      exp(etalec50)

    fd <- exp(lemax) * CP_BPN_NGML^hill / (ec50^hill + CP_BPN_NGML^hill)

    lp <- -base * (1 - fd) + etalogite0
    logit_hydromorphone_units_le0 <- logite0 + lp
    logit_hydromorphone_units_le3 <- logite0 + logitstep1 + lp
    logit_hydromorphone_units_le6 <- logite0 + logitstep1 + logitstep2 + lp
    logit_hydromorphone_units_le11 <- logite0 + logitstep1 + logitstep2 + logitstep3 + lp
    prob_hydromorphone_units_le0 <- expit(logit_hydromorphone_units_le0)
    prob_hydromorphone_units_le3 <- expit(logit_hydromorphone_units_le3)
    prob_hydromorphone_units_le6 <- expit(logit_hydromorphone_units_le6)
    prob_hydromorphone_units_le11 <- expit(logit_hydromorphone_units_le11)

    prob_hydromorphone_units_0 <- prob_hydromorphone_units_le0
    prob_hydromorphone_units_1_3 <- prob_hydromorphone_units_le3 - prob_hydromorphone_units_le0
    prob_hydromorphone_units_4_6 <- prob_hydromorphone_units_le6 - prob_hydromorphone_units_le3
    prob_hydromorphone_units_7_11 <- prob_hydromorphone_units_le11 - prob_hydromorphone_units_le6
    prob_hydromorphone_units_12 <- 1 - prob_hydromorphone_units_le11

    # Ordinal endpoint: category 1 = 0 units, 2 = 1-3, 3 = 4-6, 4 = 7-11 and
    # the unlisted category 5 = 12 units (the paper's Y = 1..5).
    hydromorphone_units_cat ~ c(prob_hydromorphone_units_0, prob_hydromorphone_units_1_3, prob_hydromorphone_units_4_6, prob_hydromorphone_units_7_11)
  })
}
