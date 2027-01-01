Laffont_2022_buprenorphine_craving <- function() {
  description <- paste(
    "Proportional-odds (cumulative-logit) mixed-effects exposure-response",
    "model of current opioid craving on the 0-100 mm Opioid Craving Visual",
    "Analog Scale (OC-VAS), categorised as 0, 1-5, 6-20 and >20 mm, under",
    "monthly subcutaneous extended-release buprenorphine (BUP-XR, SUBLOCADE)",
    "in adults with moderate-to-severe opioid use disorder, from the pivotal",
    "phase 3 double-blind placebo-controlled study NCT02357901 (489",
    "participants). logit P(category <= m) = alpha_m + Emax * C / (EC50 + C)",
    "+ eta, with a 300/100-mg arm factor on the lowest intercept alpha_1 and",
    "a body-mass-index power model on Emax (which explained only about 1% of",
    "the variability and was judged not clinically relevant). The model has",
    "no PK ODE: the buprenorphine plasma concentration CP_BPN_NGML is a",
    "required time-varying input (the authors used individual predictions",
    "from the Jones 2021 BUP-XR popPK model, packaged as",
    "modellib('Jones_2021_buprenorphine'))."
  )
  reference <- paste(
    "Laffont CM, Ngaimisi E, Gopalakrishnan M, Ivaturi V, Young M,",
    "Greenwald MK, Heidbreder C (2022). Buprenorphine exposure levels to",
    "optimize treatment outcomes in opioid use disorder. Front Pharmacol.",
    "13:1052113. doi:10.3389/fphar.2022.1052113.",
    "Parameter estimates from Table 3; model equations from the",
    "Supplementary Material ('Modeling of opioid craving (Phase 3 study)').",
    "Sister models from the same paper:",
    "modellib('Laffont_2022_buprenorphine_opioidUse'),",
    "modellib('Laffont_2022_buprenorphine_dropout'),",
    "modellib('Laffont_2022_buprenorphine_hydromorphoneReinforcement')."
  )
  vignette <- "Laffont_2022_buprenorphine"

  depends <- c("CP_BPN_NGML")

  units <- list(
    time = "h",
    dosing = "N/A (PD-only; buprenorphine plasma concentration is a required input covariate)",
    concentration = "ng/mL (CP_BPN_NGML input covariate); the observation is an ordinal OC-VAS category"
  )

  covariateData <- list(
    CP_BPN_NGML = list(
      description = "Buprenorphine plasma concentration driving the Emax effect on the cumulative logits of craving. Time-varying; supplied per record.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Methods 2.4: individual predicted concentrations from the Jones 2021 BUP-XR / transmucosal popPK model (EBEs). Set to 0 for placebo.",
      source_name = "C_p,ij (Supplementary Material, fd = Emax model of BUP exposure)"
    ),
    REGIMEN_MAINT_100MG = list(
      description = "Randomised to the 300/100-mg BUP-XR regimen (two 300-mg injections followed by four 100-mg monthly maintenance doses); 0 = 300/300-mg regimen or placebo.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (300/300-mg regimen or placebo)",
      notes = "Table 3 reports a separate lowest intercept alpha_1 for the 300/100-mg arm (-1.87) versus the 300/300-mg and placebo arms (-2.41); the model multiplies the reference alpha_1 by -1.87/-2.41 = 0.776 raised to this indicator.",
      source_name = "alpha1 (300/100)"
    ),
    BMI = list(
      description = "Baseline body mass index.",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power model (BMI/25)^0.853 on Emax (Table 3). The reference BMI is not stated by the paper; the cohort median is about 25 kg/m^2 (Supplementary Table S3), used here as the normalising value. The effect explained only about 1% of the variability and was judged not clinically relevant (Results).",
      source_name = "BMI (power model on Emax)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 489L,
    n_studies = 1L,
    age_range = "18-65 years",
    disease_state = "Treatment-seeking adults with moderate-to-severe opioid use disorder (DSM-5); average reported opioid use 11-12 years.",
    sex_female_pct = 33.6,
    race_ethnicity = c(White = 71.3, `Black/African American` = 26.1, Other = 2.0),
    dose_range = "BUP-XR 300/300 mg (six 300-mg injections), 300/100 mg (two 300-mg then four 100-mg), or placebo, every 4 weeks for 24 weeks, after a 1-2 week transmucosal buprenorphine run-in (8-24 mg/day).",
    regions = "USA",
    biomarkers = "Current craving on the 0-100 mm Opioid Craving VAS (0 = no craving at all, 100 = strongest craving ever), categorised 0, 1-5, 6-20, >20 mm.",
    notes = "Phase 3 study NCT02357901 (Haight 2019). 489 of 504 enrolled were included in the concentration-response analyses. 8,345 paired concentration/craving observations (Figure 4). Baseline characteristics in Supplementary Table S3."
  )

  ini({
    # Cumulative logit of the lowest category (0 mm) and the 300/100-mg factor
    logite0 <- -2.41; label("Intercept alpha_1, cumulative logit of OC-VAS 0 mm, 300/300 mg and placebo (unitless)") # Table 3 'alpha1, 300/300 and PBO' = -2.41 (RSE 6.8%)
    cov_regimen_maint_100mg_logite0 <- 0.776; label("Multiplicative factor on alpha_1 for the 300/100-mg arm (unitless)") # Table 3 'alpha1, 300/100' = -1.87; -1.87/-2.41 = 0.776
    # Threshold increments: alpha_2 = alpha_1 + delta_1, alpha_3 = alpha_2 + delta_2
    logitstep1 <- 2.28; label("Increment delta_1 from alpha_1 to alpha_2; logit scale (unitless)") # Table 3 'delta1' = 2.28 (RSE 1.7%)
    logitstep2 <- 1.85; label("Increment delta_2 from alpha_2 to alpha_3; logit scale (unitless)") # Table 3 'delta2' = 1.85 (RSE 2.5%)

    # Emax relationship on the cumulative-logit scale
    lemax <- log(2.87); label("Maximal buprenorphine effect Emax on the cumulative logits of craving (unitless)") # Table 3 'Emax' = 2.87 (RSE 7.2%)
    cov_bmi_emax <- 0.853; label("Power exponent of (BMI/25) on Emax (unitless)") # Table 3 'beta_Emax BMI (power model)' = 0.853 (RSE 37%)
    lec50 <- log(2.45); label("Buprenorphine concentration giving half of Emax (ng/mL)") # Table 3 'EC50' = 2.45 ng/mL (RSE 15%)

    # IIV: additive (normal) on the intercept, log-normal on Emax.
    # Log-normal CV% converted as omega^2 = log(1 + CV^2) (Table 3 footnote).
    etalogite0 ~ 4.41 # Table 3 'IIV alpha1' SD = 2.10 (RSE 4.7%); variance 2.10^2
    etalemax ~ 0.70326 # Table 3 'IIV Emax' = 101 CV% (RSE 7.0%); log(1 + 1.01^2)
  })

  model({
    alpha1 <- logite0 * cov_regimen_maint_100mg_logite0^REGIMEN_MAINT_100MG
    delta1 <- logitstep1
    delta2 <- logitstep2

    # BMI power model on Emax (reference BMI 25 kg/m^2); log-normal IIV.
    emax <- exp(lemax + etalemax) * (BMI / 25)^cov_bmi_emax
    ec50 <- exp(lec50)
    fc <- emax * CP_BPN_NGML / (ec50 + CP_BPN_NGML)

    lp <- fc + etalogite0
    logit_opioid_craving_le0 <- alpha1 + lp
    logit_opioid_craving_le5 <- alpha1 + delta1 + lp
    logit_opioid_craving_le20 <- alpha1 + delta1 + delta2 + lp
    prob_opioid_craving_le0 <- expit(logit_opioid_craving_le0)
    prob_opioid_craving_le5 <- expit(logit_opioid_craving_le5)
    prob_opioid_craving_le20 <- expit(logit_opioid_craving_le20)

    prob_opioid_craving_0 <- prob_opioid_craving_le0
    prob_opioid_craving_1_5 <- prob_opioid_craving_le5 - prob_opioid_craving_le0
    prob_opioid_craving_6_20 <- prob_opioid_craving_le20 - prob_opioid_craving_le5
    prob_opioid_craving_gt20 <- 1 - prob_opioid_craving_le20

    # Ordinal endpoint: category 1 = 0 mm, 2 = 1-5 mm, 3 = 6-20 mm and the
    # unlisted category 4 = >20 mm (the paper's Y = 1..4).
    opioid_craving_cat ~ c(prob_opioid_craving_0, prob_opioid_craving_1_5, prob_opioid_craving_6_20)
  })
}
