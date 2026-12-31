Schmith_2015_alitretinoin_triglyceride <- function() {
  description <- "Longitudinal dose-response model of serum triglycerides during once-daily oral alitretinoin (9-cis retinoic acid) or placebo in adults with severe chronic hand eczema refractory to potent topical corticosteroids (Schmith 2015). Triglycerides (mmol/L) rise from an individual baseline BAS by AL1 * (1 - exp(-AL2 * t)); the maximal increase AL1 is a power function of the daily dose (exponent 1.17, zero on placebo) and both BAS and AL1 increase exponentially with body mass index and age. A fed sample adds 0.111 mmol/L to the baseline coefficient, and females have a 0.251 mmol/L lower baseline. Samples of unknown fed status (the phase II study) are assigned fasted or fed by a two-subpopulation mixture (P(fasted) = 0.574). Exponential IIV on BAS and AL1, proportional residual error. No pharmacokinetic model: the daily dose is a covariate, not a dosing event."
  reference <- paste(
    "Schmith GD, Singh R, Gomeni R, Graff O, Hamedani AG, Troughton JS, Learned SM.",
    "Use of Longitudinal Dose-Response Modeling to Support the Efficacy and",
    "Tolerability of Alitretinoin in Severe Refractory Chronic Hand Eczema (CHE).",
    "CPT Pharmacometrics Syst Pharmacol. 2015;4(4):255-262.",
    "doi:10.1002/psp4.24.",
    sep = " "
  )
  vignette <- "Schmith_2015_alitretinoin_che"
  units <- list(
    time = "day",
    dosing = "(none; the alitretinoin daily dose enters as the DOSE_ALITRETINOIN_MG covariate in mg once daily, not as dosing events)",
    concentration = "mmol/L (serum triglycerides; multiply by 88.57 for mg/dL)"
  )
  covariateData <- list(
    DOSE_ALITRETINOIN_MG = list(
      description = "Once-daily oral alitretinoin dose of the treatment arm",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "0 for placebo. Studied doses 10, 20, 30 and 40 mg once daily (Schmith 2015 Figure 1). Enters as DOSE_ALITRETINOIN_MG^1.17 on the maximal triglyceride increase, so the drug term is zero on placebo.",
      source_name = "DSGP"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Uncentred: enters as exp(theta * BMI) on both the baseline and the maximal increase (Figure S6 control stream). Observed range 14.8-58.4 kg/m^2 (Results).",
      source_name = "BMI"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Uncentred: enters as exp(theta * AGE) on both the baseline and the maximal increase (Figure S6 control stream). Observed range 17-81 years (Results).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Source column SEX with an additive -0.251 mmol/L shift on the baseline coefficient when SEX = 1 (Figure S6: IF(SEX.EQ.1) BB3 = BB2 + THETA(12)). The source does not print the coding; SEX = 1 is read as female because the shift lowers triglycerides and fasting triglycerides are lower in women than in men (see the vignette).",
      source_name = "SEX"
    ),
    FED = list(
      description = "Fed state at the triglyceride sample (1 = fed / unfasted, 0 = fasted)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = "Source column FOOD = 0 (fasted) or 1 (fed); adds 0.111 mmol/L to the baseline coefficient before the BMI and age factors (Figure S6). Ignored when FED_MISSING = 1. 65% of samples were fasted and 18% fed (Results). Here the flag describes the sample, not a dose record.",
      source_name = "FOOD"
    ),
    FED_MISSING = list(
      description = "Fed status of the sample not recorded (1 = unknown, 0 = recorded)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (recorded)",
      notes = "Source column FOOD = 10 (17% of samples, all from the phase II study BAP00003). When 1, the model draws the fed state per subject from a two-subpopulation mixture with P(fasted) = 0.574 ($MIX P(1) = THETA(4)); set to 0 and supply FED for simulations of a known fed state.",
      source_name = "FOOD"
    )
  )
  population <- list(
    species = "human",
    n_subjects = 1697L,
    n_studies = 4L,
    n_observations = 9373L,
    age_range = "17-81 years (efficacy dataset; the triglycerides dataset had 'a wide range of ages')",
    weight_range = "42.8-169 kg (efficacy dataset)",
    bmi_range = "14.8-58.4 kg/m^2 (efficacy dataset)",
    sex_female_pct = 44,
    race_ethnicity = "not reported",
    disease_state = "severe chronic hand eczema (CHE) refractory to potent topical corticosteroids (phase III); moderate-to-severe CHE (phase II BAP00003)",
    dose_range = "alitretinoin 10 or 30 mg once daily or placebo for 12-24 weeks (phase III BAP00089, BAP00091, BAP01346); 10, 20 or 40 mg once daily or placebo for 12 weeks (phase II BAP00003, 291 subjects)",
    regions = "North America and Europe",
    co_medication = "statins in about 8-9% of subjects; 5-6% diabetic",
    notes = "Schmith 2015 Results ('Triglycerides dose-response analyses') and Figure 1. Triglycerides were sampled fasted (65%), fed (18%) or with unknown fed status (17%). The model was developed on a random 70% model-development subset and validated on the remaining 30%. The sex split (56% male) is reported for the efficacy dataset."
  )
  paper_specific_parameters <- c("prob_fasted")

  ini({
    # Figure S6 control stream ($PRED) with the final estimates of Table S6.
    # Units: triglycerides in mmol/L (Figure S7 GoF axes run to 30; the
    # Figure S8 VPC is drawn in mg/dL around a placebo median of about
    # 130 mg/dL = 1.5 mmol/L, which BAS reproduces).
    lrbase <- log(0.656)
    label("Baseline triglyceride coefficient at BMI = 0, AGE = 0, fasted, male; BAS, THETA(1) (mmol/L)") # Table S6 BAS = 0.656 (RSE 8%)
    lemax <- log(0.0011)
    label("Maximal triglyceride increase coefficient per mg^1.17 at BMI = 0, AGE = 0; AL1, THETA(2) (mmol/L)") # Table S6 AL1 = 0.0011 (RSE 76%)
    lkdelay <- log(0.131)
    label("First-order rate constant of the approach to the maximal increase; AL2, THETA(3) (1/day)") # Table S6 AL2 = 0.131 (RSE 65%)
    prob_fasted <- 0.574
    label("Mixture probability that a sample of unknown fed status is fasted; $MIX P(1), THETA(4) (fraction)") # Table S6 'PROB (Fed or Fasted)' = 0.574 (RSE 38%)
    cov_fed_rbase <- 0.111
    label("Additive fed-state shift of the baseline coefficient; THETA(5) (mmol/L)") # Table S6 'Effect of Food on BAS' = 0.111 (RSE 16%)
    cov_fed_emax <- fixed(0)
    label("Additive fed-state shift of the maximal-increase coefficient; THETA(6), not in the final model (mmol/L)") # Figure S6 A1 = A0 + THETA(6); THETA(6) has no row in Table S6
    cov_dose_alitretinoin_mg_emax <- 1.17
    label("Power exponent of the daily dose on the maximal increase; THETA(7) (unitless)") # Table S6 'Effect of Dose on AL1' = 1.17 (RSE 16%)
    cov_bmi_rbase <- 0.0227
    label("Exponential BMI coefficient on the baseline; THETA(8) (1/(kg/m^2))") # Table S6 'Effect of BMI on BAS' = 0.0227 (RSE 11%)
    cov_bmi_emax <- 0.0378
    label("Exponential BMI coefficient on the maximal increase; THETA(9) (1/(kg/m^2))") # Table S6 'Effect of BMI on AL1' = 0.0378 (RSE 27%)
    cov_age_rbase <- 0.00493
    label("Exponential age coefficient on the baseline; THETA(10) (1/year)") # Table S6 'Effect of Age on BAS' = 0.00493 (RSE 21%)
    cov_age_emax <- 0.0214
    label("Exponential age coefficient on the maximal increase; THETA(11) (1/year)") # Table S6 'Effect of Age on AL1' = 0.0214 (RSE 26%)
    cov_sexf_rbase <- -0.251
    label("Additive female shift of the baseline; THETA(12) (mmol/L)") # Table S6 'Effect of Gender on BAS' = -0.251 (RSE 16%)

    # Table S6 'Magnitude of intersubject variability' 41.4% (BAS) and 85.1%
    # (AL1), read as 100 * sqrt(OMEGA) -- the same convention under which
    # the companion efficacy model's Table S3 variabilities reproduce the
    # paper's simulated response rates (see the vignette).
    etalrbase ~ 0.171396 # Table S6 IIV on BAS 41.4% -> omega^2 = 0.414^2
    etalemax ~ 0.724201 # Table S6 IIV on AL1 85.1% -> omega^2 = 0.851^2

    propSd <- 0.287
    label("Proportional residual error SD (fraction)") # Table S6 'Magnitude of Residual Error' 28.7%; Figure S6 Y = F + F*ERR(1)
  })
  model({
    # Fed state of the sample: recorded (FED) or, when unrecorded, a per-subject
    # draw from the two-subpopulation mixture (Figure S6 $MIX: MIXNUM 1 =
    # fasted with P(1) = THETA(4), MIXNUM 2 = fed).
    fed_mix <- mix(0, prob_fasted, 1)
    fed <- FED * (1 - FED_MISSING) + fed_mix * FED_MISSING

    # Figure S6: B1 = B0 + THETA(5)*fed, A1 = A0 + THETA(6)*fed
    b1 <- exp(lrbase) + cov_fed_rbase * fed
    a1 <- exp(lemax) + cov_fed_emax * fed
    # AA1 = A1 * DSGP**THETA(7); zero on placebo
    aa1 <- a1 * DOSE_ALITRETINOIN_MG^cov_dose_alitretinoin_mg_emax
    # BB2 = B1 * EXP(THETA(8)*BMI) * EXP(THETA(10)*AGE)
    bb2 <- b1 * exp(cov_bmi_rbase * BMI) * exp(cov_age_rbase * AGE)
    # AA2 = AA1 * EXP(THETA(9)*BMI) * EXP(THETA(11)*AGE)
    aa2 <- aa1 * exp(cov_bmi_emax * BMI) * exp(cov_age_emax * AGE)
    # IF (SEX.EQ.1) BB3 = BB2 + THETA(12)
    bb3 <- bb2 + cov_sexf_rbase * SEXF

    rbase <- bb3 * exp(etalrbase)
    emax <- aa2 * exp(etalemax)
    kdelay <- exp(lkdelay)

    # Eq. 1 / Figure S6: TRI = BAS + AL1 * (1 - exp(-AL2 * TIME)), TIME in days
    # since the first dose.
    triglyceride <- rbase + emax * (1 - exp(-kdelay * t))
    triglyceride ~ prop(propSd)
  })
}
