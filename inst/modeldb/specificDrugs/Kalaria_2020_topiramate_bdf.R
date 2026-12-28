Kalaria_2020_topiramate_bdf <- function() {
  description <- paste(
    "Disease-drug-trial model for the normalized weekly binge-day frequency",
    "(BDF) in obese adults with binge-eating disorder treated with",
    "flexibly titrated oral topiramate (25-600 mg/day) or placebo (Kalaria",
    "2020). No pharmacokinetics: BDF is the baseline times an exponential",
    "placebo response, 1 - Pmax * (1 - exp(-kp * t)), times an inhibitory",
    "dose-response term, 1 - Imax * DOSE / (ID50 + DOSE), with Imax fixed to",
    "1 and DOSE the total daily topiramate dose before each weekly visit;",
    "additive residual error. A linear body-weight submodel (baseline minus",
    "a slope that is 8.99-fold steeper on topiramate) drives an exponential",
    "dropout hazard through the percent change from baseline in body",
    "weight; the dropout-free survival probability is the derived output",
    "`sur`. Sister model for the binge-episode frequency:",
    "Kalaria_2020_topiramate_bef."
  )
  reference <- paste(
    "Kalaria SN, McElroy SL, Gobburu J, Gopalakrishnan M.",
    "An Innovative Disease-Drug-Trial Framework to Guide Binge Eating",
    "Disorder Drug Development: A Case Study for Topiramate.",
    "Clin Transl Sci. 2020;13(1):88-97. doi:10.1111/cts.12682.",
    "Binge-frequency and dropout estimates from Table 1 ('Disease-drug-trial",
    "model' column, normalized weekly binge day frequency); weight-submodel",
    "estimates from Supplementary Table S3."
  )
  vignette <- "Kalaria_2020_topiramate"
  units <- list(
    time = "week",
    dosing = "mg",
    concentration = paste(
      "binge_days: normalized binge days per week;",
      "weight: kg (no drug concentration is modelled)"
    )
  )

  covariateData <- list(
    DOSE_TPM_MGD = list(
      description = "Total daily topiramate dose taken just before each weekly visit",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per-record covariate; 0 in the placebo arm and at",
        "baseline. Kalaria 2020 Results 'Disease-drug model': 'Total daily",
        "dose just prior to each weekly visit was found to be the optimal",
        "drug exposure metric.' Weekly median doses in the source trial were",
        "50, 100, 175, 200, 225 and 250 mg/day at weeks 1, 2, 4, 6, 8 and",
        "10-14 (Supplementary Table S2)."
      ),
      source_name = "DOSE"
    ),
    ON_TREATMENT = list(
      description = "Randomized treatment arm, 1 = topiramate, 0 = placebo",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo)",
      notes = paste(
        "Time-fixed per subject. Acts only on the weight-loss slope of the",
        "weight submodel (Kalaria 2020 Eq. 5, '(1 + beta * (Treatment =",
        "Topiramate))'); the binge-frequency drug effect is driven by",
        "DOSE_TPM_MGD."
      ),
      source_name = "Treatment = Topiramate"
    )
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "Cumulative hazard of trial dropout",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 61L,
    n_studies = 1L,
    age_range = "Adults; mean (SD) age 40.9 (8.2) years topiramate, 40.7 (9.1) years placebo",
    weight_range = "Mean (SD) 120.4 (18.8) kg topiramate, 123.4 (24.4) kg placebo; BMI 44.2 (7.1) and 42.0 (6.7) kg/m^2",
    disease_state = "Binge-eating disorder (DSM-IV criteria) with obesity",
    dose_range = "Oral topiramate flexibly titrated 25-600 mg/day (median 250 mg/day at week 14) or placebo, 14 weeks",
    regions = "Single centre, USA (Ohio, per the author affiliations)",
    notes = paste(
      "Investigator-initiated randomized, double-blind, placebo-controlled",
      "trial (McElroy 2003): 30 topiramate, 31 placebo; 384 binge-frequency",
      "observations. Baseline normalized weekly binge days 4.3 (1.8)",
      "topiramate and 4.8 (1.8) placebo (Supplementary Table S1). 14 of 30",
      "topiramate and 12 of 31 placebo patients did not complete 14 weeks.",
      "Fitted in Phoenix NLME 7 (FOCE-I; Laplace for the dropout part)."
    )
  )

  ini({
    # Kalaria 2020 Table 1, 'Disease-drug-trial model' column, normalized
    # weekly binge day frequency.
    lrbase <- log(4.3); label("Baseline normalized weekly binge-day frequency BSL (day/week)") # Table 1 BDF 'BSL (unit)' 4.3 (95% CI printed '4.6 5-6.12', a typesetting copy of the BEF row)
    pmax <- 0.59; label("Maximum proportional placebo response Pmax (fraction)") # Table 1 BDF 'Pmax' 0.59 (0.49-0.86)
    lkplacebo <- log(0.55); label("Placebo response rate constant kp (1/week)") # Table 1 BDF 'kp (week-1)' 0.55 (0.23-0.94)
    limax <- fixed(log(1)); label("Maximum proportional topiramate effect Imax (fraction)") # Results 'Disease-drug model': Imax estimated ~1 and then fixed to 1
    led50 <- log(227); label("Daily topiramate dose for half the maximal drug effect ID50 (mg/day)") # Table 1 BDF 'ID50 (mg/day)' 227 (125-308); the text says 228 mg

    # Dropout (trial) model, Kalaria 2020 Eq. 4, estimated with the
    # disease-drug model (Table 1).
    lhaz_base <- log(0.044); label("Baseline dropout hazard lambda0 (1/week)") # Table 1 BDF 'lambda0 (week-1)' 0.044 (0.03-0.06)
    cov_wtpctchg_haz <- 0.17; label("Log-hazard coefficient beta1 per percent change from baseline in body weight (1/%)") # Table 1 BDF 'beta1' 0.17 (0.06-0.34)

    # Weight submodel, Kalaria 2020 Eq. 5 and Supplementary Table S3.
    lrbase_weight <- log(119); label("Baseline body weight WTBSL (kg)") # Table S3 'WT BSL (kg)' 119 (114-125)
    slope_weight <- 0.0401; label("Weight-loss slope on placebo; positive = loss (kg/week)") # Table S3 'Slope Placebo' 0.0401 (-0.12-0.19)
    cov_on_treatment_slope_weight <- 7.99; label("Treatment coefficient beta on the weight-loss slope, slope * (1 + beta) on topiramate (unitless)") # Table S3 'Treatment Coefficient (beta)' 7.99 (0.78-19.12)

    # IIV. CV% entries of log-normal parameters converted with
    # omega^2 = log(CV^2 + 1); Pmax has a normal (additive) random effect
    # reported as an SD (Results 'Disease model').
    etalrbase ~ 0.1094 # Table 1 BDF 'IIV BSL (CV%)' 34 -> log(0.34^2 + 1)
    etapmax ~ 0.1089 # Table 1 BDF 'IIV Pmax (SD)' 0.33 -> 0.33^2
    etalkplacebo ~ 0.3524 # Table 1 BDF 'IIV kp (CV%)' 65 -> log(0.65^2 + 1)
    etaled50 ~ 0.5045 # Table 1 BDF 'IIV ID50 (CV%)' 81 -> log(0.81^2 + 1)
    etalrbase_weight ~ 0.03189 # Table S3 'IIV WT BSL (%CV)' 18 -> log(0.18^2 + 1)
    etaslope_weight ~ 0.0784 # Table S3 'IIV Slope Placebo (%CV)' 28, read as an additive normal SD of 0.28 kg/week on the total slope; see vignette

    addSd_binge_days <- 1.10; label("Additive residual SD of normalized weekly binge days (day/week)") # Table 1 BDF 'RUV (additive)' 1.10 (0.96-1.27)
    expSd_weight <- 0.010; label("Residual SD of log body weight, about 1% (unitless)") # Table S3 'RUV (additive)' 0.010 (0.008-0.011), read as additive on log(weight); see vignette
  })

  model({
    # Binge-day frequency (Kalaria 2020 Eq. 3; time in weeks).
    rbase <- exp(lrbase + etalrbase)
    pmax_i <- pmax + etapmax
    kpbo <- exp(lkplacebo + etalkplacebo)
    imax <- exp(limax)
    ed50 <- exp(led50 + etaled50)

    placebo <- 1 - pmax_i * (1 - exp(-kpbo * time))
    drug <- 1 - imax * DOSE_TPM_MGD / (ed50 + DOSE_TPM_MGD)
    binge_days <- rbase * placebo * drug

    # Weight submodel (Eq. 5). The normal random effect acts on the total
    # slope, after the treatment multiplier.
    rbase_weight <- exp(lrbase_weight + etalrbase_weight)
    slope_i <- slope_weight * (1 + cov_on_treatment_slope_weight * ON_TREATMENT) + etaslope_weight
    weight <- rbase_weight - slope_i * time

    # Exponential dropout hazard driven by the percent change from baseline
    # in (predicted) body weight (Eq. 4).
    wtpctchg <- 100 * (weight - rbase_weight) / rbase_weight
    hazard <- exp(lhaz_base + cov_wtpctchg_haz * wtpctchg)
    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)

    binge_days ~ add(addSd_binge_days)
    weight ~ lnorm(expSd_weight)
  })
}
