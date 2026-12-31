Fong_2019_vixotrigine_dbp <- function() {
  description <- paste(
    "Concentration-diastolic blood pressure (DBP) linear mixed-effects PD",
    "model for the state- and use-dependent Nav1.7 channel blocker",
    "vixotrigine (formerly BIIB074) in healthy normotensive adults from a",
    "randomized, double-blind, placebo-controlled, 2-period crossover",
    "ambulatory blood pressure monitoring (ABPM) study (vixotrigine 400 mg",
    "twice daily in men or 300 mg twice daily in women for 36 days, or",
    "matching placebo; 3482 paired inpatient concentration-BP observations).",
    "Typical-value structure: dbp = e0 + slope * CP_VIXOTRIGINE_NGML, with",
    "printed slope 0.00111 mmHg/(ng/mL) (Results) and e0 = 73.6 mmHg",
    "back-solved exactly from the authors' Discussion predictions (74.71 mmHg",
    "at 1000 ng/mL and 75.82 mmHg at 2000 ng/mL). In the source NONMEM $PRED",
    "FOCE-I model, intercept carried additive IIV, slope carried exponential",
    "IIV, and residual error was additive (OFV drop 58.029 points versus",
    "exponential residual error), but neither the IIV variances nor the",
    "residual SD are reported numerically; the packaged model is",
    "typical-value only with addSd = fixed(0). PD-only model: vixotrigine",
    "plasma concentration is supplied as a time-varying covariate (the paper",
    "characterizes PK by NCA only). Companion file:",
    "Fong_2019_vixotrigine_sbp.R (systolic BP).",
    sep = " "
  )

  reference <- paste(
    "Fong R, Ballow CH, Naik H, Steiner D, Palmer J, White WB. Effects of a",
    "State- and Use-Dependent Nav1.7 Channel Blocker on Ambulatory Blood",
    "Pressure: A Randomized, Controlled Crossover Study. J Clin Pharmacol.",
    "2019;59(1):90-97. doi:10.1002/jcph.1298.",
    sep = " "
  )

  vignette <- "Fong_2019_vixotrigine"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external vixotrigine plasma-concentration covariate)",
    concentration = "(observation dbp is absolute inpatient ambulatory diastolic blood pressure in mmHg; driving covariate CP_VIXOTRIGINE_NGML is in ng/mL)"
  )

  covariateData <- list(
    CP_VIXOTRIGINE_NGML = list(
      description = "Instantaneous total vixotrigine plasma concentration at the time of each inpatient ABPM reading, supplied as a time-varying covariate from observed plasma samples or an external PK source.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives dbp = e0 + slope * CP_VIXOTRIGINE_NGML. Fong 2019 fitted",
        "inpatient ABPM DBP directly against paired HPLC-MS/MS plasma",
        "concentrations (LLOQ 10 ng/mL, ULOQ 10,000 ng/mL); placebo records",
        "were set to 0 and records with missing PK were excluded",
        "(Supplementary Methods). Repeat-dose geometric mean Cmax was",
        "3990-4030 ng/mL in women (300 mg BID) and 4410-4790 ng/mL in men",
        "(400 mg BID) on days 14 and 35 (Table 2); paired observations in",
        "Supplementary Figure S2 span 0 to ~8770 ng/mL."
      ),
      source_name = "C / x (observed vixotrigine plasma concentration)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 60L,
    n_studies = 1L,
    n_observations = 3482L,
    age_range = "18-65 years (inclusion); mean 34.3 years (SD 11.63)",
    weight_range = ">= 50 kg (inclusion); mean 78.35 kg (SD 13.679); BMI 19-40 kg/m^2 (inclusion), mean 27.07 kg/m^2 (SD 4.009); mean height 169.9 cm (SD 9.23)",
    sex_female_pct = 40,
    race_ethnicity = NA_character_,
    disease_state = "Healthy normotensive adults (without persistent SBP > 140 mmHg or DBP > 90 mmHg).",
    dose_range = paste(
      "Vixotrigine 400 mg twice daily (men) or 300 mg twice daily (women)",
      "orally in the fasted state for 36 days, or matching placebo, in a",
      "2-period crossover separated by a 7-day washout (NCT00955396). Female",
      "participants also received a 400 mg single oral dose 7 days before",
      "period 1 baseline (n = 22 dosed)."
    ),
    regions = "USA (Buffalo Clinical Research Center, Buffalo, New York)",
    notes = paste(
      "Demographics for all 60 enrolled participants (24 women, 36 men) are",
      "from Supplementary Table S2. Ten participants withdrew prematurely",
      "(50 completed both periods; 54 entered the repeat-dose safety and PK",
      "populations; Supplementary Figure S1). Predose Day 1 standing",
      "inpatient DBP (Table 1, n = 54): 78.6 (SD 7.8) mmHg placebo and 77.5",
      "(SD 7.9) mmHg vixotrigine. Inpatient 14-h ABPM and paired PK sampling",
      "occurred on days 14 and 35 plus baseline (Supplementary Table S1);",
      "3482 observations were fitted in NONMEM $PRED (FOCE-I)."
    )
  )

  ini({
    # Fong 2019 Results 'Ambulatory Blood Pressure Monitoring' (p. 95):
    # '... DBP, 0.00111 mm Hg/ng/mL [95%CI, 0.000845-0.00137 mm Hg/ng/mL]'
    slope <- 0.00111
    label("Linear concentration-DBP slope (mmHg/(ng/mL))")

    # Not printed directly in a table; back-solved exactly from Fong 2019
    # Discussion (p. 96): 'at a vixotrigine concentration of 1000 ng/mL ...
    # DBP 74.71 mm Hg, which increases to ... DBP 75.82 mm Hg at a
    # vixotrigine concentration of 2000 [ng]/mL'. Subtracting slope * C
    # yields 74.71 - 1.11 = 73.60 and 75.82 - 2.22 = 73.60 identically;
    # cross-checked against Supplementary Figure S2B (digitized intercept
    # 73.73 mmHg, slope 0.001117).
    e0 <- 73.6
    label("Population intercept on DBP, typical placebo value (mmHg)")

    # Supplementary Methods report additive IIV on intercept, exponential IIV
    # on slope, and an additive residual error model (OFV drop 58.029 vs
    # exponential RUV), with all theta and omega CIs excluding zero, but no
    # omega or sigma estimates are reported numerically.
    addSd <- fixed(0)
    label("Additive residual error SD on DBP; not reported in source (mmHg)")
  })

  model({
    # Fong 2019 Results (p. 95) and Supplementary Methods:
    #   BP = slope * C + intercept (NONMEM $PRED linear direct-effect model)
    dbp <- e0 + slope * CP_VIXOTRIGINE_NGML
    dbp ~ add(addSd)
  })
}
