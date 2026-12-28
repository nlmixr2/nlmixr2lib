Green_2014_tafenoquine_QTcF <- function() {
  description <- paste(
    "Direct-effect concentration-QTcF (exposure-response) model for",
    "tafenoquine, with moxifloxacin as the positive control, in healthy",
    "volunteers (Green 2014, thorough QT study). The Fridericia-corrected QT",
    "interval (QTcF, ms) is the sum of a sex- and race-dependent off-treatment",
    "baseline, a drug-free circadian placebo term built from two additive",
    "cosine functions (an 8-hour and a 24-hour cycle), and a direct linear",
    "drug effect that adds one slope per drug on the time-matched plasma",
    "concentration. The tafenoquine and moxifloxacin plasma concentrations are",
    "supplied as time-varying covariates (CP_TAFENOQUINE_NGML,",
    "CP_MOXIFLOXACIN_NGML); the paper reports only non-compartmental PK, so no",
    "structural PK model is fitted here and the model carries no ODE state.",
    "Additive between-subject variability sits on the baseline, on both",
    "circadian amplitudes and acrophases, and on the moxifloxacin slope; the",
    "residual error is additive."
  )
  reference <- paste(
    "Green JA, Patel AK, Patel BR, Hussaini A, Harrell EJ, McDonald MJ,",
    "Carter N, Mohamed K, Duparc S, Miller AK (2014).",
    "Tafenoquine at therapeutic concentrations does not prolong",
    "Fridericia-corrected QT interval in healthy subjects.",
    "J Clin Pharmacol 54(9):995-1005.",
    "doi:10.1002/jcph.302.",
    sep = " "
  )
  vignette <- "Green_2014_tafenoquine_QTcF"
  paper_specific_parameters <- c("acrophase_8h")
  units <- list(
    time = "h",
    dosing = "n/a (no dose events; drug exposure enters as covariate concentrations)",
    concentration = "ng/mL (driving tafenoquine and moxifloxacin concentrations; the QTcF output is in ms)"
  )

  covariateData <- list(
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male). The reference baseline 'Baseline male white+' in Green 2014 Table 3 is the male, non-black cell.",
      notes = "Time-fixed per subject. Adds a constant (additive, ms) shift to the QTcF baseline: female subjects carry a +11 ms higher baseline than male subjects of the same race (Table 3: 'Baseline female white+' 410 ms vs 'Baseline male white+' 399 ms; 'Baseline female black race' 401 ms vs 'Baseline male black race' 391 ms).",
      source_name = "sex"
    ),
    RACE_BLACK = list(
      description = "Black / African American race indicator (1 = black, 0 = all other ethnicities)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all other ethnicities; Green 2014 labels the reference group 'white+' = 'white plus all other ethnicities except black').",
      notes = "Time-fixed per subject. Green 2014 modelled race as 'two groups, black and all others' (Results, PK/PD Model). Adds a constant (additive, ms) shift to the QTcF baseline: black subjects carry an -8 ms lower baseline than non-black subjects of the same sex (Table 3: 'Baseline male black race' 391 ms vs 'Baseline male white+' 399 ms).",
      source_name = "race (two groups, black and all others)"
    ),
    CP_TAFENOQUINE_NGML = list(
      description = "Instantaneous tafenoquine plasma concentration supplied as a time-varying covariate",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "The direct-effect driver of the tafenoquine limb. Green 2014 fitted QTcF against the time-matched observed plasma concentration (no PK model; NCA only, Table 2). The in-model term divides by 1000 to convert ng/mL to ug/mL because the published slope is in ms per ug/mL. Set to 0 for placebo and moxifloxacin-only records. Observed geometric-mean Cmax 186 ng/mL (300 mg), 422 ng/mL (600 mg), 724 ng/mL (1200 mg) (Table 2).",
      source_name = "tafenoquine plasma concentration"
    ),
    CP_MOXIFLOXACIN_NGML = list(
      description = "Instantaneous moxifloxacin plasma concentration supplied as a time-varying covariate",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "The direct-effect driver of the moxifloxacin (positive-control) limb. The in-model term divides by 1000 to convert ng/mL to ug/mL because the published slope is in ms per ug/mL. Set to 0 for placebo and tafenoquine-only records. Observed geometric-mean Cmax 1554 ng/mL after 400 mg with food (Table 2); exposure was ~50% lower than fasted literature values.",
      source_name = "moxifloxacin plasma concentration"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 260L,
    n_studies = 1L,
    age_range = "18-65 years (inclusion criterion)",
    weight_range = "men >=50 kg, women >=45 kg; BMI 18.5-31.0 kg/m2 (inclusion criteria)",
    sex_female_pct = NA_real_,
    race_ethnicity = "Black and all other ethnicities (race modelled as a two-group covariate)",
    disease_state = "Healthy volunteers",
    dose_range = paste(
      "Parallel groups of placebo, tafenoquine 300, 600 or 1200 mg, or",
      "moxifloxacin 400 mg (positive control). Tafenoquine 1200 mg was split",
      "400 mg/day on Days 1-3; 300 and 600 mg and moxifloxacin were given on",
      "Day 3. All doses with food. 52 subjects targeted per group."
    ),
    regions = "United States (two PAREXEL centers: Glendale CA and Baltimore MD)",
    notes = paste(
      "Phase 1, single-blind, randomized, placebo- and active-controlled",
      "parallel-group thorough QT study (NCT01928914; GSK 114582), conducted",
      "July 2011 to June 2012. QTcF derived from 12-lead continuous Holter",
      "(triplicate ECGs at 14 post-final-dose time points over 72 h). The",
      "PK/PD model was fit in NONMEM 7 to subjects with evaluable",
      "concentrations and time-matched ECGs. Evaluable NCA N per arm: 51/52/51",
      "(tafenoquine 300/600/1200 mg) and 52 (moxifloxacin); n_subjects is the",
      "approximate pooled evaluable total."
    )
  )

  ini({
    # Baseline QTcF (off-treatment drug-free average) with additive (ms) sex and
    # race shifts. Green 2014 Table 3 reports the four covariate cells directly;
    # the reference cell is male, non-black ('Baseline male white+').
    rbase <- 399
    label("Baseline QTcF in male non-black subjects (ms)") # Table 3 'Baseline male white+' = 399 ms (RSE 0.3%)
    cov_sexf_rbase <- 11
    label("Additive female shift on baseline QTcF (ms)") # Table 3 'Baseline female white+' 410 - 'Baseline male white+' 399 = +11 ms
    cov_race_black_rbase <- -8
    label("Additive black-race shift on baseline QTcF (ms)") # Table 3 'Baseline male black race' 391 - 'Baseline male white+' 399 = -8 ms

    # Circadian placebo term: two additive cosine cycles (truncated Fourier
    # series), Green 2014 Supplementary Appendix S1: AMP * cos[(2*pi/n)*(t - PS)].
    amp_8h <- 4.2
    label("Amplitude of the 8-hour circadian cosine (ms)") # Table 3 'Amplitude 8 h' = 4.2 ms (RSE 3.5%)
    acrophase_8h <- -10.1
    label("Phase shift (peak time) of the 8-hour circadian cosine (h)") # Table 3 'tmax 8 h' = -10.1 h (RSE 0.4%)
    amp_24h <- 4.0
    label("Amplitude of the 24-hour circadian cosine (ms)") # Table 3 'Amplitude 24 h' = 4.0 ms (RSE 4.1%)
    acrophase_24h <- -4.5
    label("Phase shift (peak time) of the 24-hour circadian cosine (h)") # Table 3 'tmax 24 h' = -4.5 h (RSE 3.2%)

    # Direct linear drug effect: one slope per drug, ms per (ug/mL).
    slope_tafenoquine <- 0.5
    label("Linear slope of QTcF on tafenoquine concentration (ms*mL/ug)") # Table 3 'Tafenoquine slope' = 0.5 ms per ug/mL (RSE 175%; bootstrap 95% CI -1.0, 2.3)
    slope_moxifloxacin <- 3.1
    label("Linear slope of QTcF on moxifloxacin concentration (ms*mL/ug)") # Table 3 'Moxifloxacin slope' = 3.1 ms per ug/mL (RSE 17.0%; bootstrap 95% CI 2.3, 4.0)

    # Between-subject variability: additive, in each parameter's own units. The
    # Table 3 IIV column is headed '%CV', but the magnitudes are the omega
    # scaling factors in native units (as in Minocha_2019_placebo_QTcF), not
    # percentages: a 13.9% CV on a ~399 ms baseline would be a ~55 ms SD and a
    # ~180 ms-wide 90% prediction interval, which the Figure 2 VPC (band ~55 ms
    # wide) refutes; a 13.9 ms additive SD reproduces it. variance = value^2.
    etarbase ~ 193.21 # Table 3 IIV '%CV (baseline)' = 13.9 -> 13.9^2 ms^2 (additive SD 13.9 ms)
    etaamp_8h ~ 0.81 # Table 3 IIV '%CV (amplitude 8 h)' = 0.9 -> 0.9^2 ms^2
    etaacrophase_8h ~ 0.16 # Table 3 IIV '%CV (tmax 8 h)' = 0.4 -> 0.4^2 h^2
    etaamp_24h ~ 2.56 # Table 3 IIV '%CV (amplitude 24 h)' = 1.6 -> 1.6^2 ms^2
    etaacrophase_24h ~ 1.44 # Table 3 IIV '%CV (tmax 24 h)' = 1.2 -> 1.2^2 h^2
    etaslope_moxifloxacin ~ 9.0 # Table 3 IIV '%CV (moxifloxacin slope)' = 3.0 -> 3.0^2 (ms per ug/mL)^2

    # Residual error: additive, ms.
    addSd <- 5.7
    label("Additive residual error on QTcF (ms)") # Table 3 'Random residual variability (ms)' = 5.7 (RSE 2.8%)
  })

  model({
    # Baseline with deterministic additive sex and race shifts and additive IIV.
    rbase_i <- rbase + cov_sexf_rbase * SEXF + cov_race_black_rbase * RACE_BLACK +
      etarbase

    # Circadian placebo: an 8-hour plus a 24-hour cosine. Acrophases are
    # negative; additive IIV needs no sign constraint.
    amp_8h_i <- amp_8h + etaamp_8h
    acrophase_8h_i <- acrophase_8h + etaacrophase_8h
    amp_24h_i <- amp_24h + etaamp_24h
    acrophase_24h_i <- acrophase_24h + etaacrophase_24h
    circ_8h <- amp_8h_i * cos(2 * pi * (t - acrophase_8h_i) / 8)
    circ_24h <- amp_24h_i * cos(2 * pi * (t - acrophase_24h_i) / 24)

    # Direct linear drug effect. Slopes are ms per (ug/mL); the covariate
    # concentrations are ng/mL, hence the /1000 conversion.
    slope_moxi_i <- slope_moxifloxacin + etaslope_moxifloxacin
    drug_effect <- slope_tafenoquine * (CP_TAFENOQUINE_NGML / 1000) +
      slope_moxi_i * (CP_MOXIFLOXACIN_NGML / 1000)

    QTcF <- rbase_i + circ_8h + circ_24h + drug_effect
    QTcF ~ add(addSd)
  })
}
