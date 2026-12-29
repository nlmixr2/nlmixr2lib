Eissing_2027_finerenone_potassium <- function() {
  description <- paste(
    "Sequential PK/PD indirect-response model for the effect of oral",
    "finerenone on serum potassium in adults with heart failure and mildly",
    "reduced or preserved ejection fraction (FINEARTS-HF; Eissing 2027).",
    "Finerenone steady-state exposure AUCss = F * DOSE / CL inhibits the",
    "first-order potassium loss rate kout through a sigmoid Emax term (Hill",
    "fixed to 1), raising serum potassium toward a plateau; the maximum",
    "effect is a ~7.7% rise. Baseline serum potassium and Emax both decrease",
    "with higher eGFR, so patients with higher eGFR on 40 mg have a smaller",
    "change from baseline than lower-eGFR patients on 20 mg. A proportional",
    "annual disease-progression slope (zero in placebo), Box-Cox-transformed",
    "IIV on baseline, proportional IIV on Emax, and a proportional residual",
    "error (a Gaussian approximation of the paper's Student-t, df 6.48).",
    "The finerenone PK layer is reduced to the typical",
    "apparent clearance 23.3 L/h (Eissing_2027_finerenone)."
  )
  reference <- paste(
    "Eissing T, Mc Causland FR, Vaduganathan M, Goulooze SC, Marostica E,",
    "Berkhout J, van den Berg P, Snelder N, Claggett BL, McMurray JJV,",
    "Solomon SD, Garmann D, Lippert J, Brinker M. Dose-Exposure-Response",
    "Analysis of Finerenone on Serum Potassium and Cardiovascular Outcomes",
    "Among Patients With Heart Failure: Insights From FINEARTS-HF. Diabetes",
    "Obes Metab. 2027. doi:10.1111/dom.71493.",
    "Serum potassium parameter values are Supplementary Table S2 (final",
    "PK/PD potassium model) and the FINEARTS-HF potassium NONMEM control",
    "stream in the Supporting Information. Table 1 of the paper tabulates the",
    "predicted serum potassium and change from baseline by CKD stage.",
    sep = " "
  )
  vignette <- "Eissing_2027_finerenone"
  units <- list(
    time = "h",
    dosing = "(oral finerenone, mg)",
    concentration = "mmol/L (serum potassium; the exposure driver AUCss is in mg*h/L)"
  )

  paper_specific_parameters <- c(
    "bxpar_basek",
    "jap_resvar_pct",
    "lbasek",
    "tslope_active",
    "tslope_placebo"
  )

  compartmentData <- list(
    depot = list(analyte = "finerenone", units = "mg", specimen = "administration site", verified = TRUE),
    serum_k = list(analyte = "potassium", units = "mmol/L", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CRCL_BASE = list(
      description = "Baseline CKD-EPI estimated glomerular filtration rate (eGFR-EPI), time-fixed",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on baseline serum potassium (exponent -0.0274) and on Emax (exponent -0.339), both referenced to 61 mL/min/1.73 m^2 (FINEARTS-HF median; NONMEM code EGFREPI0, medEgfr = 61).",
      source_name = "EGFREPI0"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on Emax (exponent 0.653) referenced to 73 years (FINEARTS-HF median; NONMEM code medAge = 73).",
      source_name = "AGE"
    ),
    UACR = list(
      description = "Baseline urine albumin-to-creatinine ratio",
      units = "mg/g",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on Emax (exponent 0.0441) referenced to 18 mg/g (FINEARTS-HF median; NONMEM code UACR0, medUacr = 18).",
      source_name = "UACR0"
    ),
    T_LAST_HF = list(
      description = "Time since the last heart-failure event prior to randomization",
      units = "days",
      type = "continuous",
      reference_category = NULL,
      notes = "Banded in the source (NONMEM code HFE). Enters baseline potassium with a multiplicative factor 1 + (-0.00724) when the event was <= 270 days before randomization, and Emax with 1 + 0.119 when the event was <= 180 days before randomization; subjects with no prior heart-failure event (or no information) are the reference. Supply the continuous days since the last event; a subject with no prior event takes a sentinel value above all bands (e.g. 9999).",
      source_name = "HFE"
    ),
    SEXF = list(
      description = "Female-sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Multiplicative effect 1 + (-0.00746) on baseline potassium in females. Source codes SEX = 1 (male), 2 (female); SEXF = SEX - 1.",
      source_name = "(SEX - 1)"
    ),
    RACE_JAPANESE = list(
      description = "Japanese-heritage race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Japanese)",
      notes = "Lowers typical baseline potassium by 3.13% (fixed; NONMEM RACA = 3.2) and scales the proportional residual variance to 90.1% of the non-Japanese value. Source data column RACA = 3.2 codes Japanese; RACE_JAPANESE = (RACA == 3.2).",
      source_name = "(RACA == 3.2)"
    ),
    DIS_AF = list(
      description = "Atrial-fibrillation indicator at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no atrial fibrillation)",
      notes = "Multiplicative effect 1 + (-0.0124) on baseline potassium. Source NONMEM code ARTFIB = 1.",
      source_name = "ARTFIB"
    ),
    CONMED_THIAZIDE = list(
      description = "Concomitant thiazide-diuretic use",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no thiazide)",
      notes = "Multiplicative effect 1 + (-0.0138) on baseline potassium. Source NONMEM code TLDIURE = 1 (thiazide diuretic).",
      source_name = "TLDIURE"
    ),
    CONMED_RAS_INHIBITOR = list(
      description = "Concomitant renin-angiotensin system blocker use",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no RAS blocker)",
      notes = "Multiplicative effect 1 + 0.0202 on baseline potassium. ACE inhibitors and angiotensin receptor blockers pooled. Source NONMEM code ACRBRNIN = 1.",
      source_name = "ACRBRNIN"
    ),
    CONMED_POTASSIUM_SUPP = list(
      description = "Concomitant potassium-supplement use",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no potassium supplement)",
      notes = "Multiplicative effect 1 + (-0.0252) on baseline potassium. Source NONMEM code POTASSUP = 1.",
      source_name = "POTASSUP"
    ),
    DIS_DIAB = list(
      description = "Diabetes-mellitus indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no diabetes)",
      notes = "Multiplicative effect 1 + 0.0123 on baseline potassium. Source NONMEM code DIABS = 1 (present).",
      source_name = "(DIABS == 1)"
    ),
    ON_TREATMENT = list(
      description = "Active-treatment arm indicator (1 = randomised to finerenone, 0 = placebo)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo)",
      notes = "Per-subject, time-fixed. Selects the annual disease-progression slope on serum K: the placebo value (0/year, fixed) vs the active-arm value (-0.00386/year). Source NONMEM code applies the active slope when TREA < 3 (active arm) and TAFD > 0; ON_TREATMENT = (TREA < 3).",
      source_name = "(TREA < 3)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6001L,
    n_studies = 1L,
    n_observations = 123720L,
    age_range = "40 years or older (eligibility); median 73 years (NONMEM medAge)",
    disease_state = "Symptomatic heart failure with mildly reduced or preserved ejection fraction (HFmrEF/HFpEF; LVEF >= 40%). Mean eGFR 62 +/- 20 mL/min/1.73 m^2; median eGFR 61 (NONMEM medEgfr). Eligibility required serum potassium <= 5.0 mmol/L.",
    dose_range = "Oral finerenone once daily with eGFR- and potassium-guided titration (10/20/40 mg). Mean prescribed dose 26 +/- 11 mg/day.",
    regions = "Global multinational phase 3 trial (FINEARTS-HF).",
    notes = "The serum-potassium PK/PD model was fitted to 123,720 serum potassium measurements using individual post hoc finerenone PK. Hyperkalemia (> 5.5 mmol/L) frequency was 4.3% at 10 mg, 2.7% at 20 mg and 1.5% at 40 mg under protocol titration. Table 1 of the paper tabulates predicted potassium and change from baseline by CKD stage (median eGFR 96/72/48/27, AUCss 1.528/1.676/0.930/1.106 mg*h/L)."
  )

  ini({
    # Finerenone apparent clearance, reduced to the typical value from the
    # FINEARTS-HF popPK fit (Eissing_2027_finerenone). AUCss = F * DOSE / CL.
    lcl <- fixed(log(23.3)); label("Typical finerenone apparent clearance CL/F (L/h)") # Eissing 2027 Table S1 'CL/F (L/h)' = 23.3 (typical clearance used in Table 1 / Figure captions)
    lfdepot <- fixed(log(1)); label("Relative bioavailability anchor (fraction)") # Eissing 2027 Table S1 'Relative bioavailability (fixed)' = 1

    # Serum potassium indirect-response model: final Supplementary Table S2
    # estimates (NOT the interim control-stream initials).
    lbasek <- log(4.37); label("Typical baseline serum potassium (mmol/L)") # Table S2 'BSL (mmol/L)' = 4.37; code TH2
    lkin <- log(0.0153); label("Zero-order serum potassium production rate kin (mmol/L/h)") # Table S2 'kin (mmol/L/hr)' = 0.0153; code TH3
    lemax <- log(0.0715); label("Maximum fractional drug effect Emax on kout (fraction)") # Table S2 'Emax' = 0.0715; code TH4
    lec50 <- log(0.471); label("EC50 of finerenone AUCss on kout (mg*h/L)") # Table S2 'EC50 (mg*hr/L)' = 0.471; code TH5
    lhill <- fixed(log(1)); label("Hill coefficient on AUCss (unitless)") # Table S2 'HILL of AUC effect on kout' = 1 FIX; code TH6

    bxpar_basek <- -1.70; label("Box-Cox shape parameter on the exponential IIV of baseline K (unitless)") # Table S2 'Shape parameter Box-Cox transformation exponential IIV on BSL' = -1.70; code TH9

    # Disease-progression slopes are carried on the natural scale (the placebo
    # slope is exactly zero and the active slope is negative, so neither can be
    # log-transformed).
    tslope_placebo <- fixed(0); label("Annual proportional disease-progression slope on serum K, placebo arm (1/year)") # Table S2 'TSLOPE in placebo arm (/year)' = 0 FIX; code TH10
    tslope_active <- -0.00386; label("Annual proportional disease-progression slope on serum K, active arm (1/year)") # Table S2 'TSLOPE in active treatment arm (/year)' = -0.00386; code TH11

    # Covariate effects
    cov_egfr_baseK <- -0.0274; label("Power exponent of (CRCL_BASE / 61) on baseline serum K (unitless)") # Table S2 'Effect of EGFREPI0 on BSL' = -0.0274; code TH12
    cov_egfr_emax <- -0.339; label("Power exponent of (CRCL_BASE / 61) on Emax (unitless)") # Table S2 'Effect of EGFREPI0 on Emax' = -0.339; code TH13
    cov_jap_baseK_pct <- fixed(-3.13); label("Japanese percent shift on baseline serum K (%)") # Table S2 'Relative difference in BSL with Japanese ethnicity (%)' = -3.13 FIX; code TH14
    cov_af_baseK <- -0.0124; label("Multiplicative deviation on baseline K for atrial fibrillation (unitless)") # Table S2 'Effect of Atrial Fibrillation on BSL' = -0.0124; code TH16
    cov_thiazide_baseK <- -0.0138; label("Multiplicative deviation on baseline K for thiazide diuretics (unitless)") # Table S2 'Effect of co-medication thiazide diuretics on BSL' = -0.0138; code TH17
    cov_ras_baseK <- 0.0202; label("Multiplicative deviation on baseline K for RAS blockers (unitless)") # Table S2 'Effect of co-medication RAS blockers on BSL' = 0.0202; code TH18
    cov_ksupp_baseK <- -0.0252; label("Multiplicative deviation on baseline K for potassium supplements (unitless)") # Table S2 'Effect of co-medication potassium supplements on BSL' = -0.0252; code TH19
    cov_dm_baseK <- 0.0123; label("Multiplicative deviation on baseline K for diabetes mellitus (unitless)") # Table S2 'Effect of Diabetes Mellitus on BSL' = 0.0123; code TH20
    cov_sexf_baseK <- -0.00746; label("Multiplicative deviation on baseline K for female sex (unitless)") # Table S2 'Effect of female sex on BSL' = -0.00746; code TH21
    cov_timehf_baseK <- -0.00724; label("Multiplicative deviation on baseline K for a HF event <= 270 days before randomization (unitless)") # Table S2 'Effect of Timing of last HF event prior to randomization on BSL' = -0.00724; code TH22 (HFE 1-4)
    cov_age_emax <- 0.653; label("Power exponent of (AGE / 73) on Emax (unitless)") # Table S2 'Effect of Age on Emax' = 0.653; code TH23
    cov_timehf_emax <- 0.119; label("Multiplicative deviation on Emax for a HF event <= 180 days before randomization (unitless)") # Table S2 'Effect of Timing of last HF event prior to randomization on Emax' = 0.119; code TH24 (HFE 1-3)
    cov_uacr_emax <- 0.0441; label("Power exponent of (UACR / 18) on Emax (unitless)") # Table S2 'Effect of UACR0 on Emax' = 0.0441; code TH25

    # Residual-model refinement: Japanese subjects scale the proportional
    # residual variance. (The source also estimates a -2.23% mean offset of
    # local-lab vs central-lab potassium, NONMEM TH8; central lab is the
    # reference simulated here, so that per-observation offset is omitted and
    # documented in the vignette.)
    jap_resvar_pct <- fixed(90.1); label("Percent of the proportional residual variance in Japanese subjects (%)") # Table S2 'Relative sigma with Japanese ethnicity (%)' = 90.1; code TH15

    # Inter-individual variability (2x2 block on baseline and Emax)
    etalbasek + etalemax ~ c(
      0.00559,
      -0.0351, 1.09
    ) # Table S2 'omega^2 BSL (exponential)' = 0.00559; 'omega BSL x Emax (proportional)' cov = -0.0351; 'omega^2 Emax (proportional)' = 1.09

    # Proportional residual error. The paper uses a Student-t proportional
    # residual with df = 6.48 (Table S2); df this high is close to normal, so
    # it is approximated here by a Gaussian proportional residual (the same
    # approximation the sibling Goulooze 2022 finerenone-potassium model uses),
    # documented in the vignette.
    propSd <- sqrt(0.00429); label("Proportional residual SD on serum potassium (fraction)") # Table S2 'sigma^2 prop. scalar of residual error' = 0.00429; code TH1 (paper df = 6.48, Gaussian approximation used here)
  })
  model({
    ref_egfr <- 61
    ref_age <- 73
    ref_uacr <- 18

    cl <- exp(lcl)

    # Typical baseline potassium with covariate effects (NONMEM TVBSL).
    # TimeHFBSL carries the effect only when a HF event occurred <= 270 days
    # before randomization (sentinel value above the band = no event = ref).
    timehf_baseK <- 1 + cov_timehf_baseK * (T_LAST_HF <= 270)
    baseK_typ <- exp(lbasek) *
      (CRCL_BASE / ref_egfr)^cov_egfr_baseK *
      (1 + RACE_JAPANESE * cov_jap_baseK_pct / 100) *
      (1 + DIS_AF * cov_af_baseK) *
      (1 + CONMED_THIAZIDE * cov_thiazide_baseK) *
      (1 + CONMED_RAS_INHIBITOR * cov_ras_baseK) *
      (1 + CONMED_POTASSIUM_SUPP * cov_ksupp_baseK) *
      (1 + DIS_DIAB * cov_dm_baseK) *
      (1 + SEXF * cov_sexf_baseK) *
      timehf_baseK

    # Box-Cox-transformed individual baseline (NONMEM ETATR / BSL).
    etatr <- (exp(etalbasek)^bxpar_basek - 1) / bxpar_basek
    baseK <- baseK_typ * exp(etatr)

    kin <- exp(lkin)
    kout <- kin / baseK

    # Typical Emax with covariate effects (NONMEM TVEMAX); Emax carries a
    # proportional IIV.
    timehf_emax <- 1 + cov_timehf_emax * (T_LAST_HF <= 180)
    emax_typ <- exp(lemax) *
      (CRCL_BASE / ref_egfr)^cov_egfr_emax *
      (AGE / ref_age)^cov_age_emax *
      timehf_emax *
      (UACR / ref_uacr)^cov_uacr_emax
    emax <- emax_typ * (1 + etalemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Annual proportional disease-progression slope by randomization arm.
    tslope <- (1 - ON_TREATMENT) * tslope_placebo + ON_TREATMENT * tslope_active
    teff <- tslope * t / (24 * 365.25)

    # Finerenone steady-state exposure driver (NONMEM AUCSS = F1 * DOSE / CL).
    aucSs <- exp(lfdepot) * podo(depot) / cl
    eff <- emax * aucSs^hill / (ec50^hill + aucSs^hill)
    if (aucSs <= 0) eff <- 0

    d/dt(depot) <- 0
    d/dt(serum_k) <- kin - kout * (1 - eff) * (1 - teff) * serum_k
    serum_k(0) <- baseK

    # Japanese subjects scale the proportional residual variance to 90.1%.
    propSd_i <- propSd * sqrt(1 + RACE_JAPANESE * (jap_resvar_pct / 100 - 1))
    serum_k ~ prop(propSd_i)
  })
}
