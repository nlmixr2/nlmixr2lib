Eissing_2027_finerenone_ntprobnp <- function() {
  description <- paste(
    "Sequential PK/PD model for the effect of oral finerenone on serum",
    "NT-proBNP in adults with heart failure and mildly reduced or preserved",
    "ejection fraction (FINEARTS-HF; Eissing 2027). Finerenone steady-state",
    "exposure AUCss = F * DOSE / CL inhibits the zero-order NT-proBNP",
    "production rate kin through a bounded Emax term, so higher exposure gives",
    "a greater fall in NT-proBNP; the response is passed through a chain of",
    "four transit compartments. A 3-population mixture (reproduced here at the",
    "typical-subject mixing probabilities) gives subpopulations with distinct",
    "baselines (643, 1440 and 63.8 pg/mL) and distinct steady-state-to-baseline",
    "ratios, so the larger- and smaller-baseline subpopulations drift from",
    "their baseline over time. Additive residual error on the log scale.",
    "The finerenone PK layer is reduced to the typical apparent clearance",
    "23.3 L/h (Eissing_2027_finerenone)."
  )
  reference <- paste(
    "Eissing T, Mc Causland FR, Vaduganathan M, Goulooze SC, Marostica E,",
    "Berkhout J, van den Berg P, Snelder N, Claggett BL, McMurray JJV,",
    "Solomon SD, Garmann D, Lippert J, Brinker M. Dose-Exposure-Response",
    "Analysis of Finerenone on Serum Potassium and Cardiovascular Outcomes",
    "Among Patients With Heart Failure: Insights From FINEARTS-HF. Diabetes",
    "Obes Metab. 2027. doi:10.1111/dom.71493.",
    "NT-proBNP parameter values are Supplementary Table S3 (final PK/PD",
    "NT-proBNP model) and the FINEARTS-HF NT-proBNP NONMEM control stream in",
    "the Supporting Information.",
    sep = " "
  )
  vignette <- "Eissing_2027_finerenone"
  units <- list(
    time = "h",
    dosing = "(oral finerenone, mg)",
    concentration = "pg/mL (serum NT-proBNP; the exposure driver AUCss is in mg*h/L)"
  )

  paper_specific_parameters <- c(
    "ratio_ss_pop1",
    "ratio_ss_pop3"
  )

  compartmentData <- list(
    depot = list(analyte = "finerenone", units = "mg", specimen = "administration site", verified = TRUE),
    bnp_pd = list(analyte = "NT-proBNP", units = "pg/mL", specimen = "serum", verified = TRUE),
    bnp_t1 = list(analyte = "NT-proBNP", units = "pg/mL", specimen = "serum", verified = TRUE),
    bnp_t2 = list(analyte = "NT-proBNP", units = "pg/mL", specimen = "serum", verified = TRUE),
    bnp_t3 = list(analyte = "NT-proBNP", units = "pg/mL", specimen = "serum", verified = TRUE),
    bnp_t4 = list(analyte = "NT-proBNP", units = "pg/mL", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CRCL_BASE = list(
      description = "Baseline CKD-EPI estimated glomerular filtration rate (eGFR-EPI), time-fixed",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on baseline NT-proBNP (exponent -0.690) referenced to 61.8 mL/min/1.73 m^2 (FINEARTS-HF median; NONMEM code EGFREPI0, medEgfr = 61.8). The same factor enters kout reciprocally (kout is divided by (eGFR/61.8)^-0.690), so lower eGFR raises baseline and lowers the loss rate.",
      source_name = "EGFREPI0"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on baseline NT-proBNP (exponent 0.772) referenced to 73 years (FINEARTS-HF median; NONMEM code medAge = 73). Age also enters the mixture-class probabilities in the source (exponents -0.0668 on population 1 and -0.0710 on population 3); those probabilities are reproduced here at the typical age of 73.",
      source_name = "AGE"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on baseline NT-proBNP (exponent -0.603) referenced to 80.5 kg (FINEARTS-HF median; NONMEM code medWT = 80.5).",
      source_name = "WGHT0"
    ),
    LVEF_BL = list(
      description = "Left ventricular ejection fraction at screening",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on baseline NT-proBNP (exponent -0.694) and on Emax (exponent -2.72), both referenced to 53% (FINEARTS-HF median; NONMEM code medLvef = 53).",
      source_name = "LVEF"
    ),
    DIS_CHF_NYHA3 = list(
      description = "NYHA class III or IV heart-failure indicator (classes III and IV lumped)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NYHA class II or missing)",
      notes = "Multiplicative effect 1 + 0.172 on baseline NT-proBNP. Source lumps classes III and IV (NONMEM code NYHA = 3 or 4).",
      source_name = "(NYHA %in% c(3, 4))"
    ),
    RACE_AMIND = list(
      description = "American Indian or Alaska Native race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other race; all non-AmInd races lumped with White)",
      notes = "Multiplicative effect 1 + (-0.239) on baseline NT-proBNP. Source NONMEM code RACA = 4; all other race categories take the reference.",
      source_name = "(RACA == 4)"
    ),
    T_LAST_HF = list(
      description = "Time since the last heart-failure event prior to randomization",
      units = "days",
      type = "continuous",
      reference_category = NULL,
      notes = "Banded in the source (NONMEM code HFE). Enters baseline NT-proBNP with a multiplicative factor 1 + 0.222 when the event was > 90 and <= 365 days before randomization; other timings (and no prior event) are the reference. Supply the continuous days since the last event; a subject with no prior event takes a sentinel value above all bands (e.g. 9999). Timing also enters the mixture-class probabilities in the source (reproduced here at the typical value).",
      source_name = "HFE"
    ),
    CONMED_BETABLOCKER = list(
      description = "Concomitant beta-blocker use at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (beta-blocker in use)",
      notes = "Multiplicative effect 1 + (-0.124) on baseline NT-proBNP for subjects NOT on a beta-blocker (the reference is beta-blocker use). Source NONMEM code BETAB = 0 carries the effect.",
      source_name = "BETAB"
    ),
    CONMED_LOOP_DIUR = list(
      description = "Concomitant loop-diuretic use at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (loop diuretic in use)",
      notes = "Multiplicative effect 1 + (-0.154) on baseline NT-proBNP for subjects NOT on a loop diuretic (the reference is loop-diuretic use). Source NONMEM code LDIURE = 0 carries the effect.",
      source_name = "LDIURE"
    ),
    CONMED_NITRATE = list(
      description = "Concomitant nitrate use at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no nitrate)",
      notes = "Multiplicative effect 1 + 0.130 on baseline NT-proBNP for subjects on a nitrate. Source NONMEM code NITRATE = 1.",
      source_name = "NITRATE"
    ),
    CONMED_CCB = list(
      description = "Concomitant calcium-channel-blocker use at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no calcium-channel blocker)",
      notes = "Multiplicative effect 1 + (-0.126) on baseline NT-proBNP for subjects on a calcium-channel blocker. Source NONMEM code CALCHB = 1.",
      source_name = "CALCHB"
    ),
    DIS_AF = list(
      description = "Atrial-fibrillation indicator at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no atrial fibrillation)",
      notes = "Multiplicative effect 1 + 1.47 on baseline NT-proBNP, selects the baseline IIV variance (0.283 with atrial fibrillation vs 0.757 without), and scales the log-scale residual SD by 1 + (-0.208). Source NONMEM code ARTFIB = 1.",
      source_name = "ARTFIB"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6001L,
    n_studies = 1L,
    n_observations = 16971L,
    age_range = "40 years or older (eligibility); median 73 years (NONMEM medAge)",
    disease_state = "Symptomatic heart failure with mildly reduced or preserved ejection fraction (HFmrEF/HFpEF; LVEF >= 40%, median 53% per NONMEM medLvef). Median eGFR 61.8 mL/min/1.73 m^2 (NONMEM medEgfr).",
    dose_range = "Oral finerenone once daily with eGFR- and potassium-guided titration (10/20/40 mg).",
    regions = "Global multinational phase 3 trial (FINEARTS-HF).",
    notes = "The NT-proBNP PK/PD model was fitted to 16,971 NT-proBNP measurements using individual post hoc finerenone PK. Finerenone reduced NT-proBNP by about 12.5% at 12 months vs placebo (paper Discussion). A 3-population mixture identified subpopulations with baseline NT-proBNP 643 (population 2, largest), 1440 (population 1) and 63.8 pg/mL (population 3); populations 1 and 3 start away from steady state (steady-state-to-baseline ratios 0.0902 and 13.5) and drift over time."
  )

  paper_specific_compartments <- c("bnp_pd", "bnp_t1", "bnp_t2", "bnp_t3", "bnp_t4")

  ini({
    # Finerenone apparent clearance reduced to the typical FINEARTS-HF value.
    lcl <- fixed(log(23.3)); label("Typical finerenone apparent clearance CL/F (L/h)") # Eissing 2027 Table S1 'CL/F (L/h)' = 23.3
    lfdepot <- fixed(log(1)); label("Relative bioavailability anchor (fraction)") # Eissing 2027 Table S1 'Relative bioavailability (fixed)' = 1

    # Mixture baselines (pg/mL): final Supplementary Table S3 estimates.
    lrbase_pop1 <- log(1440); label("Typical baseline NT-proBNP, population 1 (pg/mL)") # Table S3 'Baseline Population 1, BSL' = 1.44e3; code TH8
    lrbase_pop2 <- log(643); label("Typical baseline NT-proBNP, population 2 (largest subpopulation, reference) (pg/mL)") # Table S3 'Baseline Population 2, BSL' = 643; code TH2
    lrbase_pop3 <- log(63.8); label("Typical baseline NT-proBNP, population 3 (pg/mL)") # Table S3 'log(theta Baseline Population 3)' = 4.16 -> 63.8; code TH11

    # Steady-state-to-baseline ratio by population (population 2 = 1).
    ratio_ss_pop1 <- fixed(0.0902); label("Steady-state-to-baseline ratio, population 1 (unitless)") # Table S3 'steady-state/BSL Population 1' = 0.0902; code TH10
    ratio_ss_pop3 <- fixed(13.5); label("Steady-state-to-baseline ratio, population 3 (unitless)") # Table S3 'steady-state/BSL Population 3' = 13.5; code TH12

    # Typical-subject mixing probabilities (AGE = 73, HFE reference). The
    # source makes these age- and HF-timing-dependent; reproduced here at the
    # typical subject (see Assumptions and deviations).
    p_cohort1 <- fixed(0.01258); label("Mixing probability of population 1 at the typical subject (fraction)") # Table S3 'log(theta population 1)' = -4.36 -> exp(-4.36)=0.0128; P1 = 0.0128/(0.0128+1+0.00452); code TH9/MIX block
    p_cohort2 <- fixed(0.00444); label("Mixing probability of population 3 at the typical subject (fraction)") # Table S3 'log(theta population 3)' = -5.40 -> exp(-5.40)=0.00452; P3 = 0.00452/(0.0128+1+0.00452); code TH13/MIX block

    lkout <- log(68.5); label("First-order NT-proBNP loss rate kout, reference eGFR (1/year)") # Table S3 'kout (1/year)' = 68.5; code TH3 (converted to 1/h and eGFR-scaled in model())
    logitemax <- -1.19; label("Logit of the maximum fractional inhibition of kin by finerenone exposure (unitless)") # Table S3 'logit(Emax (AUC-effect relationship))' = -1.19 (-> Emax 0.233); code TH4
    lec50 <- log(0.621); label("EC50 of finerenone AUCss on kin (mg*h/L)") # Table S3 'EC50 of AUC effect on kin' = 0.621 (printed mg/L; AUCss is in mg*h/L); code TH5

    cov_bsl_ss <- 0.0572; label("Power exponent of (BSL / 1041.4) on the steady-state ratio, all populations (unitless)") # Table S3 'Effect of BSL on kin (on theta_steady-state)' = 0.0572; code TH25 (BSLEFF)

    # Covariate effects on baseline NT-proBNP
    cov_egfr_bsl <- -0.690; label("Power exponent of (CRCL_BASE / 61.8) on baseline NT-proBNP (unitless)") # Table S3 'Effect of eGFR-EPI0 on BSL' = -0.690; code TH7
    cov_age_bsl <- 0.772; label("Power exponent of (AGE / 73) on baseline NT-proBNP (unitless)") # Table S3 'Effect of Age on BSL' = 0.772; code TH14
    cov_wt_bsl <- -0.603; label("Power exponent of (WT / 80.5) on baseline NT-proBNP (unitless)") # Table S3 'Effect of weight on BSL' = -0.603; code TH15
    cov_lvef_bsl <- -0.694; label("Power exponent of (LVEF_BL / 53) on baseline NT-proBNP (unitless)") # Table S3 'Effect of LVEF at screening on BSL' = -0.694; code TH16
    cov_af_bsl <- 1.47; label("Multiplicative deviation on baseline NT-proBNP for atrial fibrillation (unitless)") # Table S3 'Effect of atrial fibrillation on BSL' = 1.47; code TH6
    cov_nyha_bsl <- 0.172; label("Multiplicative deviation on baseline NT-proBNP for NYHA class III/IV (unitless)") # Table S3 'Effect of NYHA Class III and IV on BSL' = 0.172; code TH18
    cov_amind_bsl <- -0.239; label("Multiplicative deviation on baseline NT-proBNP for American Indian or Alaska Native (unitless)") # Table S3 'Effect of Race (American Indian or Alaska Native) on BSL' = -0.239; code TH19
    cov_timehf_bsl <- 0.222; label("Multiplicative deviation on baseline NT-proBNP for a HF event 90-365 days before randomization (unitless)") # Table S3 'Effect of Time to HF (>90-365 days) on BSL' = 0.222; code TH20 (HFE 3-5)
    cov_nobetab_bsl <- -0.124; label("Multiplicative deviation on baseline NT-proBNP for no beta-blocker use (unitless)") # Table S3 'Effect of no use of beta-blockers on BSL' = -0.124; code TH21
    cov_noloop_bsl <- -0.154; label("Multiplicative deviation on baseline NT-proBNP for no loop-diuretic use (unitless)") # Table S3 'Effect of no use of loop diuretics on BSL' = -0.154; code TH22
    cov_nitrate_bsl <- 0.130; label("Multiplicative deviation on baseline NT-proBNP for nitrate use (unitless)") # Table S3 'Effect of use of nitrates on BSL' = 0.130; code TH23
    cov_ccb_bsl <- -0.126; label("Multiplicative deviation on baseline NT-proBNP for calcium-channel-blocker use (unitless)") # Table S3 'Effect of use of calcium channel blockers on BSL' = -0.126; code TH24
    cov_lvef_emax <- -2.72; label("Power exponent of (LVEF_BL / 53) on Emax (unitless)") # Table S3 'Effect of LVEF at screening on Emax' = -2.72; code TH17

    cov_af_sderr <- fixed(-0.208); label("Multiplicative deviation on the log-scale residual SD for atrial fibrillation (unitless)") # Table S3 'Effect of atrial fibrillation on standard deviation of error' = -0.208; code TH26

    # Inter-individual variability on baseline, selected by atrial fibrillation.
    etabsl_noaf ~ 0.757; label("IIV variance on log baseline NT-proBNP, no atrial fibrillation") # Table S3 'omega^2 BSL no atrial fibrillation' = 0.757; ETA1
    etabsl_af ~ 0.283; label("IIV variance on log baseline NT-proBNP, atrial fibrillation") # Table S3 'omega^2 BSL atrial fibrillation' = 0.283; ETA2

    # Additive residual error on the log scale (NONMEM W = sqrt(TH1), $SIGMA 1
    # FIX; log-additive == lognormal on the natural-scale prediction).
    addSd_log <- sqrt(0.263); label("Additive residual SD on log NT-proBNP (unitless)") # Table S3 'additive error' = 0.263; code TH1
  })
  model({
    ref_egfr <- 61.8
    ref_age <- 73
    ref_wt <- 80.5
    ref_lvef <- 53

    cl <- exp(lcl)

    # Shared (population-independent) covariate factor on baseline.
    timehf_bsl <- 1 + cov_timehf_bsl * (T_LAST_HF > 90 & T_LAST_HF <= 365)
    egfr_bsl <- (CRCL_BASE / ref_egfr)^cov_egfr_bsl
    covfac_bsl <- (1 + DIS_AF * cov_af_bsl) *
      egfr_bsl *
      (AGE / ref_age)^cov_age_bsl *
      (WT / ref_wt)^cov_wt_bsl *
      (LVEF_BL / ref_lvef)^cov_lvef_bsl *
      (1 + DIS_CHF_NYHA3 * cov_nyha_bsl) *
      (1 + RACE_AMIND * cov_amind_bsl) *
      timehf_bsl *
      (1 + (1 - CONMED_BETABLOCKER) * cov_nobetab_bsl) *
      (1 + (1 - CONMED_LOOP_DIUR) * cov_noloop_bsl) *
      (1 + CONMED_NITRATE * cov_nitrate_bsl) *
      (1 + CONMED_CCB * cov_ccb_bsl)

    # Baseline IIV uses the atrial-fibrillation-specific variance.
    etabsl <- (1 - DIS_AF) * etabsl_noaf + DIS_AF * etabsl_af

    # Mixture: typical population baseline and its steady-state ratio, drawn
    # per subject with the typical-subject probabilities. The two mix() calls
    # share the same drawn population (first call sets the probabilities).
    tvbsl_pop <- mix(exp(lrbase_pop1), p_cohort1, exp(lrbase_pop3), p_cohort2, exp(lrbase_pop2))
    ratio_ss <- mix(ratio_ss_pop1, ratio_ss_pop3, 1)

    bsl <- tvbsl_pop * covfac_bsl * exp(etabsl)

    # kout: TH3 /year converted to /h, divided by (eGFR/61.8)^-0.690.
    kout <- (exp(lkout) / (24 * 365.25)) / egfr_bsl

    # Steady-state scaling of production by baseline (NONMEM BSLEFF).
    bsleff <- (bsl / 1041.4)^cov_bsl_ss
    kin <- ratio_ss * bsl * kout * bsleff

    # Bounded Emax, modified by LVEF.
    lvef_emax <- (LVEF_BL / ref_lvef)^cov_lvef_emax
    emax <- (exp(logitemax) * lvef_emax) / (1 + exp(logitemax) * lvef_emax)
    ec50 <- exp(lec50)

    # Finerenone steady-state exposure driver and inhibition of production.
    aucSs <- exp(lfdepot) * podo(depot) / cl
    eff <- emax * aucSs / (ec50 + aucSs)
    if (aucSs <= 0) eff <- 0

    d/dt(depot) <- 0
    d/dt(bnp_pd) <- kin * (1 - eff) - kout * bnp_pd
    d/dt(bnp_t1) <- kout * bnp_pd - kout * bnp_t1
    d/dt(bnp_t2) <- kout * bnp_t1 - kout * bnp_t2
    d/dt(bnp_t3) <- kout * bnp_t2 - kout * bnp_t3
    d/dt(bnp_t4) <- kout * bnp_t3 - kout * bnp_t4
    bnp_pd(0) <- bsl
    bnp_t1(0) <- bsl
    bnp_t2(0) <- bsl
    bnp_t3(0) <- bsl
    bnp_t4(0) <- bsl

    # Observed NT-proBNP is the last transit compartment (bnp_t4); additive
    # error on the log scale, residual SD scaled by atrial fibrillation.
    addSdLog_i <- addSd_log * (1 + DIS_AF * cov_af_sderr)
    bnp_t4 ~ lnorm(addSdLog_i)
  })
}
