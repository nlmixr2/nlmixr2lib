Gueorguieva_2026_donanemab_cdrsb <- function() {
  description <- paste(
    "Disease-progression model for the Clinical Dementia Rating - Sum of",
    "Boxes (CDR-SB) in participants with early symptomatic Alzheimer's",
    "disease receiving intravenous donanemab or placebo (TRAILBLAZER-ALZ",
    "and TRAILBLAZER-ALZ 2 including its long-term extension). CDR-SB",
    "follows a Richards generalised logistic ODE, dA/dt = (1 - EFF) * SL *",
    "A * (1 - A/18), with the shape fixed to 1. Donanemab inhibits the",
    "progression rate by the fraction EFF (38.6%; 0.82 larger with low",
    "baseline tau PET and zero with high tau) whenever the serum",
    "concentration exceeds a threshold. The progression rate depends on",
    "age, baseline MMSE category, baseline tau PET category and APOE4",
    "carrier status; the logit baseline on age, time since diagnosis,",
    "baseline MMSE category, tau PET category and a delayed-start offset",
    "for participants starting treatment in the extension. CDR-SB/18 is",
    "beta-distributed with precision tau. A reference placebo trajectory",
    "without the drug effect or the baseline random effect (the paper's",
    "PRED) is carried as a second state. The serum donanemab driver is the",
    "companion population PK model Gueorguieva_2026_donanemab, held fixed.",
    sep = " "
  )
  reference <- paste(
    "Gueorguieva I, Chow K, Chua L, Elhefnawy M, Shcherbinin S, Zimmer JA,",
    "Evans CD, Wang H, Nery ESM, Brooks DA, Sims JR. Donanemab",
    "exposure-response including TRAILBLAZER-ALZ 6 and long-term",
    "off-treatment data from TRAILBLAZER-ALZ 2. Alzheimers Dement.",
    "2026;22(12):e72066. doi:10.1002/alz.72066.",
    "PK driver: modellib('Gueorguieva_2026_donanemab') (same paper).",
    sep = " "
  )
  vignette <- "Gueorguieva_2026_donanemab"

  # cdrsb follows Bhagunde_2026_lecanemab_cdrsb; cdrsb_placebo is the
  # paper's reference (no drug effect, no baseline eta) trajectory A5.
  paper_specific_compartments <- c("cdrsb", "cdrsb_placebo")

  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "donanemab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "donanemab", units = "mg", specimen = "tissue", verified = TRUE),
    cdrsb = list(
      analyte = "Clinical Dementia Rating - Sum of Boxes (CDR-SB), treated trajectory",
      units = "(score)",
      specimen = "not applicable",
      verified = TRUE
    ),
    cdrsb_placebo = list(
      analyte = "Clinical Dementia Rating - Sum of Boxes (CDR-SB), typical placebo trajectory",
      units = "(score)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "PK driver only: allometric scaling normalised to 72 kg with fixed",
        "exponents 0.8 (CL, Q) and 1 (V1, V2) (Supplementary Table 1).",
        "Tested on the CDR-SB parameters but not retained (Methods).",
        sep = " "
      ),
      source_name = "WT"
    ),
    ADA_TITER = list(
      description = paste(
        "Time-varying antidrug-antibody titer as a reciprocal dilution.",
        "Reciprocal-dilution zero-encoding: ADA-negative records carry",
        "ADA_TITER = 1 (log(1) = 0); values below 1, including 0, are",
        "treated as 1 by the model.",
        sep = " "
      ),
      units = "(reciprocal dilution)",
      type = "continuous",
      negative_value = 1,
      reference_category = NULL,
      notes = paste(
        "PK driver only: CL multiplied by (1 + 0.0406 * ln(titer(t)))",
        "(Supplementary Table 1 footnote f). Tested on the CDR-SB",
        "parameters but not retained (Methods).",
        sep = " "
      ),
      source_name = "titer"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed baseline age, centred at 74 years. Linear on the logit",
        "baseline (TVBL_adj term theta15 * (AGEE - 74), 0.0214 per year) and",
        "a linear factor (1 + 0.0166 * (AGE - 74)) on the progression rate",
        "(Supplementary Table 2 footnote c; Supplementary Figure 9B;",
        "Results 'modeled linearly and centered at 74 years').",
        sep = " "
      ),
      source_name = "AGEE"
    ),
    T_DIAG_AD = list(
      description = "Time since Alzheimer's disease diagnosis at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the logit baseline as 0.0634 * (T_DIAG_AD - 1.4)",
        "(Supplementary Table 2 'BLADDIAG1 on baseline (time since",
        "Alzheimer's disease diagnosis)'; Supplementary Figure 9B",
        "theta18 * ADDIAG_c). The centring value is not printed; 1.4 years",
        "is the analysis-population mean (Supplementary Table 3, range",
        "-1.5 to 22.7). Time since diagnosis, not since symptom onset.",
        sep = " "
      ),
      source_name = "ADDIAG"
    ),
    SCORE_MMSE_HIGH = list(
      description = paste(
        "1 = participant in the higher baseline Mini-Mental State",
        "Examination category of the source analysis; 0 = lower category.",
        "The cut-point is not printed in the source: this column is the",
        "authors' own MMSE band, not a value derived from a stated",
        "threshold. Time-fixed.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (lower baseline MMSE category)",
      notes = paste(
        "Source columns BMMSE_1 / BMMSECAT (Supplementary Figure 9B;",
        "Supplementary Table 2 footnote d 'effect of baseline MMSE category').",
        "Logit baseline -0.62 and a factor (1 - 0.164) on the progression",
        "rate; the negative signs identify the 1-level as the milder",
        "(higher MMSE) group. Baseline MMSE in the analysis population:",
        "mean 22.5, range 10-30 (Supplementary Table 3). Single-paper",
        "column, defined by this entry rather than the covariate register.",
        sep = " "
      ),
      source_name = "BMMSE_1"
    ),
    TAUPET_LOW = list(
      description = paste(
        "1 = baseline composite neocortical tau PET (flortaucipir) SUVR",
        "< 1.10 (no or very low tau); 0 = otherwise, including intermediate",
        "tau (1.10-1.46), high tau (> 1.46) and unknown tau. Time-fixed.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intermediate or unknown tau, when TAUPET_HIGH is also 0)",
      notes = paste(
        "'Tau group 1' of Supplementary Table 2 (TAUGRP of Supplementary",
        "Figure 9B): logit baseline -0.268, factor (1 - 0.0966) on the",
        "progression rate and (1 + 0.82) on the treatment effect. 18.5% of",
        "the analysis population (Supplementary Table 3). Single-paper",
        "column, defined by this entry rather than the covariate register.",
        sep = " "
      ),
      source_name = "TAUGRP"
    ),
    TAUPET_HIGH = list(
      description = paste(
        "1 = baseline composite neocortical tau PET (flortaucipir) SUVR",
        "> 1.46 (high tau); 0 = otherwise, including low, intermediate and",
        "unknown tau. Time-fixed.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intermediate or unknown tau, when TAUPET_LOW is also 0)",
      notes = paste(
        "'Tau group 2' of Supplementary Table 2 (TAUGRP of Supplementary",
        "Figure 9B): logit baseline +0.341, factor (1 + 0.569) on the",
        "progression rate and (1 - 1) = 0 on the treatment effect (fixed).",
        "11.5% of the analysis population (Supplementary Table 3).",
        "Single-paper column, defined by this entry rather than the",
        "covariate register.",
        sep = " "
      ),
      source_name = "TAUGRP"
    ),
    APOE4_CARRIER = list(
      description = "APOE-epsilon4 carrier status (1 = heterozygous or homozygous carrier)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-carrier)",
      notes = paste(
        "Factor (1 - 0.102) on the progression rate (Supplementary Table 2",
        "'APOE on slope'; Supplementary Figure 9B SL_APOE). The source says",
        "'APOE genotype grouping' without the coding; carrier vs",
        "non-carrier is assumed. 66.2% carriers (Supplementary Table 3).",
        sep = " "
      ),
      source_name = "APOE"
    ),
    TRTPH_DELAYED_START = list(
      description = paste(
        "1 = delayed-start participant of TRAILBLAZER-ALZ 2 (randomised to",
        "placebo in the 76-week placebo-controlled period) whose records",
        "start at entry into the long-term extension, where donanemab",
        "begins after week 76; 0 = records from the start of the parent",
        "study. Time-fixed per record set.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (records from the initial study baseline)",
      notes = paste(
        "Source LTEFLAG. Adds 0.649 to the logit baseline ('Late start on",
        "baseline', Supplementary Table 2 footnote b; Supplementary Figure",
        "9B theta6 * 1[LTEFLAG = 1]). The baseline applies at time 0 only,",
        "so a delayed-start participant is simulated with time 0 at",
        "extension entry. Member of the TRTPH_<phase> family. Single-paper",
        "column, defined by this entry rather than the covariate register.",
        sep = " "
      ),
      source_name = "LTEFLAG"
    )
  )

  covariatesDataExcluded <- list(
    SCORE_MMSE = list(
      description = "Baseline MMSE total score as a continuous covariate",
      units = "(score)",
      type = "continuous",
      notes = "The model uses the binary baseline MMSE category SCORE_MMSE_HIGH instead (Supplementary Figure 9B)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2113L,
    n_studies = 2L,
    age_range = "59-86 years",
    age_mean = "73.9 years",
    weight_range = "31.8-157 kg",
    weight_mean = "73.7 kg",
    sex_female_pct = 55.5,
    disease_state = "Early symptomatic Alzheimer's disease (MCI due to AD or mild AD dementia) with elevated brain amyloid",
    dose_range = paste(
      "Placebo or donanemab IV 700 mg Q4W for three doses then 1400 mg Q4W",
      "to week 76, with a switch to placebo at weeks 24, 52 or 76 when",
      "amyloid plaque met the treatment completion criteria; delayed-start",
      "participants began donanemab in the long-term extension (after week",
      "76, to week 154)",
      sep = " "
    ),
    regions = "Multinational (per-region breakdown not reported)",
    apoe4_carrier_pct = 66.2,
    notes = paste(
      "CDR-SB analysis column of Gueorguieva 2026 Supplementary Table 3.",
      "TRAILBLAZER-ALZ 2: 832 donanemab (532 entered the extension as",
      "early start; 153 of them continued treatment) and 870 placebo",
      "(655 entered as delayed start) participants with measurable PK",
      "(Results). Baseline tau PET: < 1.10 SUVR 18.5%, 1.10-1.46 30.7%,",
      "> 1.46 11.5%, unknown 39.3%. Amyloid 93.6 CL (23.1-251.4); time",
      "since AD diagnosis 1.4 years (-1.5 to 22.7); MMSE 22.5 (10-30).",
      sep = " "
    )
  )

  paper_specific_parameters <- c("lshape_richards", "lprecision_cdrsb")

  ini({
    # Donanemab PK driver -- fixed at the Gueorguieva_2026_donanemab
    # estimates (Supplementary Table 1).
    lcl <- fixed(log(0.028)); label("Clearance for a 72-kg participant without antidrug antibodies (L/h)") # Supplementary Table 1: Clearance = 0.028 L/hr
    lvc <- fixed(log(3.46)); label("Central volume of distribution V1 for a 72-kg participant (L)") # Supplementary Table 1: V1 = 3.46 L
    lvp <- fixed(log(5.61)); label("Peripheral volume of distribution V2 for a 72-kg participant (L)") # Supplementary Table 1: V2 = 5.61 L
    lq <- fixed(log(0.0233)); label("Intercompartmental clearance Q for a 72-kg participant (L/h)") # Supplementary Table 1: Q = 0.0233 L/hr
    cov_wt_cl_q <- fixed(0.8); label("Allometric exponent on (WT/72) for CL and Q (unitless)") # Supplementary Table 1 footnotes b and e
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on (WT/72) for V1 and V2 (unitless)") # Supplementary Table 1 footnotes c and d
    cov_ada_titer_cl <- fixed(0.0406); label("Fractional increase in CL per unit natural log of the ADA titer (unitless)") # Supplementary Table 1: 'Effect of titer' = 0.0406

    # CDR-SB disease progression (Supplementary Table 2; Supplementary Figure 9B)
    logitrbase_cdrsb <- -1.38; label("Typical baseline CDR-SB on the logit scale, BL = 18 * expit(.) (unitless)") # Supplementary Table 2: theta Baseline = -1.38 (95% CI -1.42, -1.33), logit scale
    lkprog <- -4.75; label("Log of the typical CDR-SB progression rate SL (1/week)") # Supplementary Table 2: 'theta rate of disease progression (week-1)' = -4.75 (95% CI -4.90, -4.60); Figure S9B SL = SL_cov * e^theta2
    lshape_richards <- fixed(log(1)); label("Richards shape gamma (unitless)") # Supplementary Table 2: 'theta Shape parameter' = 1; Figure S9B 'gamma = TVSHAPE (fixed to 1)'
    lprecision_cdrsb <- log(27.9); label("Precision of the beta distribution of CDR-SB/18, tau (unitless)") # Supplementary Table 2: Tau = 27.9 (95% CI 25.4, 31.6)
    limax <- log(0.386); label("Fractional inhibition of the progression rate while donanemab exceeds the threshold, TRT (fraction)") # Supplementary Table 2: TRT = 0.386 (95% CI 0.27, 0.49); Figure S9B EFF = EFF_cov * theta5
    lcthres <- fixed(log(0.2)); label("Serum donanemab threshold above which the treatment effect applies (ug/mL)") # Supplementary Table 2: THRES = 200, no CI (fixed); read as 200 ng/mL = 0.2 ug/mL (see vignette)

    # Covariate effects on the treatment effect: EFF_TAUGRP = 1 + theta * I
    cov_taupet_low_imax <- 0.82; label("Fractional change in the treatment effect for low baseline tau, tau group 1 (unitless)") # Supplementary Table 2: 'Effect tau group1' = 0.82 (95% CI 0.17, 1.79)
    cov_taupet_high_imax <- fixed(-1); label("Fractional change in the treatment effect for high baseline tau, tau group 2 (unitless)") # Supplementary Table 2: 'Effect tau group 2' = -1, no CI (fixed)

    # Covariate effects on the progression rate: SL_cov factors 1 + theta * I
    cov_age_kprog <- 0.0166; label("Linear effect of age on the progression rate, factor 1 + e * (AGE - 74) (1/year)") # Supplementary Table 2: theta Age = 0.0166 (95% CI 0.005, 0.031); footnote c
    cov_taupet_low_kprog <- -0.0966; label("Fractional change in the progression rate for low baseline tau, tau group 1 (unitless)") # Supplementary Table 2: 'Tau group 1 on slope' = -0.0966 (95% CI -0.258, 0.085)
    cov_taupet_high_kprog <- 0.569; label("Fractional change in the progression rate for high baseline tau, tau group 2 (unitless)") # Supplementary Table 2: 'Tau group 2 on slope' = 0.569 (95% CI 0.367, 0.867)
    cov_score_mmse_high_kprog <- -0.164; label("Fractional change in the progression rate for the higher baseline MMSE category (unitless)") # Supplementary Table 2: 'theta MMSE at baseline on slope' = -0.164 (95% CI -0.258, 0.085); footnote d
    cov_apoe4_carrier_kprog <- -0.102; label("Fractional change in the progression rate for APOE4 carriers (unitless)") # Supplementary Table 2: 'APOE on slope' = -0.102 (95% CI -0.221, 0.0569)

    # Covariate effects on the logit baseline (additive, Figure S9B TVBL_adj)
    cov_age_logitrbase_cdrsb <- 0.0214; label("Age effect on the logit baseline CDR-SB, per year from 74 (1/year)") # Supplementary Table 2: 'Age on baseline' = 0.0214 (95% CI 0.0153, 0.027)
    cov_taupet_low_logitrbase_cdrsb <- -0.268; label("Low baseline tau (group 1) shift of the logit baseline CDR-SB (unitless)") # Supplementary Table 2: 'Tau group 1 on baseline' = -0.268 (95% CI -0.362, -0.167)
    cov_taupet_high_logitrbase_cdrsb <- 0.341; label("High baseline tau (group 2) shift of the logit baseline CDR-SB (unitless)") # Supplementary Table 2: 'Tau group 2 on baseline' = 0.341 (95% CI 0.256, 0.431)
    cov_t_diag_ad_logitrbase_cdrsb <- 0.0634; label("Time-since-diagnosis effect on the logit baseline CDR-SB, per year from 1.4 (1/year)") # Supplementary Table 2: 'BLADDIAG1 on baseline (time since Alzheimer's disease diagnosis)' = 0.0634 (95% CI 0.043, 0.081)
    cov_score_mmse_high_logitrbase_cdrsb <- -0.62; label("Higher baseline MMSE category shift of the logit baseline CDR-SB (unitless)") # Supplementary Table 2: 'MMSE on baseline' = -0.62 (95% CI -0.723, -0.527)
    cov_trtph_delayed_start_logitrbase_cdrsb <- 0.649; label("Delayed-start (extension entry) shift of the logit baseline CDR-SB (unitless)") # Supplementary Table 2: 'Late start on baseline' = 0.649 (95% CI 0.60, 0.70); footnote b

    # PK IIV, fixed at the Gueorguieva_2026_donanemab estimates.
    etalcl ~ fixed(0.0923248) # Supplementary Table 1: BPV Clearance 31.1%
    etalvc ~ fixed(0.0315384) # Supplementary Table 1: BPV V1 17.9%
    etalvp ~ fixed(0.46459) # Supplementary Table 1: BPV V2 76.9%

    # CDR-SB IIV: additive on the logit baseline (Figure S9B LBL = TVBL_adj + eta1)
    etalogitrbase_cdrsb ~ 0.545 # Supplementary Table 2: 'Variance of baseline' = 0.545 (95% CI 0.481, 0.595)
  })

  model({
    hrs_per_week <- 168 # the progression rate is per week; model time is hours
    cdrsb_max <- 18 # Smax, CDR-SB scale ceiling (Figure S9B)
    age_ref <- 74 # years; Supplementary Table 2 footnote c
    tdiag_ref <- 1.4 # years; mean time since diagnosis (Supplementary Table 3)

    # Donanemab PK driver (Supplementary Table 1 footnotes b-f)
    ada_titer_use <- max(ADA_TITER, 1)
    ada_cl <- 1 + cov_ada_titer_cl * log(ada_titer_use)
    cl <- exp(lcl + etalcl) * (WT / 72)^cov_wt_cl_q * ada_cl
    vc <- exp(lvc + etalvc) * (WT / 72)^cov_wt_vc_vp
    vp <- exp(lvp + etalvp) * (WT / 72)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 72)^cov_wt_cl_q

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc

    # Progression rate SL = SL_AGEE * SL_BMMSECAT * SL_TAUGRP * SL_APOE * e^theta2
    sl_cov <- (1 + cov_age_kprog * (AGE - age_ref)) *
      (1 + cov_score_mmse_high_kprog * SCORE_MMSE_HIGH) *
      (1 + cov_taupet_low_kprog * TAUPET_LOW + cov_taupet_high_kprog * TAUPET_HIGH) *
      (1 + cov_apoe4_carrier_kprog * APOE4_CARRIER)
    kprog <- sl_cov * exp(lkprog) / hrs_per_week

    # Treatment effect EFF = EFF_TAUGRP * theta5, switched on while Cp > THRES
    eff <- exp(limax) * (1 + cov_taupet_low_imax * TAUPET_LOW + cov_taupet_high_imax * TAUPET_HIGH)
    cthres <- exp(lcthres)
    trtpkeff <- 0
    if (Cc > cthres) trtpkeff <- eff

    # Logit baseline TVBL_adj (Figure S9B)
    tvbl_adj <- logitrbase_cdrsb +
      cov_age_logitrbase_cdrsb * (AGE - age_ref) +
      cov_t_diag_ad_logitrbase_cdrsb * (T_DIAG_AD - tdiag_ref) +
      cov_score_mmse_high_logitrbase_cdrsb * SCORE_MMSE_HIGH +
      cov_taupet_low_logitrbase_cdrsb * TAUPET_LOW +
      cov_taupet_high_logitrbase_cdrsb * TAUPET_HIGH +
      cov_trtph_delayed_start_logitrbase_cdrsb * TRTPH_DELAYED_START
    lbl <- tvbl_adj + etalogitrbase_cdrsb
    shape_richards <- exp(lshape_richards)

    # Richards generalised logistic growth; A4 treated, A5 reference (PRED)
    d/dt(cdrsb) <- (1 - trtpkeff) * kprog * cdrsb * (1 - (cdrsb / cdrsb_max)^shape_richards)
    d/dt(cdrsb_placebo) <- kprog * cdrsb_placebo * (1 - (cdrsb_placebo / cdrsb_max)^shape_richards)
    cdrsb(0) <- cdrsb_max * expit(lbl)
    cdrsb_placebo(0) <- cdrsb_max * expit(tvbl_adj)

    # Beta regression: Y/18 ~ Beta(p * tau, (1 - p) * tau), p = A4/18
    precision_cdrsb <- exp(lprecision_cdrsb)
    cdrsb_norm <- cdrsb / cdrsb_max
    alpha_cdrsb <- cdrsb_norm * precision_cdrsb
    beta_cdrsb <- (1 - cdrsb_norm) * precision_cdrsb
    cdrsb_norm ~ dbeta(alpha_cdrsb, beta_cdrsb)
  })
}
