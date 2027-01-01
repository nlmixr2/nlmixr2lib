Kasai_2021_zoledronicAcid_fracture_tracp5b <- function() {
  description <- paste(
    "Weibull parametric time-to-event model of clinical fracture in Japanese",
    "patients with primary osteoporosis given once-yearly IV zoledronic acid",
    "5 mg or placebo for 2 years (ZONE study, 656 patients), driven by the",
    "time-varying serum bone-resorption marker TRACP-5b and the number of",
    "baseline (prevalent) vertebral fractures: hazard(t) = lambda * gamma *",
    "t^(gamma - 1), log(lambda) = theta1 + theta2 * (log(TRACP5b) - log(400))",
    "+ theta3 * VERTEBRAL_FRACTURE_COUNT_BL. The TRACP-5b profile comes from",
    "the Mori 2018 K-PD marker model carried in this file (virtual",
    "effect-site amount inhibiting marker synthesis, with a",
    "disease-progression / supplementation drift on the observed marker),",
    "together with the Mori 2018 lumbar-spine BMD effect-compartment model.",
    "The fracture risk to time t is 1 - sur, with sur = exp(-cumhaz).",
    "This is the paper's final model (Table 2); the BMD-driven alternative is",
    "Kasai_2021_zoledronicAcid_fracture_bmd."
  )
  reference <- paste(
    "Kasai H, Mori Y, Ose A, Shiraki M, Tanigawara Y (2021).",
    "Prediction of Fracture Risk From Early-Stage Bone Markers in Patients",
    "With Osteoporosis Treated With Once-Yearly Administered Zoledronic Acid.",
    "J Clin Pharmacol 61(5):606-613. doi:10.1002/jcph.1774.",
    "Marker and BMD sub-model: Mori Y, Kasai H, Ose A, Serada M, Ishiguro M,",
    "Shiraki M, Tanigawara Y (2018). Osteoporos Int 29(5):1155-1163.",
    "doi:10.1007/s00198-018-4376-1.",
    sep = " "
  )
  vignette <- "Kasai_2021_zoledronicAcid"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "mU/dL"
    # units$concentration documents the TRACP5b marker output; there is no
    # drug concentration (K-PD). Other outputs: BMD (g/cm^2), cumhaz
    # (unitless cumulative hazard of a first clinical fracture) and sur
    # (probability of remaining fracture-free).
  )
  dosing <- "depot_kpd"

  paper_specific_compartments <- c("bmd")

  compartmentData <- list(
    depot_kpd = list(
      analyte = "zoledronic acid (virtual effect-site amount)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect = list(
      analyte = "TRACP-5b (bone-resorption marker pool)",
      units = "mU/dL",
      specimen = "serum",
      verified = TRUE
    ),
    bmd = list(
      analyte = "lumbar-spine (L2-L4) bone mineral density",
      units = "g/cm^2",
      specimen = "not applicable",
      verified = TRUE
    ),
    cumhaz = list(
      analyte = "cumulative hazard of a first clinical fracture",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    ON_TREATMENT = list(
      description = "Treatment-arm indicator: 1 = zoledronic-acid arm, 0 = placebo arm. Per-subject and time-fixed.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo arm)",
      notes = paste(
        "Gates the baseline-TRACP-5b power effect on the marker-to-BMD coupling",
        "Scale, which Mori 2018 found only in the zoledronic-acid arm (carried",
        "from Mori_2018_zoledronicAcid; Kasai 2021 Table S1 prints the exponent",
        "-1.112 without the arm restriction). It does not dose: the active arm",
        "receives 5 mg dose events into depot_kpd at day 0 and day 365."
      ),
      source_name = "Treatment group (Kasai 2021 Table 1)"
    ),
    TRACP5B_BL = list(
      description = "Baseline (pre-dose) serum TRACP-5b. Sets the marker steady state (Kin = TRACP5B_BL * Kout, effect(0) = TRACP5B_BL) and enters EKD50, Slope, T50 and (active arm) Scale as a power covariate centred on 400 mU/dL.",
      units = "mU/dL",
      type = "continuous",
      notes = "Kasai 2021 Table 1: 419.1 +/- 154.1 mU/dL (range 143-1240), N = 656; the median baseline is 394.5 mU/dL (Table 2 footnote). Reference: n/a -- power-model standardisation to 400 mU/dL.",
      source_name = "Baseline TRACP-5b (Kasai 2021 Table 1)"
    ),
    BMD_BL = list(
      description = "Baseline lumbar-spine (L2-L4) bone mineral density by DXA. Initial condition and deviation reference of the BMD effect-compartment ODE. BMD does not enter this file's hazard; it is carried so the BMD output is available.",
      units = "g/cm^2",
      type = "continuous",
      notes = "Kasai 2021 Table 1: 0.677 +/- 0.094 g/cm^2 (range 0.36-0.98), measured in 306 of the 656 patients. Reference: n/a -- per-subject anchor, no covariate effect.",
      source_name = "Baseline lumbar spine BMD (Kasai 2021 Table 1)"
    ),
    VERTEBRAL_FRACTURE_COUNT_BL = list(
      description = "Number of prevalent vertebral fractures at baseline (integer count). Enters the log Weibull scale linearly.",
      units = "(count)",
      type = "count",
      notes = "Kasai 2021 Table 1, counts 0/1/2/3/4/5/6 = 64/325/170/69/23/4/1 (N = 656). Reference: 0 (no prevalent vertebral fracture); the log-hazard term is theta3 * count with no centring.",
      source_name = "NUMVFB"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex indicator (1 = female). 93.9% female in Kasai 2021 Table 1.",
      units = "(binary)",
      type = "binary",
      notes = "Tested on the fracture hazard and not retained (Kasai 2021 Results: 'No other covariates, such as sex and age, were found to be significant')."
    ),
    AGE = list(
      description = "Age in years. Kasai 2021 Table 1: 74.1 +/- 5.4 (65-88).",
      units = "years",
      type = "continuous",
      notes = "Tested on the fracture hazard as a median-standardised power covariate and not retained (Kasai 2021 Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 656L,
    n_studies = 1L,
    age_range = "65-88 years (mean 74.1 +/- 5.4)",
    weight_range = "32.1-83.6 kg (mean 52.2 +/- 7.9)",
    sex_female_pct = 93.9,
    race_ethnicity = c(Japanese = 100),
    disease_state = "Primary osteoporosis (Japanese ZONE study, randomised placebo-controlled, 2 years).",
    dose_range = "Zoledronic acid 5 mg IV over 15 minutes once yearly (day 0 and month 12), N = 327; placebo, N = 329.",
    regions = "Japan",
    n_events = c(clinical_fracture_zoledronic_acid = 24L, clinical_fracture_placebo = 52L),
    bl_tracp5b_mU_per_dL = "Mean 419.1 +/- 154.1 (range 143-1240); median 394.5",
    bl_vertebral_fracture_count = "0/1/2/3/4/5/6 = 64/325/170/69/23/4/1",
    notes = paste(
      "Kasai 2021 Table 1. Of 661 full-analysis-set patients, 5 lacked a",
      "3-month TRACP-5b value; 656 were analysed. In the paper each patient's",
      "2-year TRACP-5b profile was predicted from empirical-Bayes estimates",
      "fitted to the baseline and 3-month values (Mori 2018 model), and that",
      "profile drove the fracture hazard. Clinical fractures only (not",
      "asymptomatic morphometric vertebral fractures)."
    )
  )

  ini({
    # ---------------------------------------------------------------
    # Fracture hazard (Kasai 2021 Table 2, final model, N = 656).
    # hazard(t) = lambda * gamma * t^(gamma - 1); theta1 is log(lambda) at
    # TRACP-5b = 400 mU/dL with no prevalent vertebral fracture. Time is in
    # days: exp(-9.37) * 730^1.06 reproduces the 2-year risks of Figures 3-4.
    # ---------------------------------------------------------------
    lhaz_rate <- -9.37; label("Log Weibull scale lambda at TRACP-5b = 400 mU/dL and no baseline vertebral fracture; log(day^-gamma) (not stated)") # Kasai 2021 Table 2: theta1 = -9.37 (CV 9.10%)
    lhaz_shape <- log(1.06); label("Weibull shape gamma (unitless)") # Kasai 2021 Table 2: gamma = 1.06 (CV 11.6%)
    cov_tracp5b_haz <- 0.781; label("Effect of log TRACP-5b (centred on log 400) on log lambda (unitless)") # Kasai 2021 Table 2: theta2 = 0.781 (CV 29.2%)
    cov_vertebral_fracture_count_bl_haz <- 0.351; label("Effect of each baseline vertebral fracture on log lambda, per fracture (unitless)") # Kasai 2021 Table 2: theta3 = 0.351 (CV 28.9%)

    # ---------------------------------------------------------------
    # TRACP-5b K-PD marker model (Kasai 2021 Table S1, 'Adapted from Table 2
    # in Mori et al.'; identical to Mori_2018_zoledronicAcid).
    # ---------------------------------------------------------------
    lkel <- log(3.719e-3); label("Effect-site first-order disappearance rate KD (1/day)") # Kasai 2021 Table S1: KD = 3.719e-3 1/day
    lhill <- log(4.583e-1); label("Hill coefficient of the marker-synthesis inhibition (unitless)") # Kasai 2021 Table S1: gamma = 4.583e-1
    ledk50 <- log(5.776e-3); label("Drug signal KD * A giving half-maximal inhibition EKD50 (mg/day)") # Kasai 2021 Table S1: EKD50 = 5.776e-3 mg/day
    lkout <- log(4.584e-1); label("TRACP-5b first-order elimination rate Kout (1/day)") # Kasai 2021 Table S1: Kout = 4.584e-1 1/day
    lslope_dp <- log(2.688e-4); label("Linear time effect Slope on observed TRACP-5b (1/day)") # Kasai 2021 Table S1: Slope = 2.688e-4 1/day
    emax_dp <- -8.266e-2; label("Relative maximal time effect Emax on observed TRACP-5b (unitless)") # Kasai 2021 Table S1: Emax = -8.266e-2
    lemax_dp_t50 <- log(1.166e2); label("Time to half of the maximal time effect T50 (day)") # Kasai 2021 Table S1: T50 = 1.166e2 day
    cov_tracp5b_bl_edk50 <- -1.534; label("Power exponent of TRACP5B_BL on EKD50 (unitless)") # Kasai 2021 Table S1: baseline effect on EKD50 = -1.534
    cov_tracp5b_bl_slope <- -1.350; label("Power exponent of TRACP5B_BL on Slope (unitless)") # Kasai 2021 Table S1: baseline effect on Slope = -1.350
    cov_tracp5b_bl_emax_dp_t50 <- -1.319; label("Power exponent of TRACP5B_BL on T50 (unitless)") # Kasai 2021 Table S1: baseline effect on T50 = -1.319

    # BMD effect-compartment model (Kasai 2021 Table S1)
    lke0 <- log(3.802e-3); label("BMD equilibrium rate constant Ke0 (1/day)") # Kasai 2021 Table S1: Ke0 = 3.802e-3 1/day
    scale_bmd <- -2.521e-4; label("Ratio of BMD change to TRACP-5b change, Scale ((g/cm^2)/(mU/dL))") # Kasai 2021 Table S1: Scale = -2.521e-4
    cov_tracp5b_bl_scale <- -1.112; label("Power exponent of TRACP5B_BL on Scale, zoledronic-acid arm only (unitless)") # Kasai 2021 Table S1: TRACP-5b baseline effect on Scale = -1.112; arm restriction from Mori 2018 via Mori_2018_zoledronicAcid

    # ---------------------------------------------------------------
    # Interindividual variances (Kasai 2021 Table S1 diagonal). Table S1
    # prints no covariances; the Emax / Slope / T50 off-diagonals are
    # carried from Mori 2018 Table 2 via Mori_2018_zoledronicAcid.
    # ---------------------------------------------------------------
    etaledk50 ~ 2.255e-1 # Kasai 2021 Table S1: EKD50 variance 2.255e-1
    etaemax_dp + etalslope_dp + etalemax_dp_t50 ~ c(
      8.584e-2,
      -7.576e-2, 1.573e-1,
      -8.732e-2, 8.697e-2, 2.095
    ) # diagonal Kasai 2021 Table S1 (Emax 8.584e-2, Slope 1.573e-1, T50 2.095); covariances Mori 2018 Table 2 via Mori_2018_zoledronicAcid
    etalke0 ~ 1.406e-3 # Kasai 2021 Table S1: Ke0 variance 1.406e-3
    etascale_bmd ~ 2.361e-8 # Kasai 2021 Table S1: Scale variance 2.361e-8

    # Residual error (Kasai 2021 Table S1 sigma; additive, as in Mori_2018_zoledronicAcid)
    addSd_TRACP5b <- 35.51; label("Additive residual SD of TRACP-5b (mU/dL)") # Kasai 2021 Table S1: sigma = 3.551 x 10
    addSd_BMD <- 2.447e-2; label("Additive residual SD of BMD (g/cm^2)") # Kasai 2021 Table S1: sigma = 2.447e-2
  })

  model({
    # Centring value of the power covariates and of the hazard's TRACP-5b
    # term (Kasai 2021 Table 2 footnote: 400, near the median 394.5).
    TRACP5B_REF <- 400
    log_cov_ratio <- log(TRACP5B_BL / TRACP5B_REF)

    kd <- exp(lkel)
    hill <- exp(lhill)
    edk50 <- exp(ledk50 + etaledk50 + cov_tracp5b_bl_edk50 * log_cov_ratio)
    kout <- exp(lkout)
    slope_dp <- exp(lslope_dp + etalslope_dp + cov_tracp5b_bl_slope * log_cov_ratio)
    emax_dp_i <- emax_dp + etaemax_dp
    emax_dp_t50 <- exp(lemax_dp_t50 + etalemax_dp_t50 + cov_tracp5b_bl_emax_dp_t50 * log_cov_ratio)
    ke0 <- exp(lke0 + etalke0)
    scale_bmd_i <- (scale_bmd + etascale_bmd) *
      exp(ON_TREATMENT * cov_tracp5b_bl_scale * log_cov_ratio)

    marker0 <- TRACP5B_BL
    kin <- marker0 * kout

    # Table S1: dA/dt = -KD * A; EFF = (KD*A)^gamma / (EKD50^gamma + (KD*A)^gamma)
    d/dt(depot_kpd) <- -kd * depot_kpd
    drug_signal <- kd * depot_kpd
    eff <- drug_signal^hill / (edk50^hill + drug_signal^hill)

    # Table S1: dTRACP5b/dt = Kin * (1 - EFF) - Kout * TRACP5b
    d/dt(effect) <- kin * (1 - eff) - kout * effect
    effect(0) <- marker0

    # Table S1: TRACP5b(t) = TRACP5b * (1 + Slope * t + Emax * t / (T50 + t))
    TRACP5b <- effect * (1 + slope_dp * t + emax_dp_i * t / (emax_dp_t50 + t))

    # Table S1: dBMD/dt = Ke0 * (Scale * (TRACP5b - TRACP0) - (BMD - BMD0)),
    # driven by the marker state as in Mori_2018_zoledronicAcid.
    d/dt(bmd) <- ke0 * (scale_bmd_i * (effect - marker0) - (bmd - BMD_BL))
    bmd(0) <- BMD_BL
    BMD <- bmd

    # Kasai 2021 Table 2: Weibull hazard with the predicted TRACP-5b profile
    # (the drift-adjusted marker that Figure 2A compares with observations)
    # as a time-varying covariate.
    haz_shape <- exp(lhaz_shape)
    haz_rate <- exp(lhaz_rate + cov_tracp5b_haz * (log(TRACP5b) - log(TRACP5B_REF)) +
      cov_vertebral_fracture_count_bl_haz * VERTEBRAL_FRACTURE_COUNT_BL)
    hazard <- haz_rate * haz_shape * t^(haz_shape - 1)
    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)

    TRACP5b ~ add(addSd_TRACP5b)
    BMD ~ add(addSd_BMD)
  })
}
