Kasai_2021_zoledronicAcid_fracture_bmd <- function() {
  description <- paste(
    "Weibull parametric time-to-event model of clinical fracture in Japanese",
    "patients with primary osteoporosis given once-yearly IV zoledronic acid",
    "5 mg or placebo for 2 years (ZONE study, 306-patient subset with lumbar",
    "BMD), driven by the time-varying percent change from baseline in",
    "lumbar-spine (L2-L4) bone mineral density and the number of baseline",
    "(prevalent) vertebral fractures: hazard(t) = lambda * gamma *",
    "t^(gamma - 1), log(lambda) = theta1 + theta2 * BMD%change + theta3 *",
    "VERTEBRAL_FRACTURE_COUNT_BL. The BMD profile comes from the Mori 2018",
    "model carried in this file (a K-PD TRACP-5b marker model whose marker",
    "drives a BMD effect compartment). The fracture risk to time t is",
    "1 - sur, with sur = exp(-cumhaz). Alternative to the paper's final",
    "TRACP-5b model, Kasai_2021_zoledronicAcid_fracture_tracp5b (Table 4)."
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
      description = "Baseline (pre-dose) serum TRACP-5b. Sets the marker steady state (Kin = TRACP5B_BL * Kout, effect(0) = TRACP5B_BL) and enters EKD50, Slope, T50 and (active arm) Scale as a power covariate centred on 400 mU/dL. It does not enter this file's hazard directly.",
      units = "mU/dL",
      type = "continuous",
      notes = "Kasai 2021 Table 1 (all 656 patients): 419.1 +/- 154.1 mU/dL (range 143-1240); the 306-patient BMD subset is not summarised separately. Reference: n/a -- power-model standardisation to 400 mU/dL.",
      source_name = "Baseline TRACP-5b (Kasai 2021 Table 1)"
    ),
    BMD_BL = list(
      description = "Baseline lumbar-spine (L2-L4) bone mineral density by DXA. Initial condition and deviation reference of the BMD effect-compartment ODE, and the denominator of the BMD percent change that drives the fracture hazard.",
      units = "g/cm^2",
      type = "continuous",
      notes = "Kasai 2021 Table 1: 0.677 +/- 0.094 g/cm^2 (range 0.36-0.98), measured in 306 of the 656 patients. Reference: n/a -- per-subject anchor, no covariate effect.",
      source_name = "Baseline lumbar spine BMD (Kasai 2021 Table 1)"
    ),
    VERTEBRAL_FRACTURE_COUNT_BL = list(
      description = "Number of prevalent vertebral fractures at baseline (integer count). Enters the log Weibull scale linearly.",
      units = "(count)",
      type = "count",
      notes = "Kasai 2021 Table 1, counts 0/1/2/3/4/5/6 = 64/325/170/69/23/4/1 in all 656 patients; the 306-patient BMD subset is not summarised separately. Reference: 0 (no prevalent vertebral fracture); the log-hazard term is theta3 * count with no centring.",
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
    n_subjects = 306L,
    n_studies = 1L,
    age_range = "not reported for the BMD subset (all 656 analysed patients: 65-88 years, mean 74.1 +/- 5.4)",
    weight_range = "not reported for the BMD subset (all 656 analysed patients: 32.1-83.6 kg, mean 52.2 +/- 7.9)",
    sex_female_pct = NA_real_,
    race_ethnicity = c(Japanese = 100),
    disease_state = "Primary osteoporosis (Japanese ZONE study, randomised placebo-controlled, 2 years).",
    dose_range = "Zoledronic acid 5 mg IV over 15 minutes once yearly (day 0 and month 12), N = 145; placebo, N = 161.",
    regions = "Japan",
    bl_bmd_g_per_cm2 = "Mean 0.677 +/- 0.094 (range 0.36-0.98)",
    notes = paste(
      "Kasai 2021 Table 1 footnote: lumbar spine BMD was available for 306 of",
      "the 656 analysed patients (145 zoledronic acid, 161 placebo); sex is",
      "93.9% female in the full 656. In the paper each patient's 2-year BMD",
      "profile was predicted from empirical-Bayes estimates fitted to the",
      "baseline and 6-month BMD values (Mori 2018 model), and that profile",
      "drove the fracture hazard. In this subset no zoledronic-acid patient",
      "had a clinical fracture after month 12 (Figure S3 note)."
    )
  )

  ini({
    # ---------------------------------------------------------------
    # Fracture hazard (Kasai 2021 Table 4, BMD predictor, N = 306).
    # hazard(t) = lambda * gamma * t^(gamma - 1); theta1 is log(lambda) at
    # no BMD change and no prevalent vertebral fracture. Time in days, as
    # in Kasai_2021_zoledronicAcid_fracture_tracp5b.
    # ---------------------------------------------------------------
    lhaz_rate <- -9.36; label("Log Weibull scale lambda at no BMD change and no baseline vertebral fracture; log(day^-gamma) (not stated)") # Kasai 2021 Table 4: theta1 = -9.36 (CV 9.96%)
    lhaz_shape <- log(1.06); label("Weibull shape gamma (unitless)") # Kasai 2021 Table 4: gamma = 1.06 (CV 13.3%)
    cov_bmdpct_haz <- -0.115; label("Effect of the percent change from baseline in lumbar BMD on log lambda (1/%)") # Kasai 2021 Table 4: theta2 = -0.115 (CV 50.4%)
    cov_vertebral_fracture_count_bl_haz <- 0.352; label("Effect of each baseline vertebral fracture on log lambda, per fracture (unitless)") # Kasai 2021 Table 4: theta3 = 0.352 (CV 58.5%)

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
    # Centring value of the baseline-TRACP-5b power covariates (Kasai 2021
    # Table S1 / Mori 2018; 400 is near the median 394.5, Table 2 footnote).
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

    # Kasai 2021 Table 4: Weibull hazard with the predicted BMD profile as a
    # time-varying covariate. BMD%change is in percent of baseline: a
    # per-fraction reading of theta2 = -0.115 would move the hazard by under
    # 1% across the observed BMD range and could not be significant.
    bmd_pct_change <- 100 * (bmd - BMD_BL) / BMD_BL
    haz_shape <- exp(lhaz_shape)
    haz_rate <- exp(lhaz_rate + cov_bmdpct_haz * bmd_pct_change +
      cov_vertebral_fracture_count_bl_haz * VERTEBRAL_FRACTURE_COUNT_BL)
    hazard <- haz_rate * haz_shape * t^(haz_shape - 1)
    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)

    TRACP5b ~ add(addSd_TRACP5b)
    BMD ~ add(addSd_BMD)
  })
}
