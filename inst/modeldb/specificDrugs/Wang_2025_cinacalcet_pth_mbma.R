Wang_2025_cinacalcet_pth_mbma <- function() {
  description <- paste0(
    "MBMA. Model-based meta-analysis of the serum parathyroid hormone (PTH) ",
    "time course under cinacalcet in patients with secondary hyperparathyroidism ",
    "(SHPT) on chronic kidney disease, fitted to study-arm-mean summary data ",
    "digitised from randomised controlled trials (26 trials / 4242 subjects ",
    "screened; 20 trials reported PTH; the dose-effect modelling used the ",
    "30-180 mg cinacalcet dose range). The endpoint is the CHANGE FROM ",
    "BASELINE in serum PTH (a negative quantity, pg/mL), described by an ",
    "Emax-in-time model E(t) = -Emax * t / (ET50 + t) with Emax = 308 pg/mL and ",
    "ET50 = 0.46 months (time to half-maximal effect). A single covariate was ",
    "retained: baseline PTH increases Emax linearly (+0.503 pg/mL of maximal ",
    "reduction per 1 pg/mL of baseline above the 636 pg/mL median). Study-level ",
    "random effects are exponential on Emax (19.3%) and on ET50 (67.7%); ",
    "residual error is proportional and reported UNWEIGHTED (the source weights ",
    "each study-arm observation by W = 1/sqrt(N) for arm size N, which downstream ",
    "simulation code must apply). Suitable simulation scope is study-arm-mean ",
    "PTH-change trajectories over ~0-13 months, NOT individual-patient PTH. ",
    "Companion endpoint models from the same paper are ",
    "modellib('Wang_2025_cinacalcet_ca_mbma') and ",
    "modellib('Wang_2025_cinacalcet_p_mbma')."
  )

  reference <- paste(
    "Wang H, Qiu H, Liu Q, Chen X, Liu D, Li L (2025).",
    "Pharmacodynamic Modeling of Cinacalcet in Secondary Hyperparathyroidism:",
    "Efficacy and Influencing Factors Analysis.",
    "J Endocr Soc. 2025;9(5):bvaf021.",
    "doi:10.1210/jendso/bvaf021.",
    sep = " "
  )
  vignette <- "Wang_2025_cinacalcet_secondary_hyperparathyroidism"

  units <- list(
    time = "month (follow-up time after starting cinacalcet; ET50 is reported in months)",
    dosing = "n/a (this MBMA has no exposure driver and consumes no rxode2 dose events; cinacalcet is titrated and the fit pools the 30-180 mg range)",
    concentration = "pg/mL (Cc is the study-arm mean CHANGE FROM BASELINE in serum PTH, a negative quantity; it is NOT a drug concentration)"
  )

  covariateData <- list(
    PARATHYROID_HORMONE = list(
      description = paste(
        "Study-arm baseline serum parathyroid hormone concentration. Enters the",
        "Emax of the PTH time course as a linear additive covariate centered at",
        "the 636 pg/mL cohort median (Wang 2025 Results): a higher baseline PTH",
        "gives a larger maximal reduction. Arm-level aggregate (an MBMA covariate),",
        "time-fixed per arm."
      ),
      units = "pg/mL",
      type = "continuous",
      notes = paste(
        "Wang 2025 Results report baseline PTH from 174.2 to 1281.4 pg/mL",
        "(median 636 pg/mL). The NONMEM code (Supplementary Method 5) centers at",
        "636: TVEM = THETA(1) + (Baseline - 636) * THETA(3). Used here as an",
        "arm-level baseline covariate rather than a per-subject observation.",
        "Reference as the source reports it: n/a -- continuous; centered at the 636 pg/mL cohort median."
      ),
      source_name = "Baseline (Wang 2025 Supplementary Method 5 PTH model; Table 1 theta(baseline) on Emax)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 4242L,
    n_studies = 20L,
    age_range = "mean 55.7 years across the pooled cohort (Wang 2025 Results)",
    sex_female_pct = 39.6,
    disease_state = paste(
      "Secondary hyperparathyroidism in chronic kidney disease (mostly",
      "dialysis-dependent); baseline PTH 174.2-1281.4 pg/mL (median 636)"
    ),
    dose_range = "Cinacalcet 30-180 mg (modelled dose range; titrated to effect)",
    data_source = paste(
      "Aggregate (study-arm-mean) data digitised from published figures and",
      "tables with GetData Graph Digitizer 2.25; no individual patient data.",
      "727 studies screened, 26 met inclusion (4242 subjects); 20 reported PTH.",
      "The dose-effect fit focused on the 30-180 mg range; 5 Asian trials and 1",
      "US/EU trial dosed at 25-100 mg were held out as external controls (Fig 4)."
    ),
    notes = paste(
      "Model-based meta-analysis: the unit of analysis is the published trial",
      "ARM, so the reported variability is between-STUDY, not between-subject.",
      "Estimation in NONMEM 7.4 (FOCE-I). Covariate centering value 636 pg/mL is",
      "the cohort median baseline PTH."
    )
  )

  ini({
    # ================================================================
    # Emax-in-time model (Wang 2025 Supplementary Method 5, PTH model;
    # Equation 1):
    #   E(t) = -(EM * t) / (ET + t)
    # where EM (the maximal PTH reduction, pg/mL) carries a baseline-PTH
    # covariate and an exponential study-level random effect, and ET is
    # ET50 (months) with its own exponential random effect. The leading
    # minus sign makes the change from baseline negative (PTH falls).
    # All point estimates are Wang 2025 Table 1, "Estimates (RSE%)"
    # column (final model); the bootstrap median and 95% CI from the
    # same table are recorded per line. No parameter was held fixed.
    # ================================================================

    # EM is a positive magnitude (the sign is applied in model()), so it
    # is kept bare rather than log-transformed: the baseline covariate
    # enters it additively (TVEM = THETA(1) + (Baseline-636)*THETA(3)),
    # which a log scale could not express.
    emax <- 308
    label("Maximal reduction in serum PTH from baseline (Emax); applied with a negative sign (pg/mL)")
    # Wang 2025 Table 1: Emax = 308 (RSE 5.9%); bootstrap median 310 (273, 350)

    # Baseline-PTH covariate on Emax (Wang 2025 Table 1 'theta (baseline)
    # on Emax'): linear additive slope, centered at 636 pg/mL.
    #   TVEM = emax + (PARATHYROID_HORMONE - 636) * cov_parathyroid_hormone_emax
    cov_parathyroid_hormone_emax <- 0.503
    label("Linear slope of Emax on baseline PTH, centered at 636 pg/mL; pg/mL of Emax per pg/mL of baseline (unitless)")
    # Wang 2025 Table 1: theta(baseline) on Emax = 0.503 (RSE 8.4%); bootstrap median 0.508 (0.421, 0.626)

    # ET50 (months) fitted in log space to keep it positive; the paper
    # reports the value on the linear scale.
    let50 <- log(0.46)
    label("Log time to half-maximal PTH effect (ET50); back-transformed 0.46 month (month)")
    # Wang 2025 Table 1: ET50 = 0.46 (RSE 18.0%); bootstrap median 0.45 (0.307, 0.650)

    # ----------------------------------------------------------------
    # Study-level (between-trial) random effects, exponential. Wang 2025
    # Table 1 reports these as percentages ('eta Emax %' = 19.3,
    # 'eta ET50 %' = 67.7), i.e. the omega (SD) on the exponential
    # scale; the ini() value is the VARIANCE = (%/100)^2. These are
    # MBMA STUDY-level etas (NOT individual between-subject variability).
    # ----------------------------------------------------------------
    eta_study_emax ~ 0.037249
    # Wang 2025 Table 1: eta Emax = 19.3% (RSE 21.1%); bootstrap median 18.3 (9.5, 27.1); omega = 0.193, variance = 0.193^2

    eta_study_let50 ~ 0.458329
    # Wang 2025 Table 1: eta ET50 = 67.7% (RSE 17.5%); bootstrap median 65.9 (36.6, 93.9); omega = 0.677, variance = 0.677^2

    # ----------------------------------------------------------------
    # Residual error. Wang 2025 Supplementary Method 5 (PTH model):
    #   Y = EFT * (1 + W * ERR(1)),  W = 1/sqrt(NTRT)
    # i.e. PROPORTIONAL error weighted by the inverse square root of the
    # per-arm sample size. NONMEM $SIGMA is a VARIANCE, so the unweighted
    # proportional SD is sqrt(1.463) = 1.2096. The W = 1/sqrt(N_arm)
    # weighting is applied downstream in simulation code, following the
    # library's MBMA convention (Chen_2025_methotrexate_das28_mbma,
    # Boucher_2018_naproxen_mbma); the expression is left as sqrt(1.463)
    # so the published number stays visible.
    # ----------------------------------------------------------------
    propSd <- sqrt(1.463)
    label("Proportional residual SD on the study-arm mean PTH change; sqrt of the reported epsilon variance 1.463; per-observation SD is propSd / sqrt(N_arm) (fraction)")
    # Wang 2025 Table 1: epsilon = 1.463 (RSE 14.0%; variance); bootstrap median 1.453 (1.105, 1.825); SD = sqrt(1.463) = 1.2096
  })

  model({
    # This MBMA has no ODE state and no dosing: the endpoint is an
    # algebraic function of follow-up time only. `time` is the
    # follow-up time in months since starting cinacalcet.

    # Arm-level Emax: baseline-PTH covariate enters additively, then the
    # exponential study-level random effect multiplies (Wang 2025
    # Supplementary Method 5: TVEM = THETA(1) + (Baseline-636)*THETA(3);
    # EM = TVEM * EXP(ETA(1))).
    emaxArm <- (emax + (PARATHYROID_HORMONE - 636) * cov_parathyroid_hormone_emax) *
      exp(eta_study_emax)

    # Arm-level ET50 with its own exponential study-level random effect
    # (ET = THETA(2) * EXP(ETA(2))).
    et50Arm <- exp(let50 + eta_study_let50)

    # Study-arm mean CHANGE FROM BASELINE in serum PTH (pg/mL, negative).
    # Cc is the canonical observation name; here it is a change from
    # baseline, NOT a drug concentration (same convention as
    # Boucher_2018_naproxen_mbma / Chen_2025_methotrexate_das28_mbma).
    # At time 0 the fraction is 0 so Cc = 0; as time grows large Cc
    # approaches -emaxArm. Absolute PTH is baseline + Cc (computed in the
    # vignette).
    Cc <- -(emaxArm * time) / (et50Arm + time)

    # Proportional residual on the arm mean (Wang 2025: Y = EFT*(1 + W*ERR)).
    Cc ~ prop(propSd)
  })
}
