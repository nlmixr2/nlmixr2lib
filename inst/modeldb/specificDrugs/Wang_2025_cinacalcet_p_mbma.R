Wang_2025_cinacalcet_p_mbma <- function() {
  description <- paste0(
    "MBMA. Model-based meta-analysis of the serum phosphorus time course under ",
    "cinacalcet in patients with secondary hyperparathyroidism (SHPT) on chronic ",
    "kidney disease, fitted to study-arm-mean summary data digitised from ",
    "randomised controlled trials (26 trials / 4242 subjects screened; 17 trials ",
    "reported phosphorus; the dose-effect modelling used the 30-180 mg cinacalcet ",
    "dose range). The endpoint is the CHANGE FROM BASELINE in serum phosphorus (a ",
    "negative quantity, mg/dL), described by a mono-exponential approach-to-plateau ",
    "model E(t) = -Emax * (1 - exp(-k * t)) with Emax = 0.524 mg/dL and an onset ",
    "rate k = 2.4 /month (half-maximal effect at ln(2)/k = 0.29 months). No ",
    "covariate was retained (no significant covariate was found for the phosphorus ",
    "time-course parameters). Study-level random effects are exponential on Emax ",
    "(45.4%) and additive on the onset rate k (variance 0.763); residual error is ",
    "additive and reported UNWEIGHTED (the source weights each study-arm observation ",
    "by W = 1/sqrt(N) for arm size N, which downstream simulation code must apply). ",
    "Suitable simulation scope is study-arm-mean phosphorus-change trajectories over ",
    "~0-13 months, NOT individual-patient phosphorus. Companion endpoint models from ",
    "the same paper are modellib('Wang_2025_cinacalcet_pth_mbma') and ",
    "modellib('Wang_2025_cinacalcet_ca_mbma')."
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
    time = "month (follow-up time after starting cinacalcet; the onset rate k is reported in 1/month)",
    dosing = "n/a (this MBMA has no exposure driver and consumes no rxode2 dose events; cinacalcet is titrated and the fit pools the 30-180 mg range)",
    concentration = "mg/dL (Cc is the study-arm mean CHANGE FROM BASELINE in serum phosphorus, a negative quantity; it is NOT a drug concentration)"
  )

  # The final phosphorus model retained NO covariates. Wang 2025
  # Results: "No significant covariates were found for serum phosphorus
  # time-course model parameters." The covariates screened across the
  # three endpoints (age, sex, baseline calcium / phosphorus, dialysis
  # duration, phosphate-binder use, etc.) are documented in the PTH and
  # calcium models and in the vignette; none is referenced here, so this
  # model declares no covariateData to avoid a "declared but unused"
  # convention warning.

  population <- list(
    species = "human",
    n_subjects = 4242L,
    n_studies = 17L,
    age_range = "mean 55.7 years across the pooled cohort (Wang 2025 Results)",
    sex_female_pct = 39.6,
    disease_state = paste(
      "Secondary hyperparathyroidism in chronic kidney disease (mostly",
      "dialysis-dependent); baseline serum phosphorus 4.4-7.1 mg/dL (median 5.75)"
    ),
    dose_range = "Cinacalcet 30-180 mg (modelled dose range; titrated to effect)",
    data_source = paste(
      "Aggregate (study-arm-mean) data digitised from published figures and",
      "tables with GetData Graph Digitizer 2.25; no individual patient data.",
      "727 studies screened, 26 met inclusion (4242 subjects); 17 reported",
      "phosphorus. The dose-effect fit focused on the 30-180 mg range; 5 Asian",
      "trials and 1 US/EU trial dosed at 25-100 mg were held out (Fig 4)."
    ),
    notes = paste(
      "Model-based meta-analysis: the unit of analysis is the published trial",
      "ARM, so the reported variability is between-STUDY, not between-subject.",
      "Estimation in NONMEM 7.4 (FOCE-I)."
    )
  )

  ini({
    # ================================================================
    # Mono-exponential approach-to-plateau model (Wang 2025
    # Supplementary Method 5, P model; Equation 2):
    #   E(t) = -EM * (1 - exp(-k * t))
    # where EM (the maximal phosphorus reduction, mg/dL) carries an
    # exponential study-level random effect and k (the first-order onset
    # rate, 1/month) carries an ADDITIVE study-level random effect
    # (NONMEM: k = TVk + ETA(2)). The leading minus sign makes the
    # change from baseline negative (phosphorus falls). Point estimates
    # are Wang 2025 Table 1, "Estimates (RSE%)" column (final model),
    # with the bootstrap median and 95% CI per line. No parameter was
    # held fixed.
    # ================================================================

    # EM is a positive magnitude (sign applied in model()); kept bare
    # (no covariate, exponential random effect applied in model()).
    emax <- 0.524
    label("Maximal reduction in serum phosphorus from baseline (Emax); applied with a negative sign (mg/dL)")
    # Wang 2025 Table 1: Emax = 0.524 (RSE 14.1%); bootstrap median 0.539 (0.396, 0.677)

    # First-order onset rate k (1/month). The typical value is stored
    # log-transformed (lkel) per convention; the paper's P model gives k
    # an ADDITIVE study-level random effect (NONMEM: k = TVk + ETA(2)),
    # which is applied to the back-transformed typical value in model()
    # (kelArm <- exp(lkel) + eta_study_kel), so TVk = exp(lkel) = 2.4
    # exactly matches THETA(2). Half-maximal effect at ln(2)/k = 0.29 month.
    lkonset <- log(2.4)
    label("Log first-order onset rate of the phosphorus effect (paper: K); back-transformed 2.4 /month; half-maximal at ln(2)/k = 0.29 month (1/month)")
    # Wang 2025 Table 1: K = 2.4 (RSE 22.4%); bootstrap median 2.2 (1.5, 2.9)

    # ----------------------------------------------------------------
    # Study-level (between-trial) random effects. Emax is exponential;
    # k is ADDITIVE (see below). MBMA STUDY-level etas (NOT individual
    # between-subject variability).
    # ----------------------------------------------------------------

    # Exponential random effect on Emax. Wang 2025 Table 1 reports
    # 'eta Emax %' = 45.4, the omega (SD) on the exponential scale; the
    # ini() value is the VARIANCE.
    eta_study_emax ~ 0.206116
    # Wang 2025 Table 1: eta Emax = 45.4% (RSE 26.7%); bootstrap median 42.2 (18.9, 67.4); omega = 0.454, variance = 0.454^2

    # ADDITIVE random effect on the onset rate k (NONMEM: k = TVk +
    # ETA(2)). Wang 2025 Table 1 reports 'eta K' = 0.763 as a plain
    # NONMEM $OMEGA VARIANCE on the linear k scale (not a percentage, so
    # not an exponential omega). Added to kel in model(). Note this
    # additive form can in principle draw a non-positive k in the tail
    # of a stochastic cohort; typical-value replication (zeroRe) is
    # unaffected, and the vignette caps / screens draws for the VPC.
    eta_study_kel ~ 0.763
    # Wang 2025 Table 1: eta K = 0.763 (RSE 21.8%; additive variance on k); bootstrap median 0.726 (0.158, 1.074)

    # ----------------------------------------------------------------
    # Residual error. Wang 2025 Supplementary Method 5 (P model):
    #   Y = EFT + W * ERR(1),  W = 1/sqrt(NTRT)
    # i.e. ADDITIVE error weighted by the inverse square root of the
    # per-arm sample size. NONMEM $SIGMA is a VARIANCE, so the unweighted
    # additive SD is sqrt(1.597) = 1.2637 mg/dL. The W = 1/sqrt(N_arm)
    # weighting is applied downstream (MBMA convention); the expression
    # is left as sqrt(1.597) so the published number stays visible.
    # ----------------------------------------------------------------
    addSd <- sqrt(1.597)
    label("Additive residual SD on the study-arm mean phosphorus change; sqrt of the reported epsilon variance 1.597; per-observation SD is addSd / sqrt(N_arm) (mg/dL)")
    # Wang 2025 Table 1: epsilon = 1.597 (RSE 5.2%; variance); bootstrap median 1.572 (1.431, 1.713); SD = sqrt(1.597) = 1.2637
  })

  model({
    # No ODE state and no dosing: the endpoint is an algebraic function
    # of follow-up time only. `time` is the follow-up time in months
    # since starting cinacalcet.

    # Arm-level Emax (exponential study-level random effect).
    emaxArm <- emax * exp(eta_study_emax)

    # Arm-level onset rate (ADDITIVE study-level random effect, per the
    # paper's P model k = TVk + ETA(2); TVk = exp(lkel) = 2.4).
    kelArm <- exp(lkonset) + eta_study_kel

    # Study-arm mean CHANGE FROM BASELINE in serum phosphorus (mg/dL,
    # negative). Cc is the canonical observation name; here it is a
    # change from baseline, NOT a drug concentration. At time 0 the
    # bracket is 0 so Cc = 0; as time grows large Cc approaches -emaxArm.
    # Absolute phosphorus is baseline + Cc (computed in the vignette).
    Cc <- -emaxArm * (1 - exp(-kelArm * time))

    # Additive residual on the arm mean (Wang 2025: Y = EFT + W*ERR).
    Cc ~ add(addSd)
  })
}
