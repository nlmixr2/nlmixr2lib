Wang_2025_cinacalcet_ca_mbma <- function() {
  description <- paste0(
    "MBMA. Model-based meta-analysis of the serum calcium time course under ",
    "cinacalcet in patients with secondary hyperparathyroidism (SHPT) on chronic ",
    "kidney disease, fitted to study-arm-mean summary data digitised from ",
    "randomised controlled trials (26 trials / 4242 subjects screened; 20 trials ",
    "reported calcium; the dose-effect modelling used the 30-180 mg cinacalcet ",
    "dose range). The endpoint is the CHANGE FROM BASELINE in serum calcium (a ",
    "negative quantity, mg/dL), described by a mono-exponential approach-to-plateau ",
    "model E(t) = -Emax * (1 - exp(-k * t)) with Emax = 0.811 mg/dL and an onset ",
    "rate k = 4.64 /month (half-maximal effect at ln(2)/k = 0.15 months). A single ",
    "covariate was retained: a higher study-arm proportion of patients using ",
    "vitamin D compounds reduces the calcium-lowering Emax (-0.00588 mg/dL per ",
    "percentage point, centered at the 66% median). The study-level random effect ",
    "is exponential on Emax (12.1%); residual error is additive and reported ",
    "UNWEIGHTED (the source weights each study-arm observation by W = 1/sqrt(N) for ",
    "arm size N, which downstream simulation code must apply). Suitable simulation ",
    "scope is study-arm-mean calcium-change trajectories over ~0-13 months, NOT ",
    "individual-patient calcium. Companion endpoint models from the same paper are ",
    "modellib('Wang_2025_cinacalcet_pth_mbma') and ",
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
    time = "month (follow-up time after starting cinacalcet; the onset rate k is reported in 1/month)",
    dosing = "n/a (this MBMA has no exposure driver and consumes no rxode2 dose events; cinacalcet is titrated and the fit pools the 30-180 mg range)",
    concentration = "mg/dL (Cc is the study-arm mean CHANGE FROM BASELINE in serum calcium, a negative quantity; it is NOT a drug concentration)"
  )

  covariateData <- list(
    CONMED_VITAMIN_D_PCT = list(
      description = paste(
        "Study-arm percentage (0-100) of patients using vitamin D compounds",
        "(pooled active vitamin D / VDRA class). Enters the Emax of the calcium",
        "time course as a linear additive covariate centered at the 66% median",
        "(Wang 2025 Supplementary Method 5): more vitamin D use gives a smaller",
        "calcium-lowering effect. Arm-level aggregate (an MBMA covariate),",
        "time-fixed per arm."
      ),
      units = "%",
      type = "continuous",
      notes = paste(
        "The NONMEM code (Supplementary Method 5, CA model) centers at 66:",
        "TVEM = THETA(1) + (VitaminD - 66) * THETA(3). Verified against the",
        "paper's typical-value text: VD=50% gives Emax 0.905 (paper 'Emax value",
        "was 0.91 mg/dL'); VD=0% gives 1.20 and VD=100% gives 0.61 (Table 2,",
        "Discussion). 'Vitamin D compounds' in dialysis SHPT denotes the active",
        "vitamin D / VDRA class (calcitriol, paricalcitol, alfacalcidol,",
        "doxercalciferol, maxacalcitol), not nutritional colecalciferol.",
        "Reference as the source reports it: n/a -- continuous arm proportion (0-100%); centered at the 66% median."
      ),
      source_name = "VitaminD (Wang 2025 Supplementary Method 5 CA model; Table 1 theta(VD) on Emax)"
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
      "dialysis-dependent); baseline serum calcium 8.94-11.28 mg/dL (median 9.73)"
    ),
    dose_range = "Cinacalcet 30-180 mg (modelled dose range; titrated to effect)",
    data_source = paste(
      "Aggregate (study-arm-mean) data digitised from published figures and",
      "tables with GetData Graph Digitizer 2.25; no individual patient data.",
      "727 studies screened, 26 met inclusion (4242 subjects); 20 reported",
      "calcium. The dose-effect fit focused on the 30-180 mg range; 5 Asian",
      "trials and 1 US/EU trial dosed at 25-100 mg were held out (Fig 4)."
    ),
    notes = paste(
      "Model-based meta-analysis: the unit of analysis is the published trial",
      "ARM, so the reported variability is between-STUDY, not between-subject.",
      "Estimation in NONMEM 7.4 (FOCE-I). Covariate centering value 66% is the",
      "median arm proportion of vitamin D compound use."
    )
  )

  ini({
    # ================================================================
    # Mono-exponential approach-to-plateau model (Wang 2025
    # Supplementary Method 5, CA model; Equation 2):
    #   E(t) = -EM * (1 - exp(-k * t))
    # where EM (the maximal calcium reduction, mg/dL) carries a
    # vitamin-D-use covariate and an exponential study-level random
    # effect, and k is the first-order onset rate (1/month, no random
    # effect). The leading minus sign makes the change from baseline
    # negative (calcium falls). Point estimates are Wang 2025 Table 1,
    # "Estimates (RSE%)" column (final model), with the bootstrap median
    # and 95% CI per line. No parameter was held fixed.
    # ================================================================

    # EM is a positive magnitude (sign applied in model()); kept bare so
    # the vitamin-D covariate can enter additively (TVEM = THETA(1) +
    # (VitaminD-66)*THETA(3)).
    emax <- 0.811
    label("Maximal reduction in serum calcium from baseline (Emax); applied with a negative sign (mg/dL)")
    # Wang 2025 Table 1: Emax = 0.811 (RSE 4.0%); bootstrap median 0.809 (0.733, 0.874)

    # Vitamin-D-use covariate on Emax (Wang 2025 Table 1 'theta (VD) on
    # Emax'): linear additive slope, centered at the 66% median arm
    # proportion.
    #   TVEM = emax + (CONMED_VITAMIN_D_PCT - 66) * cov_conmed_vitamin_d_pct_emax
    cov_conmed_vitamin_d_pct_emax <- -0.00588
    label("Linear slope of calcium Emax on the arm percentage using vitamin D compounds, centered at 66 percent (mg/dL/%)")
    # Wang 2025 Table 1: theta(VD) on Emax = -0.00588 (RSE 20.7%); bootstrap median -0.00586 (-0.00826, -0.00274)

    # First-order onset rate k (1/month). Log-transformed to keep it
    # positive; the paper reports it on the linear scale (Table 1 "K").
    # No study-level random effect on k in the calcium model (NONMEM:
    # k = TVk).
    lkonset <- log(4.64)
    label("Log first-order onset rate of the calcium effect (paper: K); back-transformed 4.64 /month; half-maximal at ln(2)/k = 0.15 month (1/month)")
    # Wang 2025 Table 1: K = 4.64 (RSE 13.9%); bootstrap median 4.67 (3.14, 6.14)

    # ----------------------------------------------------------------
    # Study-level (between-trial) random effect, exponential, on Emax
    # only. Wang 2025 Table 1 reports 'eta Emax %' = 12.1, the omega (SD)
    # on the exponential scale; the ini() value is the VARIANCE. MBMA
    # STUDY-level eta (NOT individual between-subject variability).
    # ----------------------------------------------------------------
    eta_study_emax ~ 0.014641
    # Wang 2025 Table 1: eta Emax = 12.1% (RSE 22.9%); bootstrap median 10.8 (3.6, 16.8); omega = 0.121, variance = 0.121^2

    # ----------------------------------------------------------------
    # Residual error. Wang 2025 Supplementary Method 5 (CA model):
    #   Y = EFT + W * ERR(1),  W = 1/sqrt(NTRT)
    # i.e. ADDITIVE error weighted by the inverse square root of the
    # per-arm sample size. NONMEM $SIGMA is a VARIANCE, so the unweighted
    # additive SD is sqrt(1.881) = 1.3715 mg/dL. The W = 1/sqrt(N_arm)
    # weighting is applied downstream (MBMA convention); the expression
    # is left as sqrt(1.881) so the published number stays visible.
    # ----------------------------------------------------------------
    addSd <- sqrt(1.881)
    label("Additive residual SD on the study-arm mean calcium change; sqrt of the reported epsilon variance 1.881; per-observation SD is addSd / sqrt(N_arm) (mg/dL)")
    # Wang 2025 Table 1: epsilon = 1.881 (RSE 13.7%; variance); bootstrap median 1.849 (1.360, 2.421); SD = sqrt(1.881) = 1.3715
  })

  model({
    # No ODE state and no dosing: the endpoint is an algebraic function
    # of follow-up time only. `time` is the follow-up time in months
    # since starting cinacalcet.

    # Arm-level Emax: vitamin-D covariate enters additively, then the
    # exponential study-level random effect multiplies (Wang 2025
    # Supplementary Method 5: TVEM = THETA(1) + (VitaminD-66)*THETA(3);
    # EM = TVEM * exp(ETA(1))).
    emaxArm <- (emax + (CONMED_VITAMIN_D_PCT - 66) * cov_conmed_vitamin_d_pct_emax) *
      exp(eta_study_emax)

    # First-order onset rate (no random effect in the calcium model).
    konset <- exp(lkonset)

    # Study-arm mean CHANGE FROM BASELINE in serum calcium (mg/dL,
    # negative). Cc is the canonical observation name; here it is a
    # change from baseline, NOT a drug concentration. At time 0 the
    # bracket is 0 so Cc = 0; as time grows large Cc approaches -emaxArm.
    # Absolute calcium is baseline + Cc (computed in the vignette).
    Cc <- -emaxArm * (1 - exp(-konset * time))

    # Additive residual on the arm mean (Wang 2025: Y = EFT + W*ERR).
    Cc ~ add(addSd)
  })
}
