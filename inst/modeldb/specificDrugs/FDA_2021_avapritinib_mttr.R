FDA_2021_avapritinib_mttr <- function() {
  description <- paste(
    "Parametric delayed-onset piecewise-Gompertz time-to-event exposure-efficacy",
    "model for morphological time to response (mTTR) in adults with systemic",
    "mastocytosis (Pure Pathologic Response-Evaluable [PPRE] population, n = 101",
    "across Studies BLU-285-2101 and BLU-285-2202; FDA NDA 212608 /S-006 and",
    "/S-007 Clinical Pharmacology Review, 2021, Section 4.2.2.2, Table 15).",
    "Baseline log-hazard (-8.56) is gated by a steep Hill onset in time",
    "(T50 = 1238 h, Hill = 37) and modulated by piecewise Gompertz shape",
    "parameters scaled per 1000 h (+0.65 for treatment duration <= 84 days",
    "[2016 h]; -0.1213 fixed for > 84 days), a linear effect of daily average",
    "avapritinib plasma concentration CAV (+0.00311 per ng/mL), and an additive",
    "log-hazard shift for mast cell leukemia (-1.27 vs ASM/SM-AHN/SSM). No PK",
    "layer, no between-subject random effect, and no residual error; exposes",
    "`hazard` (1/h), `cumhaz`, `sur`, and `prob_morphologic_response`. Fitted",
    "by the sponsor (Blueprint Medicines).",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research (CDER).",
    "Office of Clinical Pharmacology Review (Pharmacometric Review): Avapritinib (Ayvakit),",
    "NDA 212608 /S-006 and /S-007 (Blueprint Medicines Corporation), Decision Date 16 June 2021",
    "(signed 28 May 2021 and 4 June 2021). Section 4.2.2.2 Exposure-Efficacy Model Development",
    "and Results, Table 15 (Applicant Final TTE Model for Morphological Time to Response).",
    "Exposure derived from companion popPK model modellib('FDA_2021_avapritinib').",
    "URLs: https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/212608Orig1s006.pdf and",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2026/212608Orig1s007.pdf",
    sep = " "
  )
  vignette <- "FDA_2021_avapritinib"
  units <- list(
    time = "h",
    dosing = "n/a (no dosing events; exposure enters via the CAV covariate column in ng/mL)",
    concentration = "prob_morphologic_response (cumulative probability of morphologic response by time t, 0-1)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte  = "morphologic response cumulative hazard",
      units    = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CAV = list(
      description        = "Individual predicted daily average avapritinib plasma concentration (ng/mL)",
      units              = "ng/mL",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Predicted from the companion FDA_2021_avapritinib population PK model (Section 4.2.2). Enters linearly on the log-hazard with slope 0.00311 per ng/mL (Table 15).",
      source_name        = "Daily Caverage"
    ),
    TUMTP_MAST_CELL_LEUK = list(
      description        = "Mast cell leukemia subtype indicator (1 = MCL, 0 = ASM, SM-AHN, or SSM)",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = "Additive -1.27 shift on the log-hazard for patients with MCL compared to ASM, SM-AHN, or SSM (Table 15; n = 17/101 MCL in PPRE population).",
      source_name        = "MCL"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 101L,
    n_studies      = 2L,
    age_range      = "34-85 years",
    age_median     = "67 years (mean 65.1, SD 10.6)",
    weight_range   = "42.5-104.7 kg",
    weight_median  = "73.8 kg (mean 74.7, SD 15.6)",
    lbm_range      = "29.6-71.7 kg (median 53.1, mean 52.1, SD 11.6)",
    sex_female_pct = 43.6,
    race_ethnicity = c(White = 93.1, Black = 1.0, Asian = 2.0, Other = 4.0),
    disease_state  = "Systemic mastocytosis, Pure Pathologic Response-Evaluable (PPRE) population: SM-AHN (n = 72, 71.3%), MCL (n = 17, 16.8%), ASM (n = 10, 9.9%), SSM (n = 2, 2.0%)",
    dose_range     = "30-400 mg QD (48.5% at 200 mg QD, 35.6% at 300 mg QD)",
    notes          = "PPRE subpopulation of Studies BLU-285-2101 and BLU-285-2202 with RAC-adjudicated diagnosis of ASM, SM-AHN, MCL, or SSM. Baseline demographics from Table 12."
  )

  ini({
    # Applicant's Final Time-to-Event Exposure-Response Model for Morphological Time
    # to Response (Table 15; Source: Table 13 from Applicant's Exposure-Response Analysis).
    # Hazard: h(t) = exp(lhaz_base) * (t^hill / (t50^hill + t^hill)) *
    #   exp(gomp_t * (t / 1000) + cov_cav_haz * CAV + cov_tumtp_mast_cell_leuk_haz * MCL),
    # where gomp_t = gomp_haz_early for t <= 2016 h (84 days, 3 cycles) and
    # gomp_haz_late for t > 2016 h (verified against Figures 34, 35, and 36).
    lhaz_base                  <- -8.56;         label("Baseline log-hazard for morphologic response (1/h)") # Table 15 'Baseline hazard (log scale)' = -8.56 (RSE 2.92%, 95% CI -9.05, -8.07)
    lt50                       <- log(1238);     label("Time corresponding to half-maximal hazard onset (h)") # Table 15 'T50 (hours)' = 1238 (RSE 2.17%, 95% CI 1185, 1290)
    hill                       <- 37;            label("Hill coefficient for delayed hazard onset (unitless)") # Table 15 'Hill coefficient' = 37 (RSE 24.2%, 95% CI 19.4, 54.5)
    cov_cav_haz                  <- 0.00311;       label("Log-hazard slope per unit daily average avapritinib concentration (1/(ng/mL))") # Table 15 'Slope for Daily Caverage (ng/mL)' = 0.00311 (RSE 13%, 95% CI 0.00232, 0.0039)
    gomp_haz_early             <- 0.65;          label("Gompertz shape parameter for treatment duration <= 84 days, per 1000 h (1/(1000*h))") # Table 15 'gamma1 (<=84 days of treatment)' = 0.65 (RSE 28.1%, 95% CI 0.29, 1.01)
    gomp_haz_late              <- fixed(-0.1213); label("Gompertz shape parameter for treatment duration > 84 days, per 1000 h (1/(1000*h))") # Table 15 'gamma2 (>84 days of treatment)' = -0.1213 (fixed)
    cov_tumtp_mast_cell_leuk_haz <- -1.27;         label("Log-hazard shift for MCL vs ASM/SM-AHN/SSM (unitless)") # Table 15 'MCL versus ASM/SM-AHN/SSM' = -1.27 (RSE 29%, 95% CI -1.99, -0.55)
  })

  model({
    t50    <- exp(lt50)
    # Numerically stable Hill onset avoiding overflow of t^37 for large t
    t_pos  <- ifelse(time > 1e-6, time, 1e-6)
    hill_t <- 1 / (1 + (t50 / t_pos)^hill)

    # Piecewise Gompertz shape split at 84 days = 2016 h (3 cycles), time scaled per 1000 h
    gomp_t <- ifelse(time <= 2016, gomp_haz_early, gomp_haz_late)

    hazard <- exp(lhaz_base +
      gomp_t * (time / 1000) +
      cov_cav_haz * CAV +
      cov_tumtp_mast_cell_leuk_haz * TUMTP_MAST_CELL_LEUK) * hill_t

    d/dt(cumhaz) <- hazard
    cumhaz(0)    <- 0
    sur                       <- exp(-cumhaz)
    prob_morphologic_response <- 1 - sur
  })
}
