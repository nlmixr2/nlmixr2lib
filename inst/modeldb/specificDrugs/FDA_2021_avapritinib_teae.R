FDA_2021_avapritinib_teae <- function() {
  description <- paste(
    "Parametric Gompertz time-to-event exposure-safety model for time to first",
    "grade >= 3 treatment-emergent adverse event (TEAE) in adults with GIST",
    "(n = 383) or systemic mastocytosis (n = 144) treated with oral avapritinib",
    "30-600 mg QD across 4 clinical studies (n = 527; FDA NDA 212608 /S-006",
    "and /S-007 Clinical Pharmacology Review, 2021, Section 4.2.1.2, Table 9).",
    "Log-hazard combines baseline log-hazard (-10.8), a power exposure term",
    "CAV^0.16 (individual predicted average concentration in ng/mL from",
    "FDA_2021_avapritinib), Gompertz shape (-0.000115 1/h), and additive",
    "disease-subtype shifts on both baseline log-hazard and Gompertz shape for",
    "SM-AHN (+1.34, -0.000269 1/h) and mast cell leukemia (+0.88, -0.000162 1/h).",
    "No PK layer, no between-subject random effect, and no residual error;",
    "exposes `hazard` (1/h), `cumhaz`, `sur`, and `prob_teae_grade3`. Fitted by",
    "the sponsor (Blueprint Medicines) and verified by the FDA reviewer (Table 11).",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research (CDER).",
    "Office of Clinical Pharmacology Review (Pharmacometric Review): Avapritinib (Ayvakit),",
    "NDA 212608 /S-006 and /S-007 (Blueprint Medicines Corporation), Decision Date 16 June 2021",
    "(signed 28 May 2021 and 4 June 2021). Section 4.2.1.2 Exposure-Safety Model Development",
    "and Results, Table 9 (Applicant Final Grade 3+ TEAE TTE Model) and Section 4.2.1.5",
    "Table 11 (FDA Reviewer Independent Verification). Exposure derived from companion popPK",
    "model modellib('FDA_2021_avapritinib').",
    "URLs: https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/212608Orig1s006.pdf and",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2026/212608Orig1s007.pdf",
    sep = " "
  )
  vignette <- "FDA_2021_avapritinib"
  units <- list(
    time = "h",
    dosing = "n/a (no dosing events; exposure enters via the CAV covariate column in ng/mL)",
    concentration = "prob_teae_grade3 (cumulative probability of a first grade >= 3 TEAE by time t, 0-1)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte  = "grade 3+ TEAE cumulative hazard",
      units    = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CAV = list(
      description        = "Individual predicted average avapritinib plasma concentration from first dose to time t (AUCcumulative / t)",
      units              = "ng/mL",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Predicted from the companion FDA_2021_avapritinib population PK model (Section 4.2.1). Enters the Gompertz log-hazard via +CAV^0.16 (Table 9 'Exponent for Caverage (ng/mL)' = 0.16; verified against Figures 21 and 22).",
      source_name        = "Caverage"
    ),
    TUMTP_SM_AHN = list(
      description        = "Systemic mastocytosis with associated hematological neoplasm subtype indicator (1 = SM-AHN, 0 = other)",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = "Mutually exclusive with TUMTP_MAST_CELL_LEUK; both = 0 selects GIST or other SM subtypes (ASM, ISM, SSM). Shifts baseline log-hazard by +1.34 and Gompertz shape by -0.000269 1/h (Table 9).",
      source_name        = "SM-AHN"
    ),
    TUMTP_MAST_CELL_LEUK = list(
      description        = "Mast cell leukemia subtype indicator (1 = MCL, 0 = other)",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = "Mutually exclusive with TUMTP_SM_AHN; both = 0 selects GIST or other SM subtypes (ASM, ISM, SSM). Shifts baseline log-hazard by +0.88 and Gompertz shape by -0.000162 1/h (Table 9; 95% CI for shape effect includes zero).",
      source_name        = "MCL"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 527L,
    n_studies      = 4L,
    age_range      = "44.6% >= 65 years, 55.4% < 65 years (Table 7)",
    weight_range   = "39.5-156.3 kg",
    weight_median  = "73.8 kg (mean 75.9, CV 25.4%)",
    sex_female_pct = 38.5,
    race_ethnicity = c(White = 74.8, `Non-White` = 17.3, Unknown = 8.0),
    disease_state  = "GIST (n = 383) and systemic mastocytosis (n = 144: 87 SM-AHN, 23 MCL, 17 ASM, 14 ISM, 2 SSM, 1 Not SM)",
    dose_range     = "30-600 mg QD (GIST); 30-400 mg QD (SM)",
    notes          = "Exposure-safety dataset pooled across Studies BLU-285-1101 (n = 221, GIST), BLU-285-1303 (n = 162, GIST), BLU-285-2101 (n = 86, SM), and BLU-285-2202 (n = 58, SM). Baseline demographics from Table 7."
  )

  ini({
    # Applicant's Final Exposure-Response Model for Grade 3+ TEAEs (Table 9;
    # verified by FDA Reviewer in Table 11 Reference run, OFV = 6956.5).
    # Hazard: h(t) = exp(lhaz_base + cov_tumtp_sm_ahn_haz*SM_AHN +
    #   cov_tumtp_mast_cell_leuk_haz*MCL + CAV^cov_cav_haz +
    #   (gomp_haz + cov_tumtp_sm_ahn_gomp*SM_AHN + cov_tumtp_mast_cell_leuk_gomp*MCL)*t).
    lhaz_base                   <- -10.8;     label("Gompertz baseline log-hazard for grade >= 3 TEAE at reference covariates (1/h)") # Table 9 'Baseline hazard (log scale)' = -10.8 (95% CI -11.4, -10.2)
    gomp_haz                    <- -0.000115; label("Gompertz shape parameter on time for GIST and other SM (1/h)") # Table 9 'Shape parameter' = -0.000115 (95% CI -0.000154, -0.0000761)
    cov_cav_haz                   <- 0.16;      label("Power exponent on average avapritinib concentration CAV in log-hazard (unitless)") # Table 9 'Exponent for Caverage (ng/mL)' = 0.16 (95% CI 0.13, 0.19)
    cov_tumtp_sm_ahn_haz          <- 1.34;      label("Log-hazard shift for SM-AHN subtype vs GIST and other SM (unitless)") # Table 9 'SM-AHN effect on baseline hazard' = 1.34 (95% CI 0.97, 1.70)
    cov_tumtp_mast_cell_leuk_haz  <- 0.88;      label("Log-hazard shift for MCL subtype vs GIST and other SM (unitless)") # Table 9 'MCL effect on baseline hazard' = 0.88 (95% CI 0.22, 1.55)
    cov_tumtp_sm_ahn_gomp         <- -0.000269; label("Additive shift on Gompertz shape parameter for SM-AHN subtype (1/h)") # Table 9 'SM-AHN effect on shape parameter' = -0.000269 (95% CI -0.000459, -0.0000787)
    cov_tumtp_mast_cell_leuk_gomp <- -0.000162; label("Additive shift on Gompertz shape parameter for MCL subtype (1/h)") # Table 9 'MCL effect on shape parameter' = -0.000162 (95% CI -0.000423, 0.0000989)
  })

  model({
    gamma_t <- gomp_haz +
      cov_tumtp_sm_ahn_gomp * TUMTP_SM_AHN +
      cov_tumtp_mast_cell_leuk_gomp * TUMTP_MAST_CELL_LEUK
    cav_eff <- ifelse(CAV > 0, CAV^cov_cav_haz, 0)

    hazard <- exp(lhaz_base +
      cov_tumtp_sm_ahn_haz * TUMTP_SM_AHN +
      cov_tumtp_mast_cell_leuk_haz * TUMTP_MAST_CELL_LEUK +
      cav_eff +
      gamma_t * time)

    d/dt(cumhaz) <- hazard
    cumhaz(0)    <- 0
    sur              <- exp(-cumhaz)
    prob_teae_grade3 <- 1 - sur
  })
}
