Li_2023_toripalimab_pfs <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-efficacy model for PROGRESSION-FREE ",
    "SURVIVAL across toripalimab average serum concentration (CAV) quartiles ",
    "versus placebo plus chemotherapy in adults with recurrent or metastatic ",
    "nasopharyngeal carcinoma in the phase III JUPITER-02 study (Li 2023, ",
    "n = 234: 92 toripalimab + gemcitabine/cisplatin patients split into four ",
    "equal quartiles of 23 patients each, and 142 placebo + chemotherapy ",
    "reference patients; 98 progression/death events). Each exposure quartile ",
    "(Q1 25.2-40.5, Q2 40.5-49.9, Q3 49.9-60.3, Q4 60.3-94.9 ug/mL) carries ",
    "its own log hazard ratio relative to placebo + chemotherapy (CAV = 0): ",
    "HR = 0.23, 0.31, 0.20, and 0.24 (Figure 4C). Outputs lhr and hr. NO ",
    "BASELINE HAZARD IS ENCODED: the Cox model leaves h0(t) nonparametric and ",
    "the paper does not print it. No PK layer and no ODE; CAV derives from ",
    "the companion PopPK model Li_2023_toripalimab."
  )
  reference <- paste(
    "Li L, Qu J, Song M, Zhao Q, Yang Y, Tan X, Hu Y, Li J, Lin Y, Feng H,",
    "Yao S, Keegan P, Chen M. Flat dose regimen of toripalimab based on",
    "model-informed drug development approach. Front Pharmacol. 2023 Jan",
    "13;13:1069818 (eCollection 2022). doi:10.3389/fphar.2022.1069818.",
    "PMID: 36712659. PMCID: PMC9880172.",
    "Hazard ratios and exposure quartile boundaries from Figure 4B and",
    "Figure 4C (JUPITER-02 PFS exposure-response analysis).",
    sep = " "
  )
  vignette <- "Li_2023_toripalimab"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; baseline hazard and time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "hr (relative hazard of progression or death vs placebo + chemotherapy, unitless; also lhr)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average serum toripalimab concentration (Cave) predicted from the companion PopPK model Li_2023_toripalimab. Supplied as data: this model has no PK layer and maps CAV into exposure quartiles.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Set CAV = 0 for the placebo + chemotherapy reference arm (N = 142).",
        "Among toripalimab-treated patients (N = 92, 23 per quartile), Figure 4",
        "caption and panel B/C define quartile cutoffs at 25.2, 40.5, 49.9,",
        "60.3, and 94.9 ug/mL. Any positive CAV <= 40.5 maps to Q1; (40.5, 49.9]",
        "to Q2; (49.9, 60.3] to Q3; and > 60.3 to Q4."
      ),
      source_name = "Cave.quant"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 234L,
    n_studies = 1L,
    n_events = 98L,
    n_observations = "234 right-censored progression-free-survival records (one per patient; 142 placebo + chemotherapy, 92 toripalimab + chemotherapy split into 4 quartiles of 23)",
    disease_state = "Recurrent or metastatic nasopharyngeal carcinoma (JUPITER-02, NCT03581786)",
    dose_range = "Toripalimab 240 mg IV Q3W or placebo in combination with gemcitabine and cisplatin",
    regions = "Asia (multicenter phase III study JUPITER-02)",
    notes = paste(
      "Subset of JUPITER-02 patients with both PK and PFS data available",
      "(Li 2023 Methods, Dataset; Results, ORR and PFS analysis; Figure 4B-C).",
      "Global log-rank p < 0.0001; 98 progression or death events total.",
      "Other candidate predictors screened by separate KM plots in control",
      "and treatment arms (p < 0.001 required in both) were not retained in",
      "the final Cox model."
    )
  )

  ini({
    # Li 2023 Figure 4C: Cox proportional hazards forest plot for PFS with
    # Cave quartiles vs Placebo + Chemotherapy (N = 142) as reference.
    cov_cav_q1_haz <- log(0.23); label("Log hazard ratio for PFS in CAV quartile 1 (25.2-40.5 ug/mL) vs placebo + chemotherapy (unitless)") # Figure 4C 'Q1 (25.2;40.5) (N=23)': HR = 0.23 (95% CI 0.072-0.72), p = 0.012
    cov_cav_q2_haz <- log(0.31); label("Log hazard ratio for PFS in CAV quartile 2 (40.5-49.9 ug/mL) vs placebo + chemotherapy (unitless)") # Figure 4C 'Q2 (40.5;49.9) (N=23)': HR = 0.31 (95% CI 0.135-0.71), p = 0.006
    cov_cav_q3_haz <- log(0.20); label("Log hazard ratio for PFS in CAV quartile 3 (49.9-60.3 ug/mL) vs placebo + chemotherapy (unitless)") # Figure 4C 'Q3 (49.9;60.3) (N=23)': HR = 0.20 (95% CI 0.081-0.50), p < 0.001
    cov_cav_q4_haz <- log(0.24); label("Log hazard ratio for PFS in CAV quartile 4 (60.3-94.9 ug/mL) vs placebo + chemotherapy (unitless)") # Figure 4C 'Q4 (60.3;94.9) (N=23)': HR = 0.24 (95% CI 0.104-0.55), p < 0.001
  })

  model({
    # Exposure-quartile indicators matching Figure 4B/4C cutoffs (ug/mL).
    # CAV = 0 (placebo + chemotherapy reference) sets all four indicators to 0.
    cav_q1 <- (CAV > 0) * (CAV <= 40.5)
    cav_q2 <- (CAV > 40.5) * (CAV <= 49.9)
    cav_q3 <- (CAV > 49.9) * (CAV <= 60.3)
    cav_q4 <- (CAV > 60.3)

    lhr <- cov_cav_q1_haz * cav_q1 +
      cov_cav_q2_haz * cav_q2 +
      cov_cav_q3_haz * cav_q3 +
      cov_cav_q4_haz * cav_q4
    hr <- exp(lhr)
  })
}
