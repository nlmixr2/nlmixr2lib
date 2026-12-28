Dittrich_2007_indisulam_carboplatin_thrombocytopenia <- function() {
  description <- paste(
    "Static exposure-response model (modified multiplicative Hill equation)",
    "relating cycle-1 plasma exposure of indisulam (AUC_INDISULAM) and",
    "ultrafilterable carboplatin (AUC_CARBO) to cycle-1 nadir platelet count",
    "relative to baseline in adult solid-tumour patients treated with",
    "combination indisulam and carboplatin (Dittrich 2007, Equation 3 and",
    "Figure 3, n = 14). The source equation predicts the ratio",
    "nadir / baseline = (1 - AUC_ind^g1 / (AUC_ind^g1 + AUC50_ind^g1)) *",
    "(1 - AUC_carb^g2 / (AUC_carb^g2 + AUC50_carb^g2)) with AUC50_ind = 28.5",
    "mg*min/mL, g1 fixed at 1 (P = 0.57 vs 1), AUC50_carb = 7.74 mg*min/mL,",
    "and g2 = 10.9. Mapped to the canonical observation variable",
    "nadir_platelet_pct_change = 100 * (nadir / baseline - 1) (signed percent",
    "change from baseline); nadir_platelet_pct_baseline = 100 * nadir / baseline",
    "is also returned as a derived quantity matching Figure 3. Deterministic",
    "typical-value model with no ODE states and no reported IIV or residual",
    "error. Companion carboplatin PopPK model is packaged as",
    "modellib('Dittrich_2007_carboplatin').",
    sep = " "
  )
  reference <- paste(
    "Dittrich C, Zandvliet AS, Gneist M, Huitema ADR, King AAJ, Wanders J.",
    "A phase I and pharmacokinetic study of indisulam in combination with carboplatin.",
    "Br J Cancer. 2007;96(4):559-566. doi:10.1038/sj.bjc.6603606.",
    sep = " "
  )
  vignette <- "Dittrich_2007_indisulam_carboplatin"
  units <- list(
    time = "not applicable (static cycle-1 exposure-response model; no time dimension)",
    dosing = "not applicable (no dosing events; exposures enter via AUC_INDISULAM and AUC_CARBO)",
    concentration = "nadir_platelet_pct_change (% change from baseline platelet count, -100 to 0; nadir_platelet_pct_baseline is % of baseline, 0 to 100)"
  )

  covariateData <- list(
    AUC_INDISULAM = list(
      description = "Per-subject cycle-1 area under the indisulam plasma concentration-time curve",
      units = "mg*min/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per-subject exposure driver in Dittrich 2007 Equation 3 and",
        "Figure 3A. Observed median AUCs in the trial were 47, 94, and 116",
        "mg*min/mL for indisulam doses of 350, 500, and 600 mg/m^2, with an",
        "overall range of 25-198 mg*min/mL (Results, 'Population pharmacokinetic",
        "analysis'). Derived in the source paper from the previously published",
        "Zandvliet 2006 multi-compartment indisulam population PK model. Set to",
        "0 for carboplatin-only reference."
      ),
      source_name = "AUCind"
    ),
    AUC_CARBO = list(
      description = "Per-subject cycle-1 area under the ultrafilterable carboplatin plasma concentration-time curve",
      units = "mg*min/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per-subject exposure driver in Dittrich 2007 Equation 3 and",
        "Figure 3B. Observed median AUCs in the trial were 6.1 mg*min/mL for",
        "target AUC 5 mg*min/mL and 6.7 mg*min/mL for target AUC 6 mg*min/mL,",
        "with an overall range of 5-10 mg*min/mL (Results, 'Population",
        "pharmacokinetic analysis'). Can be computed from the companion",
        "carboplatin PopPK model modellib('Dittrich_2007_carboplatin') as",
        "Dose (mg) / (CL (L/h) * 1000 / 60). Set to 0 for indisulam-only",
        "reference."
      ),
      source_name = "AUCcarb"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 14L,
    n_studies = 1L,
    age_range = "19-81 years (overall eligible cohort n = 16; Table 2)",
    age_median = "63 years (overall eligible cohort n = 16; Table 2)",
    height_range = "153-185 cm (overall eligible cohort n = 16; Table 2)",
    sex_female_pct = 68.75,
    race_ethnicity = c(Caucasian = 100),
    disease_state = "Adults with refractory solid tumours enrolled in a phase I study of indisulam in combination with carboplatin",
    dose_range = "Indisulam 350, 500, or 600 mg/m^2 (1 h IV on day 1; cycle-1 AUC 25-198 mg*min/mL) plus carboplatin target AUC 5 or 6 mg*min/mL (30 min IV on day 2; observed cycle-1 AUC 5-10 mg*min/mL)",
    regions = "Austria (Kaiser Franz Josef-Spital, Vienna) and The Netherlands (Netherlands Cancer Institute / Slotervaart Hospital, Amsterdam)",
    notes = paste(
      "Of 16 PK-evaluable patients, 14 were evaluable for the cycle-1",
      "thrombocytopenia PK-PD analysis (Dittrich 2007 Results, 'Pharmacokinetic-",
      "pharmacodynamic analysis'; 2 patients died of progressive disease during",
      "cycle 1). Observed cycle-1 nadir platelet counts ranged from 4 x 10^9 to",
      "154 x 10^9 /L, corresponding to 1.2-45% of baseline platelet count",
      "(i.e., -98.8% to -55% change from baseline)."
    )
  )

  ini({
    # Exposure-response parameters (Dittrich 2007 Results, 'Pharmacokinetic-
    # pharmacodynamic analysis', p. 562, and Equation 3).
    lauc50_indisulam   <- log(28.5); label("Indisulam cycle-1 AUC producing a 50% decrease in platelet count (mg*min/mL)")               # Dittrich 2007 Results p. 562, Eq. 3: AUC50ind = 28.5 mg*min/mL (RSE 21%)
    lauc50_carboplatin <- log(7.74); label("Carboplatin ultrafiltrate cycle-1 AUC producing a 50% decrease in platelet count (mg*min/mL)") # Dittrich 2007 Results p. 562, Eq. 3: AUC50carb = 7.74 mg*min/mL (RSE 13%)

    # Hill exponents: gamma1 (indisulam) was not significantly different from 1
    # (P = 0.57) and was set to 1; gamma2 (carboplatin) was estimated at 10.9.
    hill_indisulam   <- fixed(1); label("Hill coefficient for indisulam thrombocytopenia effect (unitless)")     # Dittrich 2007 Results p. 562, Eq. 3: gamma1 not significantly different from 1 (P = 0.57)
    hill_carboplatin <- 10.9;     label("Hill coefficient for carboplatin thrombocytopenia effect (unitless)")   # Dittrich 2007 Results p. 562, Eq. 3: gamma2 = 10.9 (RSE 70%)

    # Residual variability was not reported by Dittrich 2007; encoded as
    # fixed(0) so the packaged model serves as a deterministic typical-value
    # predictor without inventing an unreported variance.
    addSd <- fixed(0); label("Additive residual SD on nadir platelet percent change; not reported by the source (%)") # Dittrich 2007: residual variability not reported; see vignette Assumptions and deviations
  })

  model({
    auc50_indisulam   <- exp(lauc50_indisulam)
    auc50_carboplatin <- exp(lauc50_carboplatin)

    # Dittrich 2007 Equation 3 (modified multiplicative Hill equation):
    #   nadir / baseline = (1 - AUCind^g1 / (AUCind^g1 + AUC50ind^g1)) *
    #                      (1 - AUCcarb^g2 / (AUCcarb^g2 + AUC50carb^g2))
    ind_term  <- 1 - (AUC_INDISULAM^hill_indisulam) /
      (AUC_INDISULAM^hill_indisulam + auc50_indisulam^hill_indisulam)
    carb_term <- 1 - (AUC_CARBO^hill_carboplatin) /
      (AUC_CARBO^hill_carboplatin + auc50_carboplatin^hill_carboplatin)

    # Relative nadir platelet count (fraction of baseline, 0-1) and percent of
    # baseline (0-100%, matching Dittrich 2007 Figure 3A-C).
    nadir_platelet_ratio        <- ind_term * carb_term
    nadir_platelet_pct_baseline <- 100 * nadir_platelet_ratio

    # Canonical output: signed percent change from baseline platelet count
    # (100 * (nadir - baseline) / baseline, -100 to 0%).
    nadir_platelet_pct_change <- 100 * (nadir_platelet_ratio - 1)
    nadir_platelet_pct_change ~ add(addSd)
  })
}
