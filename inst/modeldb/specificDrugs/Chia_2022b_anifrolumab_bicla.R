Chia_2022b_anifrolumab_bicla <- function() {
  description <- paste(
    "Landmark binomial logistic exposure-response model for the probability",
    "of a BILAG-based Composite Lupus Assessment (BICLA) response at Week 52",
    "in all patients who completed treatment in the pooled Phase 3 TULIP-1",
    "and TULIP-2 trials of intravenous anifrolumab in adults with",
    "moderate-to-severe systemic lupus erythematosus (Chia 2022;",
    "NCT02446912, NCT02446899). logit(P) = -0.22 + 0.18 * ln(1 + CAV)",
    "- 0.25 * I(SCORE_SLEDAI >= 10), where CAV is the individual",
    "model-predicted average anifrolumab serum concentration over the",
    "treatment duration (ug/mL; 0 for placebo) and SCORE_SLEDAI is the",
    "baseline SLEDAI-2K score. Reproduces Figure 2A of Chia 2022. No PK",
    "layer and no ODE: supply CAV as a covariate column (reproducible from",
    "the companion population PK model Almquist_2022_anifrolumab). One of",
    "four landmark models in the Chia_2022b_anifrolumab_* family."
  )
  reference <- paste(
    "Chia YL, Zhang J, Tummala R, Rouse T, Furie RA, Morand EF.",
    "Relationship of anifrolumab pharmacokinetics with efficacy and safety",
    "in patients with systemic lupus erythematosus. Rheumatology (Oxford).",
    "2022;61(5):1900-1910. doi:10.1093/rheumatology/keab704. PMID 34528084.",
    "Continuous logistic regression parameter estimates: Supplementary Data S1,",
    "Supplementary Table S4. Companion population PK model for Cave:",
    "Almquist et al. (2022) J Clin Pharmacol 62(9):1106-1120;",
    "see modellib('Almquist_2022_anifrolumab').",
    sep = " "
  )
  vignette <- "Chia_2022b_anifrolumab"
  units <- list(
    time = "n/a (static landmark logistic regression at Week 52; no time dimension)",
    dosing = "n/a (no dose events; anifrolumab exposure enters through the CAV covariate column)",
    concentration = "prob_bicla (probability of BICLA response at Week 52, 0-1); CAV in ug/mL"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual model-predicted average anifrolumab serum concentration over the treatment duration up to Week 52 (Cave); 0 for placebo",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Defined as cumulative AUC up to Week 52 (or end of treatment, last",
        "dose + 28 days, for early discontinuations) divided by treatment",
        "duration (Supplementary Data S1). Enters on the natural-log scale as",
        "log(1 + CAV), with CAV = 0 for placebo patients so log(1 + 0) = 0.",
        "Derived in Chia 2022 from empirical Bayes estimates of the AstraZeneca",
        "anifrolumab population PK model (Kuruvilla 2020 poster, published in",
        "full as Almquist 2022); users can simulate CAV via",
        "modellib('Almquist_2022_anifrolumab'). Pooled TULIP completer cutoffs",
        "(Table 1): 150 mg Q4W median 11.5 ug/mL; 300 mg Q4W quartiles 27.6,",
        "39.2 and 49.8 ug/mL."
      ),
      source_name = "Cave"
    ),
    SCORE_SLEDAI = list(
      description = "Baseline Systemic Lupus Erythematosus Disease Activity Index 2000 (SLEDAI-2K) score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "SLEDAI-2K variant (screening / baseline). Enters only through the",
        "binary stratification indicator SCORE_SLEDAI >= 10 (1 if >= 10, 0 if",
        "< 10), giving an additive shift of -0.25 on the BICLA log-odds",
        "(Supplementary Table S4). In the pooled TULIP dataset (N = 819,",
        "Table S1), mean baseline SLEDAI-2K was 11.4 (SD 3.75) and 70.3% of",
        "patients had SLEDAI-2K >= 10."
      ),
      source_name = "Baseline SLEDAI-2K (>=10)"
    )
  )

  covariatesDataExcluded <- list(
    BGENE21_HIGH = list(
      description = "Baseline type I interferon gene signature (IFNGS) status at screening (high vs low)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (IFNGS-low)",
      notes = "Randomization stratification factor screened by stepAIC in the continuous logistic regression for all patients who completed treatment; not retained in the final model (Supplementary Data S1 and Supplementary Table S4). Evaluated separately via subgroup fit in Chia_2022b_anifrolumab_bicla_ifngshigh."
    ),
    PRED_DOSE = list(
      description = "Baseline oral glucocorticoid dose (prednisone or equivalent, <10 vs >=10 mg/day)",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Randomization stratification factor (<10 vs >=10 mg/day) screened by stepAIC in the continuous logistic regression; not retained in the final model (Supplementary Data S1 and Supplementary Table S4)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 649L,
    n_studies = 2L,
    n_observations = "One binary Week-52 BICLA response outcome per patient who completed treatment (75 on 150 mg, 298 on 300 mg, 276 on placebo = 649 total; Table 1 prints 648 due to a 1-patient addition discrepancy in TULIP-1; Table S4 header prints n=356)",
    age_range = "18-69 years (pooled TULIP dataset N = 819, Table S1)",
    age_median = "41 years (pooled TULIP dataset N = 819, Table S1)",
    sex_female_pct = 92.8,
    race_ethnicity = c(White = 66.3, Black = 13.2, Asian = 10.3, Other = 8.3),
    disease_state = "Moderate-to-severe systemic lupus erythematosus (SLE) despite standard therapy; baseline SLEDAI-2K mean 11.4 (SD 3.75), 70.3% >= 10; 82.4% IFNGS-high in exposure-response set; 82.5% on oral glucocorticoids (51.6% >= 10 mg/day)",
    dose_range = "Placebo, anifrolumab 150 mg (TULIP-1 only), or anifrolumab 300 mg IV every 4 weeks for 48 weeks (52-week assessment)",
    regions = "Multinational (North America, Europe, Latin America, Asia-Pacific, South Africa; TULIP-1 NCT02446912 and TULIP-2 NCT02446899)",
    notes = paste(
      "Baseline demographics are from the pooled TULIP full analysis set",
      "(N = 819, Supplementary Table S1; race percentages sum to 98.1%",
      "because 16 TULIP-2 patients are uncategorized in Table S1). Six",
      "TULIP-1 patients with only one post-dose PK sample were excluded from",
      "the exposure-response analysis set (N = 813, Table S2). This model",
      "was fitted to patients who completed treatment across placebo (n = 276",
      "per Figure 4A caption and Table 1), 150 mg (n = 75, Figure 2A legend",
      "and Table 1) and 300 mg (n = 298, Figure 2A legend and Table 1)."
    )
  )

  ini({
    # Supplementary Table S4: 'BICLA response in all patients who completed treatment'
    logite0 <- -0.22; label("Logit of Week-52 BICLA response probability at zero anifrolumab exposure and baseline SLEDAI-2K below 10 (unitless)") # Table S4 'Intercept, alpha' = -0.22 (SE 0.17, t = -1.30)
    cov_cav_bicla <- 0.18; label("Log-odds of Week-52 BICLA response per unit increase in ln(1 + Cave), with Cave in ug/mL (unitless)") # Table S4 'Log (1+Cave)' = 0.18 (SE 0.05, t = 3.93)
    cov_sledai10_bicla <- -0.25; label("Log-odds shift for baseline SLEDAI-2K of 10 or more versus below 10 (unitless)") # Table S4 'Baseline SLEDAI-2K (>=10)' = -0.25 (SE 0.17, t = -1.43)

    # Bernoulli likelihood in the source; placeholder additive residual allows
    # rxode2 / nlmixr2 observation handling and is not a published quantity.
    addSd_prob_bicla <- fixed(0.001); label("Placeholder additive residual SD on the BICLA response probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    sledai10 <- 0
    if (SCORE_SLEDAI >= 10) sledai10 <- 1

    # Supplementary Data S1 and Table S4: logit(P) = alpha + beta_cav * ln(1 + Cave) + beta_sledai * I(SLEDAI-2K >= 10)
    logit_bicla <- logite0 + cov_cav_bicla * log(1 + CAV) + cov_sledai10_bicla * sledai10
    prob_bicla <- expit(logit_bicla)

    prob_bicla ~ add(addSd_prob_bicla)
  })
}
