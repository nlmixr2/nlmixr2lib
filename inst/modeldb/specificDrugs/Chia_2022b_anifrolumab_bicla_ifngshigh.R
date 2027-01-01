Chia_2022b_anifrolumab_bicla_ifngshigh <- function() {
  description <- paste(
    "Landmark binomial logistic exposure-response model for the probability",
    "of a BILAG-based Composite Lupus Assessment (BICLA) response at Week 52",
    "in type I interferon gene signature (IFNGS)-high patients who completed",
    "treatment in the pooled Phase 3 TULIP-1 and TULIP-2 trials of",
    "intravenous anifrolumab in adults with moderate-to-severe systemic",
    "lupus erythematosus (Chia 2022; NCT02446912, NCT02446899).",
    "logit(P) = -0.47 + 0.22 * ln(1 + CAV), where CAV is the individual",
    "model-predicted average anifrolumab serum concentration over the",
    "treatment duration (ug/mL; 0 for placebo). Baseline SLEDAI-2K was not",
    "retained by stepAIC in this subpopulation. Reproduces Figure 2B of",
    "Chia 2022. No PK layer and no ODE: supply CAV as a covariate column",
    "(reproducible from the companion population PK model",
    "Almquist_2022_anifrolumab). One of four landmark models in the",
    "Chia_2022b_anifrolumab_* family."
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
    concentration = "prob_bicla (probability of BICLA response at Week 52 in IFNGS-high patients, 0-1); CAV in ug/mL"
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
        "modellib('Almquist_2022_anifrolumab') with BGENE21_HIGH = 1. Pooled",
        "TULIP IFNGS-high 300 mg completer tertiles (Figure 1): G1 <31.2,",
        "G2 >=31.2 to <43.8, G3 >=43.8 ug/mL."
      ),
      source_name = "Cave"
    )
  )

  covariatesDataExcluded <- list(
    SCORE_SLEDAI = list(
      description = "Baseline SLEDAI-2K score (<10 vs >=10)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened by stepAIC in the IFNGS-high BICLA continuous logistic regression; not retained in the final model (Supplementary Table S4 and Figure 2B)."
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
    n_subjects = 532L,
    n_studies = 2L,
    n_observations = "One binary Week-52 BICLA response outcome per IFNGS-high patient who completed treatment (62 on 150 mg, 243 on 300 mg = 305 active anifrolumab completers as printed in Table S4 header 'n=305', plus 227 IFNGS-high placebo completers included with Cave = 0 per Figure 2B caption = 532 total)",
    age_range = "18-69 years (pooled TULIP dataset N = 819, Table S1)",
    age_median = "41 years (pooled TULIP dataset N = 819, Table S1)",
    sex_female_pct = 92.8,
    race_ethnicity = c(White = 66.3, Black = 13.2, Asian = 10.3, Other = 8.3),
    disease_state = "Type I interferon gene signature (IFNGS)-high moderate-to-severe systemic lupus erythematosus (SLE) despite standard therapy (82.4% of exposure-response set, 670/813, Table S2)",
    dose_range = "Placebo, anifrolumab 150 mg (TULIP-1 only), or anifrolumab 300 mg IV every 4 weeks for 48 weeks (52-week assessment)",
    regions = "Multinational (North America, Europe, Latin America, Asia-Pacific, South Africa; TULIP-1 NCT02446912 and TULIP-2 NCT02446899)",
    notes = paste(
      "Subgroup of IFNGS-high patients (validated four-gene qPCR screening",
      "assay) who completed treatment in pooled TULIP-1 and TULIP-2: 62 on",
      "150 mg and 243 on 300 mg (n = 305 active patients shown in Figure 2B",
      "and Table S4 header) plus 227 IFNGS-high placebo completers included",
      "in the regression with Cave = 0 (Figure 2B caption; 532 total).",
      "Baseline demographic summary is from the pooled TULIP full analysis",
      "set (N = 819, Supplementary Table S1; separate IFNGS-high demographics",
      "are not tabulated)."
    )
  )

  ini({
    # Supplementary Table S4: 'BICLA response in IFNGS-high patients who completed treatment (n=305)'
    logite0 <- -0.47; label("Logit of Week-52 BICLA response probability at zero anifrolumab exposure in IFNGS-high patients (unitless)") # Table S4 'Intercept, alpha' = -0.47 (SE 0.13, t = -3.49)
    cov_cav_bicla <- 0.22; label("Log-odds of Week-52 BICLA response per unit increase in ln(1 + Cave), with Cave in ug/mL (unitless)") # Table S4 'Log (1+Cave)' = 0.22 (SE 0.05, t = 4.31)

    # Bernoulli likelihood in the source; placeholder additive residual allows
    # rxode2 / nlmixr2 observation handling and is not a published quantity.
    addSd_prob_bicla <- fixed(0.001); label("Placeholder additive residual SD on the BICLA response probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Supplementary Data S1 and Table S4: logit(P) = alpha + beta_cav * ln(1 + Cave)
    logit_bicla <- logite0 + cov_cav_bicla * log(1 + CAV)
    prob_bicla <- expit(logit_bicla)

    prob_bicla ~ add(addSd_prob_bicla)
  })
}
