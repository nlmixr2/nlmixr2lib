Barry_2026_vancomycin_aki <- function() {
  description <- paste(
    "Mixed-effects logistic exposure-response model for vancomycin-associated",
    "acute kidney injury (RIFLE 'Risk': serum creatinine >= 1.5 x baseline or",
    "a GFR decrease > 25%) in 52 adolescents and adults with cystic fibrosis",
    "(Barry 2026, 103 dosing occasions). The probability of the event at each",
    "24-h evaluation time point is expit(-11.9 + 0.282 * log2(AUCcum) +",
    "3.89 * I(OCC >= 2) + eta_ID + eta_OCC:ID), where AUCcum is the",
    "occasion-specific cumulative vancomycin serum AUC (mg*h/L) from the",
    "companion population PK model Barry_2026_vancomycin, and the random",
    "intercepts for patient (variance 22.7) and occasion within patient",
    "(variance 6.27) are on the logit scale. Odds ratio 1.326 per doubling",
    "of AUCcum; odds about 48 times higher on a second or later occasion."
  )
  reference <- paste(
    "Barry J, Nunes LG, Sainte-Agathe C, Wallace R, Dunitz J, Hirsch EB,",
    "Shockley S, Illamola SM. Population Pharmacokinetic and",
    "Exposure-Response Analysis of Vancomycin Nephrotoxicity in Cystic",
    "Fibrosis Patients. Pediatr Pulmonol. 2026;61(8):e71748.",
    "doi:10.1002/ppul.71748"
  )
  vignette <- "Barry_2026_vancomycin"
  units <- list(
    time = "n/a (evaluated at 24-h time points during each vancomycin dosing occasion; time enters only through the cumulative AUC)",
    dosing = "n/a (no dose events; exposure enters through the AUC_VANCOMYCIN_CUM column)",
    concentration = "prob_aki (probability of RIFLE 'Risk' acute kidney injury at an evaluation time point, 0-1; also logit_aki)"
  )

  covariateData <- list(
    AUC_VANCOMYCIN_CUM = list(
      description = paste(
        "Occasion-specific cumulative vancomycin serum AUC from the start of",
        "the current dosing occasion to the evaluation time point."
      ),
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source name AUCcum. Methods 'Exposure-Response Modeling':",
        "'Occasion-specific AUCcum was calculated for the same 24-h time",
        "points as for nephrotoxicity evaluation in NONMEM', from the",
        "individual (empirical-Bayes) parameters of the population PK model",
        "(control stream $DES 'DADT(2) = A(1)/V'). Enters as log2(AUCcum),",
        "so it must be strictly positive. Figure 3 (left) shows log2(AUCcum)",
        "of about 5 to 16 over all evaluation time points (medians about",
        "12.6 for non-nephrotoxic and 13.4 for nephrotoxic occasions), i.e.",
        "about 30 to 65,000 mg*h/L. Generate it with auc_central of",
        "Barry_2026_vancomycin, reset at the start of each occasion."
      ),
      source_name = "AUCcum"
    ),
    OCC = list(
      description = "Dosing-occasion index (1, 2, ...); a new occasion starts after more than 14 days without vancomycin.",
      units = "(categorical)",
      type = "categorical",
      reference_category = "1 (first vancomycin dosing occasion)",
      notes = paste(
        "Used twice: as the dichotomous fixed effect I(OCC >= 2) (Table 4",
        "row 'OCC >= 2'; Methods: one occasion vs >= 2 occasions was the",
        "retained grouping), and as the grouping factor of the",
        "occasion-within-patient random intercept ('etaiov_logit_ref ~ ...",
        "| OCC'). rxode2 draws an occasion effect per subject and occasion",
        "only when at least one subject in the event table has two or more",
        "OCC levels."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    CRCL_BASE = list(
      description = "Baseline renal function (baseline eGFR, CKD-EPI). Screened; not retained.",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Methods 'Exposure-Response Modeling' lists baseline GFR among the covariates tested at the 90% level; Discussion: no renal function marker was retained."
    ),
    WT = list(
      description = "Body weight. Screened; not retained.",
      units = "kg",
      type = "continuous",
      notes = "Table 1: median 65 kg, range 39-102."
    ),
    HT = list(
      description = "Height. Screened; not retained.",
      units = "cm",
      type = "continuous",
      notes = "Table 1: median 167.1 cm, range 147.3-189.2."
    ),
    MIC = list(
      description = "Vancomycin MIC of the Staphylococcus isolate. Screened; not retained.",
      units = "mg/L",
      type = "continuous",
      notes = "Table 1: median 1 mg/L, range 0.5-2."
    ),
    CONMED_NEPHROTOXIC = list(
      description = "Concomitant nephrotoxic medication within 3 days of a vancomycin concentration (Naughton definition). Screened; not retained.",
      units = "(binary)",
      type = "binary",
      notes = "Results 'Study Data': 67.3% of individuals (48.6% of occasions) received at least one nephrotoxic medication."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 52L,
    n_studies = 1L,
    n_occasions = 103L,
    n_events = "16 individuals (31%) in 19 occasions (18.4%) met the RIFLE 'Risk' criterion at least once; 9 occasions met 'Injury' and 2 'Failure'",
    age_range = "15.8-73.8 years (median 32.5)",
    weight_range = "39-102 kg (median 65)",
    sex_female_pct = 48,
    race_ethnicity = c(White = 90, AmericanIndianAlaskaNative = 2, Black = 2, Asian = 2, Missing = 4),
    disease_state = "Cystic fibrosis with an acute pulmonary exacerbation and MRSA-positive culture; intravenous vancomycin.",
    dose_range = "Daily dose mean 2000 mg (range 500-6000 mg); trough-guided dosing.",
    regions = "United States (Minnesota Cystic Fibrosis Center), 2011-2020",
    notes = paste(
      "Serum creatinine standardised to 24-h evaluation time points with",
      "linear interpolation where missing; eGFR by CKD-EPI. Mixed-effects",
      "logistic regression with random intercepts for patient and occasion",
      "within patient (Table 4); Hosmer-Lemeshow p = 0.19. AUC24, AUCnorm",
      "and cumulative dose were tested in parallel models and not retained",
      "(Supplement 3)."
    )
  )

  ini({
    # Barry 2026 Table 4, 'Summary of the exposure-response model cumulative
    # AUC (AUCcum)'. Results confirm the slope through its odds ratio: 'the
    # odds ... increased by 32.6% (95% CI: 11.0%-58.4%) for each doubling of
    # AUCcum' = exp(0.282) - 1 (exp(0.104), exp(0.460) for the CI); and 'about
    # 48 times higher (95% CI: 3-816 times)' = exp(3.89) for OCC >= 2.
    logit_ref <- -11.9; label("Logit of the AKI probability at log2(AUCcum) = 0 (1 mg*h/L) on the first occasion (unitless)") # Table 4: Intercept -11.9 (95% CI -15.6, -8.2), SE 1.89
    cov_auc_logit <- 0.282; label("Log-odds of AKI per doubling of cumulative vancomycin AUC (unitless)") # Table 4: Log2(AUCcum) 0.282 (95% CI 0.104, 0.460), SE 0.091
    cov_occ_logit <- 3.89; label("Log-odds of AKI on a second or later dosing occasion vs the first (unitless)") # Table 4: OCC >= 2 3.89 (95% CI 1.07, 6.71), SE 1.44

    # Random intercepts on the logit scale (normal, not log-normal); Table 4
    # prints variances.
    etalogit_ref ~ 22.7 # Table 4: Random effects ID, variance 22.7 (SD 4.8)
    etaiov_logit_ref ~ 6.27 | OCC # Table 4: Random effects OCC:ID, variance 6.27 (SD 2.5)

    addSd_prob_aki <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    occ_ge2 <- 0
    if (OCC >= 2) occ_ge2 <- 1

    logit_aki <- logit_ref + etalogit_ref + etaiov_logit_ref +
      cov_auc_logit * log2(AUC_VANCOMYCIN_CUM) +
      cov_occ_logit * occ_ge2

    prob_aki <- expit(logit_aki)

    prob_aki ~ add(addSd_prob_aki)
  })
}
