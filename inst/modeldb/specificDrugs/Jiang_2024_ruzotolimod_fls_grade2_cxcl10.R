Jiang_2024_ruzotolimod_fls_grade2_cxcl10 <- function() {
  description <- paste0(
    "Binomial logistic-regression biomarker-safety model for the probability ",
    "of study-drug-related moderate-or-severe (grade >= 2) flu-like ",
    "symptoms (FLS) as a function of individual maximum fold change from ",
    "baseline in serum CXCL10 / IP-10 (CXCL10_FOLD_CHANGE_MAX, ratio) in ",
    "healthy volunteers and nucleos(t)ide-analogue (NUC)-suppressed chronic ",
    "hepatitis B (CHB) patients treated with multiple oral every-other-day ",
    "(QOD) doses of the TLR7 agonist ruzotolimod (Jiang 2024, Figure 4d; ",
    "n = 72 pooled from Phase I studies NP39305 and YP39553, 8 with ",
    "moderate or severe FLS). The probability is expit(-4.122 + 0.1182 * ",
    "CXCL10_FOLD_CHANGE_MAX), linear in the fold change (Figure 4d displays ",
    "the x-axis on a log2 scale, but the fitted GLM predictor is linear ",
    "fold change). Coefficients are not printed in the paper and were ",
    "digitised by the maintainers from the fitted curve of Figure 4d. ",
    "There is no PK layer and no ODE. No between-subject random effect and ",
    "no residual error are estimated (Bernoulli likelihood). One of eight ",
    "univariate logistic models in the Jiang_2024_ruzotolimod_fls_* family."
  )
  reference <- paste(
    "Jiang Q, Zhang Y, Duan D, Retout S, Upmanyu R, Glavini K, Triyatni M,",
    "Zhu Y, Grippo JF, Jin Y. Using exploratory pharmacokinetic and",
    "pharmacodynamic analyses to predict the probability of flu-like",
    "symptoms in healthy volunteers and patients with chronic hepatitis B",
    "treated with the toll-like receptor 7 agonist ruzotolimod.",
    "Clin Transl Sci. 2024;17(8):e13896. doi:10.1111/cts.13896.",
    sep = " "
  )
  vignette <- "Jiang_2024_ruzotolimod_exposure_response"
  units <- list(
    time = "n/a (static landmark biomarker-safety model; no time dimension)",
    dosing = "n/a (no dose events; predictor enters as the CXCL10_FOLD_CHANGE_MAX covariate column)",
    concentration = "prob_flu_like_symptoms_grade2 (probability of moderate-or-severe flu-like symptoms, 0-1)"
  )

  covariateData <- list(
    CXCL10_FOLD_CHANGE_MAX = list(
      description = "Individual maximum observed fold change from baseline in serum CXCL10 (IP-10) over the treatment period",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Measured by Luminex X-MAP Cytokine/Chemokine Magnetic Beads",
        "(Millipore). Enters linearly and uncentred (Figure 4d uses a log2",
        "x-axis for display only). Geometric mean (SD) 27.12 (1.78) in",
        "participants with any FLS vs 3.00 (2.14) without (Table 2);",
        "observed values in Figure 4d span roughly 0.8 to 90 fold."
      ),
      source_name = "CXCL10 (IP-10) (Fold Change from Baseline)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 72L,
    n_studies = 2L,
    age_range = "18-65 years (NP39305); 18-60 years (YP39553)",
    bmi_range = "18-32 kg/m2 (NP39305); 19-28 kg/m2 (YP39553)",
    disease_state = "healthy volunteers (n = 48 in MAD cohorts) and NUC-suppressed chronic hepatitis B patients (n = 24)",
    dose_range = "ruzotolimod 100-170 mg orally QOD for 2 weeks (HVs) or 150-170 mg QOD for 6 weeks (NUC-suppressed CHB patients)",
    regions = "Global (18 sites in 8 countries: EU, Hong Kong, New Zealand; NP39305, NCT02956850) and Hong Kong SAR, China (YP39553, NCT03530917)",
    n_events = 8L,
    notes = paste(
      "Exploratory FLS-prediction population (Jiang 2024 Methods 'Analysis",
      "population', Table 1, Results): 48 HVs in MAD (100-170 mg QOD) and",
      "24 NUC-suppressed CHB patients (150-170 mg QOD). Results text and",
      "Figures 3, 4d-f, and 5b show n = 8 participants with moderate or",
      "severe FLS (Table 1 enumerates 6 moderate and 1 severe across cohorts)."
    )
  )

  ini({
    # Figure 4d fitted logistic curve, digitised by the maintainers
    # (coefficients not printed in Jiang 2024):
    # logit(p) = logit_ref + cov_cxcl10_logit * CXCL10_FOLD_CHANGE_MAX.
    # Linear-x residual SD = 0.0020 on the probability scale (vs 0.0203 for
    # log-x); midpoint near 34.9-fold change from baseline.
    logit_ref <- -4.122; label("Logit of the probability of moderate-or-severe flu-like symptoms at zero CXCL10 fold change (unitless)") # figure-derived: Jiang 2024 Figure 4d fitted curve, digitised; intercept not printed
    cov_cxcl10_logit <- 0.1182; label("Log-odds of moderate-or-severe flu-like symptoms per 1-unit increase in CXCL10 maximum fold change from baseline (unitless)") # figure-derived: Jiang 2024 Figure 4d fitted curve, digitised; slope not printed

    # Bernoulli likelihood in the source (R GLM, binomial family); no
    # variance components. Placeholder additive residual SD exists only so
    # rxode2 has an observation declaration.
    addSd_prob_flu_like_symptoms_grade2 <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_fls_grade2 <- logit_ref + cov_cxcl10_logit * CXCL10_FOLD_CHANGE_MAX
    prob_flu_like_symptoms_grade2 <- expit(logit_fls_grade2)

    prob_flu_like_symptoms_grade2 ~ add(addSd_prob_flu_like_symptoms_grade2)
  })
}
