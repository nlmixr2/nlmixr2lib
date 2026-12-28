Jiang_2024_ruzotolimod_fls_grade2_ifna <- function() {
  description <- paste0(
    "Binomial logistic-regression biomarker-safety model for the probability ",
    "of study-drug-related moderate-or-severe (grade >= 2) flu-like ",
    "symptoms (FLS) as a function of individual maximum observed serum ",
    "interferon-alpha concentration (IFNA_MAX, pg/mL; numerically identical ",
    "to ng/L) in healthy volunteers and nucleos(t)ide-analogue ",
    "(NUC)-suppressed chronic hepatitis B (CHB) patients treated with ",
    "multiple oral every-other-day (QOD) doses of the TLR7 agonist ",
    "ruzotolimod (Jiang 2024, Figure 4e; n = 72 pooled from Phase I studies ",
    "NP39305 and YP39553, 8 with moderate or severe FLS). The probability ",
    "is expit(-2.306 + 0.007029 * IFNA_MAX), linear in concentration ",
    "(Figure 4e displays the x-axis on a log10 scale, but the fitted GLM ",
    "predictor is linear IFN-alpha). Coefficients are not printed in the ",
    "paper and were digitised by the maintainers from the fitted curve of ",
    "Figure 4e. There is no PK layer and no ODE. No between-subject random ",
    "effect and no residual error are estimated (Bernoulli likelihood). One ",
    "of eight univariate logistic models in the ",
    "Jiang_2024_ruzotolimod_fls_* family."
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
    dosing = "n/a (no dose events; predictor enters as the IFNA_MAX covariate column)",
    concentration = "prob_flu_like_symptoms_grade2 (probability of moderate-or-severe flu-like symptoms, 0-1)"
  )

  covariateData <- list(
    IFNA_MAX = list(
      description = "Individual maximum observed serum interferon-alpha (IFN-alpha) concentration over the treatment period",
      units = "pg/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Measured by Simoa IFN-alpha Advantage Kit (Quanterix). Figure 4e",
        "labels the x-axis 'INFA (ng/L)' (author typo for IFN-alpha); Table 2",
        "reports pg/mL (1 pg/mL = 1 ng/L identically). Enters linearly and",
        "uncentred (Figure 4e uses a log10 x-axis for display only).",
        "Geometric mean (SD) 42.08 (4.69) pg/mL in participants with any FLS",
        "vs 1.03 (7.26) pg/mL without (Table 2); observed values in",
        "Figure 4e span roughly 0.03 to 511 pg/mL."
      ),
      source_name = "INFA (ng/L)"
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
    # Figure 4e fitted logistic curve, digitised by the maintainers
    # (coefficients not printed in Jiang 2024):
    # logit(p) = logit_ref + cov_ifna_logit * IFNA_MAX.
    # Linear-x residual SD = 0.0019 on the probability scale (vs 0.0604 for
    # log-x); left asymptote expit(-2.306) = 0.091, midpoint near 328 pg/mL.
    logit_ref <- -2.306; label("Logit of the probability of moderate-or-severe flu-like symptoms at zero maximum IFN-alpha (unitless)") # figure-derived: Jiang 2024 Figure 4e fitted curve, digitised; intercept not printed
    cov_ifna_logit <- 0.007029; label("Log-odds of moderate-or-severe flu-like symptoms per 1 pg/mL increase in maximum IFN-alpha (1/(pg/mL))") # figure-derived: Jiang 2024 Figure 4e fitted curve, digitised; slope not printed

    # Bernoulli likelihood in the source (R GLM, binomial family); no
    # variance components. Placeholder additive residual SD exists only so
    # rxode2 has an observation declaration.
    addSd_prob_flu_like_symptoms_grade2 <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_fls_grade2 <- logit_ref + cov_ifna_logit * IFNA_MAX
    prob_flu_like_symptoms_grade2 <- expit(logit_fls_grade2)

    prob_flu_like_symptoms_grade2 ~ add(addSd_prob_flu_like_symptoms_grade2)
  })
}
