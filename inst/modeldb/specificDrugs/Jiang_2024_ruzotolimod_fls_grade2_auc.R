Jiang_2024_ruzotolimod_fls_grade2_auc <- function() {
  description <- paste0(
    "Binomial logistic-regression exposure-safety model for the probability ",
    "of study-drug-related moderate-or-severe (grade >= 2) flu-like ",
    "symptoms (FLS) as a function of individual RO7011785 (active ",
    "metabolite of ruzotolimod) plasma AUCinf (AUC_RO7011785, ng*h/mL) in ",
    "healthy volunteers and nucleos(t)ide-analogue (NUC)-suppressed chronic ",
    "hepatitis B (CHB) patients treated with multiple oral every-other-day ",
    "(QOD) doses of the TLR7 agonist ruzotolimod (Jiang 2024, Figure 5b; ",
    "n = 72 pooled from Phase I studies NP39305 and YP39553, 8 with ",
    "moderate or severe FLS). The probability is expit(-5.251 + 0.001186 * ",
    "AUC_RO7011785), with exposure entering linearly and uncentred. ",
    "Coefficients are not printed in the paper and were digitised by the ",
    "maintainers from the fitted curve of Figure 5b (cross-checked against ",
    "a GLM refit to the plotted rug ticks). There is no PK layer and no ",
    "ODE: individual RO7011785 AUCinf is supplied as data (in the source, ",
    "empirical Bayes estimates from a simultaneous parent/metabolite popPK ",
    "model whose parameters were not published). No between-subject random ",
    "effect and no residual error are estimated (Bernoulli likelihood). ",
    "One of eight univariate logistic models in the ",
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
    time = "n/a (static landmark exposure-safety model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_RO7011785 covariate column)",
    concentration = "prob_flu_like_symptoms_grade2 (probability of moderate-or-severe flu-like symptoms, 0-1)"
  )

  covariateData <- list(
    AUC_RO7011785 = list(
      description = "Individual single-dose AUCinf of RO7011785, the main active metabolite of the double prodrug ruzotolimod (RG7854)",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Empirical Bayes estimates (EBEs) from the source simultaneous",
        "two-compartment parent/metabolite popPK model with transit",
        "absorption (parameters not published; Data S1 gives only the",
        "schematic). Enters linearly and uncentred. Observed EBEs in",
        "Figure 5b span roughly 700 to 5500 ng*h/mL; simulated dose-level",
        "medians in Figure 5 are roughly 1648, 2067, and 2475 ng*h/mL at",
        "100, 125, and 150 mg QOD (monkey LOAEL 2625 ng*h/mL)."
      ),
      source_name = "Est AUC (hr*ng/mL)"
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
    # Figure 5b fitted logistic curve, digitised by the maintainers
    # (coefficients not printed in Jiang 2024):
    # logit(p) = logit_ref + cov_auc_logit * AUC_RO7011785.
    # Residual SD against the digitised curve = 0.0011 on the probability
    # scale; cross-checked against a binomial GLM refit to the plotted rug
    # ticks (b0 = -5.274, b1 = 0.001208, 8 events resolved).
    logit_ref <- -5.251; label("Logit of the probability of moderate-or-severe flu-like symptoms at zero RO7011785 AUCinf (unitless)") # figure-derived: Jiang 2024 Figure 5b fitted curve, digitised; intercept not printed
    cov_auc_logit <- 0.001186; label("Log-odds of moderate-or-severe flu-like symptoms per 1 ng*h/mL increase in RO7011785 AUCinf (1/(ng*h/mL))") # figure-derived: Jiang 2024 Figure 5b fitted curve, digitised; slope not printed

    # Bernoulli likelihood in the source (R GLM, binomial family); no
    # variance components. Placeholder additive residual SD exists only so
    # rxode2 has an observation declaration.
    addSd_prob_flu_like_symptoms_grade2 <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_fls_grade2 <- logit_ref + cov_auc_logit * AUC_RO7011785
    prob_flu_like_symptoms_grade2 <- expit(logit_fls_grade2)

    prob_flu_like_symptoms_grade2 ~ add(addSd_prob_flu_like_symptoms_grade2)
  })
}
