Badawi_2024_venetoclax_vgpr <- function() {
  description <- paste(
    "Binomial logistic-regression exposure-EFFICACY model for the",
    "probability of a best response of very good partial response or",
    "better in patients with t(11;14)-positive relapsed/refractory",
    "multiple myeloma treated with carfilzomib 70 mg/m2 and dexamethasone",
    "with (VenKd) or without (Kd control) venetoclax 400 or 800 mg once",
    "daily (phase 2 study NCT02899052; n = 57, 40 responders: 8 of 18 Kd,",
    "32 of 39 VenKd). The logit is linear in log(1 + venetoclax",
    "steady-state AUC), uncentred, with the Kd control arm entering at",
    "zero exposure (Table S2, slope p = 0.0121). A logarithmic model was",
    "selected by AIC (Results). Without the Kd control arm the",
    "relationship was not significant (Results; coefficients not",
    "printed). No covariate was retained. There is no PK layer and no",
    "ODE: the exposure is supplied as a data column, derived in the",
    "source from the companion population PK model packaged as",
    "Badawi_2024_venetoclax. No random effects and no residual error",
    "(Bernoulli likelihood).",
    sep = " "
  )
  reference <- paste(
    "Badawi MA, Engelhardt B, Dobkowska E, Deng R, Kaufman JL, Menon R,",
    "Salem AH. Exposure-response relationships of venetoclax in combination",
    "with carfilzomib and dexamethasone in relapsed/refractory t(11;14)",
    "multiple myeloma patients. Invest New Drugs. 2024;42(6):635-643.",
    "doi:10.1007/s10637-024-01471-x. Logistic-regression coefficients from Supplementary Table S2.",
    sep = " "
  )
  vignette <- "Badawi_2024_venetoclax"
  units <- list(
    time = "n/a (static landmark exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_VENETOCLAX_SS covariate column)",
    concentration = "prob_vgpr (probability of a very good partial response or better, 0-1; also logit_vgpr)"
  )

  covariateData <- list(
    AUC_VENETOCLAX_SS = list(
      description = "Individual venetoclax steady-state AUC over one day at the cohort (nominal) dose, from the empirical Bayes post hoc parameters of the companion population PK model; 0 for patients in the Kd control arm.",
      units = "ug*day/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplied as data: this model has no PK layer. Badawi 2024 derived",
        "AUCss from the companion population PK model (packaged as",
        "Badawi_2024_venetoclax) and the patient's designated cohort dose",
        "(Methods, Population pharmacokinetics). Patients in the Kd control",
        "arm (no venetoclax) enter with AUC_VENETOCLAX_SS = 0. Enters the",
        "logit as log(1 + AUC_VENETOCLAX_SS) with AUC in ug*day/mL. VenKd exposure quartile bounds were 0.782, 1.2, 1.53,",
        "2.23 and 4.07 ug*day/mL; the median AUCss was 1.19 at 400 mg and",
        "2.00 at 800 mg (Figures 2 and 4). Figures 2-4 and Table S3 label",
        "the axis 'ug*h/mL', but the values are in mg*day/L (= ug*day/mL),",
        "as Figures S1 and S2 print and as CL/F = 467 L/day confirms."
      ),
      source_name = "AUCss"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 57L,
    n_studies = 1L,
    n_observations = "57 binary records, one per patient (40 responders: 8 of 18 Kd, 32 of 39 VenKd)",
    age_range = "45-84 years (mean 68, median 71)",
    weight_range = "not reported",
    sex_female_pct = 47,
    race_ethnicity = c(White = 86, Black = 14),
    disease_state = paste(
      "t(11;14)-positive relapsed/refractory multiple myeloma. Prior",
      "therapies 1 / 2-3 / >= 4: 37 / 47 / 16%. ISS stage 1 / 2 / 3 /",
      "missing: 35 / 32 / 26 / 7%. Immunomodulatory-drug resistant 77%;",
      "proteasome-inhibitor resistant 60%."
    ),
    dose_range = paste(
      "39 patients on venetoclax 400 or 800 mg orally once daily with",
      "carfilzomib 70 mg/m2 and dexamethasone (VenKd), and 18 patients on",
      "carfilzomib 70 mg/m2 and dexamethasone alone (Kd control), across all",
      "parts of the phase 2 study NCT02899052."
    ),
    regions = "Not reported (multicentre phase 2 study NCT02899052)",
    notes = "Exposure-response analysis population, Badawi 2024 Table 1 (exposure-response column) and Results."
  )

  ini({
    # Badawi 2024 Supplementary Table S2, 'AUCss >=VGPR' block. Uncentred model:
    #   logit(p) = logit_ref + cov_auc_logit * log(1 + AUC_VENETOCLAX_SS)
    logit_ref <- -0.0944; label("Logit of the probability of very good partial response or better at zero venetoclax exposure (Kd control) (unitless)") # Table S2 'AUCss >=VGPR' Intercept = -0.0944
    cov_auc_logit <- 1.581; label("Log-odds of very good partial response or better per unit of log(1 + venetoclax AUCss in ug*day/mL) (unitless)") # Table S2 'AUCss >=VGPR' log(1+AUCss) = 1.581, p = 0.0121

    # Logistic regression: Bernoulli likelihood, no random effects and no
    # residual error. The tiny additive residual exists only so rxode2 has
    # an error model to attach to the probability; it is not a published
    # quantity.
    addSd_prob_vgpr <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli (no source residual) (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_vgpr <- logit_ref + cov_auc_logit * log(1 + AUC_VENETOCLAX_SS)
    prob_vgpr <- expit(logit_vgpr)

    prob_vgpr ~ add(addSd_prob_vgpr)
  })
}
