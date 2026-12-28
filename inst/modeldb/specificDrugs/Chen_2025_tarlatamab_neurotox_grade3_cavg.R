Chen_2025_tarlatamab_neurotox_grade3_cavg <- function() {
  description <- paste(
    "Univariate binomial logistic exposure-safety model for the",
    "probability of grade >= 3 neurologic toxicity, including immune",
    "effector cell-associated neurotoxicity syndrome (ICANS) versus the",
    "natural log of the Cavg, first cycle (CAV, ng/mL) in adults with",
    "previously treated small cell lung cancer receiving tarlatamab,",
    "pooled from DeLLphi-300 and DeLLphi-301 (Chen 2025, n = 412; Eq.",
    "A). Slope -0.0449 per unit log(CAV) as printed (Supplemental Table",
    "5); the intercept -1.8869 is NOT printed and was back-solved from",
    "the Figure 6 quartile event counts (41 of 412). NOT statistically",
    "significant (P = 0.577); the paper reports no exposure",
    "relationship for this endpoint. There is no PK layer and no ODE.",
    "One of 21 models in the Chen_2025_tarlatamab_* family."
  )
  reference <- paste(
    "Chen P-W, Minocha M, Kong S, Jiang T, Anderson ES, Parkes A, Martinez P,",
    "Houk BE, Lin C-W. Tarlatamab Exposure-Efficacy and Exposure-Safety",
    "Relationships to Inform Dose Selection in Patients with Small Cell Lung",
    "Cancer. Clin Cancer Res. 2025;31(22):4688-4697.",
    "doi:10.1158/1078-0432.CCR-25-2134. PMCID PMC12616239.",
    "Slope from Supplemental Table 5; intercept back-solved from the",
    "Figure 6 quartile event counts."
  )
  vignette <- "Chen_2025_tarlatamab_exposure_response"
  units <- list(
    time = "n/a (static cycle-1 landmark regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as a data column)",
    concentration = "prob_neurotox_grade3 (probability of grade >= 3 neurologic toxicity, including immune effector cell-associated neurotoxicity syndrome (ICANS), 0-1)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-predicted average serum tarlatamab concentration over the first treatment cycle (Cavg, first cycle)",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplied as data; this model has no PK layer. Chen 2025 Methods:",
        "derived for each patient from the tarlatamab population PK model",
        "of Kong et al. (Clin Pharmacokinet 2025;64:729-41,",
        "doi:10.1007/s40262-025-01499-z) using the actual dosing records.",
        "The paper does not state whether the concentration is total or",
        "free tarlatamab. Enters on the NATURAL-LOG scale (Supplemental",
        "Table 5 footnote: exposure metrics were evaluated as logarithm of",
        "values); the intercept is defined for ng/mL. Units are ng/mL, the",
        "units of the EC50 / IC50 rows of Supplemental Tables 1-3; Figure 6",
        "plots the same metric in ug/mL. Figure 6 quartile medians (safety",
        "set, n = 412): 0.0616, 0.865, 4.35 and 9.23 ug/mL (61.6, 865, 4350",
        "and 9230 ng/mL); quartile ranges 0.000185-0.615, 0.615-1.12,",
        "1.12-6.94 and 6.94-15 ug/mL."
      ),
      source_name = "Cavg, first cycle"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 412L,
    n_studies = 2L,
    age_range = "32-82 years (median 63)",
    weight_range = "35-149 kg (median 73)",
    sex_female_pct = 36.2,
    race_ethnicity = c(White = 69.4, Asian = 24.3, Black = 1.9, Other = 4.4),
    disease_state = "Small cell lung cancer that progressed or recurred after at least one platinum-based regimen (DeLLphi-300) or after two or more prior lines (DeLLphi-301)",
    dose_range = "Tarlatamab IV 0.003-100 mg every 2 weeks and 200 mg every 3 weeks (DeLLphi-300 dose exploration, including one-step, two-step and extended-infusion cycle-1 regimens); 10 or 100 mg every 2 weeks (DeLLphi-301)",
    regions = "Multinational",
    notes = paste(
      "Safety analysis set (Figure 1): all 412 patients in the ER",
      "dataset. Pooled DeLLphi-300 (phase I, n = 195) and DeLLphi-301",
      "(phase II, n = 217) patients who received at least one dose of",
      "tarlatamab monotherapy and had at least one post-dose",
      "concentration (Chen 2025 Table 1 and Figure 1). Table 1 (n = 412):",
      "64% male; 10.0% ADA-positive at any time; median baseline sum of",
      "target lesion diameters 97 mm (11-643; 61 missing); 26% brain and",
      "40% liver metastases at screening; 67% prior PD-1/PD-L1 therapy;",
      "prior anticancer therapies 1 (13%), 2 (53%), 3 (18%), > 3 (15%)."
    )
  )

  ini({
    # Intercept NOT PRINTED: Supplemental Table 5 gives only the exposure
    # slope. It was back-solved by maximum likelihood with the slope held
    # at its printed value: the intercept score equation sum(y - p) = 0,
    # with the 103 patients of each Figure 6 quartile placed at that
    # quartile's median Cavg, first cycle (61.6, 865, 4350 and 9230 ng/mL)
    # and the Figure 6 counts 10/103, 10/103, 15/103 and 6/103 (41/412 in
    # total). The fitted probabilities therefore reproduce the 41 observed
    # events exactly. Placing each quartile at its median is an
    # approximation to the individual exposures, which the paper does not
    # publish.
    logit_ref <- -1.8869; label("Logit of the event probability at CAV = 1 ng/mL (unitless)") # back-solved from Chen 2025 Figure 6 quartile counts (41/412) with the printed slope fixed; not printed
    cov_cav_logit <- -0.0449; label("Log-odds of the event per natural-log unit of Cavg, first cycle (unitless)") # Chen 2025 Supplemental Table 5 'Grade >= 3 Neurologic toxicity including ICANS' Cavg, first cycle: Estimate -0.0449, SE 0.0805, P = 0.577

    # No between-subject variability and no residual error: the source is
    # a Bernoulli-likelihood logistic regression. The placeholder additive
    # term exists only because rxode2 requires an observation declaration;
    # see the vignette Assumptions and deviations.
    addSd_prob_neurotox_grade3 <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Chen 2025 Eq. A: logit(p) = beta0 + beta_pk * ln(PK).
    logit_p <- logit_ref + cov_cav_logit * log(CAV)
    prob_neurotox_grade3 <- expit(logit_p)

    prob_neurotox_grade3 ~ add(addSd_prob_neurotox_grade3)
  })
}
