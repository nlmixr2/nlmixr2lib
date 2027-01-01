Zheng_2027_golcadomide_thrombocytopenia_grade4 <- function() {
  description <- paste(
    "Logistic-regression exposure-safety model for the probability of grade",
    "4 thrombocytopenia in safety-evaluable patients with previously",
    "untreated aggressive B-cell lymphoma receiving golcadomide 0.2 or 0.4",
    "mg orally on days 1-7 of 21-day cycles with R-CHOP (Zheng 2027, study",
    "DLBCL-001). logit(P) = logit_ref + cov_auc_logit * AUC_GOLCADOMIDE_SS,",
    "where the exposure is the individual golcadomide AUC0-24h (ng*h/mL)",
    "over the last dosing interval of cycle 1, entering linearly and",
    "uncentred; intercept and slope recovered from the digitised Figure 6A",
    "fitted curve (the paper prints no coefficients).",
    "Propensity-score-matched patients from the placebo/R-CHOP control arm",
    "of the phase 3 ROBUST study (NCT02285062) were pooled at zero",
    "golcadomide exposure to anchor the intercept. Logistic p = 0.0001",
    "(Figure 6A). There is no PK layer: the exposure is supplied as data and",
    "was derived in the source from the population PK model packaged as",
    "Zheng_2027_golcadomide. One of six exposure-response models in the",
    "Zheng_2027_golcadomide_* family."
  )
  reference <- paste(
    "Zheng X, Yu Z, Kaplan M, Gkasiamis A, Sudhindra A, Zhu L, Lamba M,",
    "Wu F. Model-informed optimal dose selection of golcadomide in",
    "combination with R-CHOP in patients with previously untreated",
    "aggressive B-cell lymphoma. Br J Clin Pharmacol. 2027;93(1):101-113.",
    "doi:10.1002/bcp.70728. PMID 42648738. PMC13897444.",
    "Model form from the Methods (E-R analysis); Figure 6A."
  )
  vignette <- "Zheng_2027_golcadomide"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_GOLCADOMIDE_SS covariate column)",
    concentration = "prob_thrombocytopenia_grade4 (probability of grade 4 thrombocytopenia, 0-1; also logit_thrombocytopenia_grade4)"
  )

  covariateData <- list(
    AUC_GOLCADOMIDE_SS = list(
      description = "Individual golcadomide AUC0-24h over the last dosing interval of cycle 1 (day 7 of a 7/21 schedule), the paper's steady-state AUC24",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Simulated in the source from the individual post-hoc PK parameters of",
        "the final popPK model and each patient's actual dosing records",
        "(Methods); reproduce with modellib('Zheng_2027_golcadomide'). Enters",
        "LINEARLY and uncentred. Set to 0 for ROBUST control-arm patients. Table",
        "3 geometric means (GeoCV): 100.76 ng*h/mL (54.5%) at 0.2 mg and 219.18",
        "ng*h/mL (31.8%) at 0.4 mg 7/21; Figures 5 and 6 plot the observed",
        "values over about 40-420 ng*h/mL."
      ),
      source_name = "AUC24_SS"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 68L,
    n_studies = 2L,
    disease_state = "Previously untreated aggressive B-cell lymphoma (safety-evaluable patients) in the phase 1b study CC-220-DLBCL-001 (NCT04884035)",
    dose_range = "Golcadomide 0.2 mg (DL-1) or 0.4 mg (DL1) orally once daily on days 1-7 of 21-day cycles with R-CHOP",
    regions = "Not reported",
    notes = paste(
      "E-R analysis set of DLBCL-001 Parts 1 and 2 on the 7/21 schedule with",
      "popPK-derived exposure (Methods: N = 33 at 0.2 mg and N = 35 at 0.4 mg;",
      "high-risk subset N = 27 and N = 25). Observed: 0/17, 2/17, 5/17 and",
      "5/17 patients with the event by exposure quartile (Figure 6A). The",
      "number of propensity-matched ROBUST control-arm patients is not",
      "reported (matching on age, disease stage, IPI score, LDH and ECOG for",
      "efficacy; disease stage, LDH and ECOG for safety). Demographics are",
      "reported only for the 176-patient popPK set (Table 1), which includes",
      "the relapsed/refractory NHL-001 patients."
    )
  )

  paper_specific_compartments <- c("prob_thrombocytopenia_grade4")

  ini({
    # Methods (E-R analysis): logit(Pi) = beta0 + beta1 * AUC24ss.
    logit_ref <- -3.573; label("Logit of the probability of grade 4 thrombocytopenia at zero golcadomide exposure (unitless)") # figure-derived: Figure 6A fitted curve, digitised (no coefficient printed)
    cov_auc_logit <- 0.01038; label("Log-odds of grade 4 thrombocytopenia per 1 ng*h/mL increase in AUC_GOLCADOMIDE_SS (unitless)") # figure-derived: Figure 6A fitted curve, digitised (no coefficient printed); logistic p = 0.0001

    # The source is a binomial logistic regression (Bernoulli likelihood,
    # no random effects). The tiny additive residual exists only so rxode2
    # has an error model to attach to the probability; not from the source.
    addSd_prob_thrombocytopenia_grade4 <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli (no source residual) (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_thrombocytopenia_grade4 <- logit_ref + cov_auc_logit * AUC_GOLCADOMIDE_SS
    prob_thrombocytopenia_grade4 <- expit(logit_thrombocytopenia_grade4)
    prob_thrombocytopenia_grade4 ~ add(addSd_prob_thrombocytopenia_grade4)
  })
}
