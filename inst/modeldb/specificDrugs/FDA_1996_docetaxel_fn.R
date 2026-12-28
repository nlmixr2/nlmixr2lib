FDA_1996_docetaxel_fn <- function() {
  description <- "Logistic-regression exposure-safety model for febrile neutropenia in the first docetaxel cycle (1-h IV infusion, mostly 100 mg/m^2) in adults with solid tumours in the Phase II programme (533 patients, 21 events), printed in the FDA Biopharmaceutics review of the July 1995 amendment to NDA 20-449 (1996). logit(p) = -2.8369 - 1.6731 * AAG (g/L) + 0.3310 * docetaxel AUC (ug*h/mL), with the AUC computed from the individual empirical-Bayes clearance of the population PK model modellib('FDA_1996_docetaxel'). No PK layer: the AUC is supplied as data."
  reference <- paste(
    "US Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clinical Pharmacology and Biopharmaceutics Review, NDA 20-449",
    "(docetaxel, Taxotere for Injection Concentrate), submission ORIG-1,",
    "approval date 1996-05-14; Biopharmaceutics review of the amendment",
    "submitted 10 July 1995 (reviewer P.N. Zannikos), section",
    "'Predictors of Febrile Neutropenia - Multivariate Analysis' (reviewer",
    "page 15, review PDF page 589) and its univariate table (reviewer page 14).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/pre96/020449Orig1s000rev.pdf",
    sep = " "
  )
  vignette <- "FDA_1996_docetaxel"
  units <- list(
    time = "n/a (static first-cycle landmark exposure-safety model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters through the AUC_DOCETAXEL covariate column)",
    concentration = "prob_febrile_neutropenia (probability of febrile neutropenia in cycle 1, 0-1)"
  )

  covariateData <- list(
    AAG = list(
      description = "Plasma alpha-1 acid glycoprotein concentration at baseline",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the logit LINEARLY and UNCENTRED (-1.6731 per g/L; odds ratio 0.188). The univariate table prints the unit as mg/mL (= g/L); cohort median 1.37 g/L.",
      source_name = "AAG"
    ),
    AUC_DOCETAXEL = list(
      description = "Cycle-1 docetaxel plasma AUC from time zero to infinity, dose divided by the individual empirical-Bayes clearance",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the logit LINEARLY and UNCENTRED (0.3310 per ug*h/mL; odds ratio 1.392). The stepwise model selected the PK factor F1 (= 37.0 L/h / individual Bayes CL) with AAG; AUC was then substituted for F1 'with no significant change in -2 LOG L'. Cohort median 4.81 ug*h/mL (univariate table; sponsor Table 14 AUC mean 5.37, SD 2.29, 5th-95th percentiles 2.93-9.56 ug*h/mL, n = 577). Populate from modellib('FDA_1996_docetaxel') as dose (mg) / cl (L/h).",
      source_name = "AUC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 533L,
    n_observations = "one binary cycle-1 febrile-neutropenia outcome per patient (landmark analysis)",
    disease_state = "Adults with advanced solid tumours treated in the docetaxel Phase II programme (PK/PD population)",
    dose_range = "Docetaxel 75-100 mg/m^2 as a 1-h intravenous infusion, first cycle (initial actual dose median 99.91 mg/m^2)",
    sex_female_pct = 52.2,
    notes = "533 of 577 Phase II PK/PD patients; febrile neutropenia in cycle 1 in 21 of 533 (3.9%). Stepwise selection (entry alpha 0.10, stay alpha 0.05) over the univariate covariates other than HEP12 / HEP12N; baseline neutrophils (13 missing) were not offered. The resulting model held F1 and AAG; AUC replaced F1. HEP12 and HEP12N were not significant when added to this model. The FDA reviewers commented that the sponsor's febrile-neutropenia analyses could not be verified and that the inverse AAG association was unexpected."
  )

  ini({
    # Reviewer page 15, SAS output of the final model.
    logit_ref <- -2.8369
    label("Logit of the cycle-1 febrile-neutropenia probability at AAG = 0 and AUC = 0 (unitless)") # p.15 INTERCPT -2.8369 (SE 0.6102)
    cov_aag_logit <- -1.6731
    label("Log-odds of febrile neutropenia per g/L of AAG (1/(g/L))") # p.15 AAG -1.6731 (SE 0.5430), odds ratio 0.188
    cov_auc_logit <- 0.3310
    label("Log-odds of febrile neutropenia per ug*h/mL of docetaxel AUC (1/(ug*h/mL))") # p.15 AUC 0.3310 (SE 0.0829), odds ratio 1.392

    # The source likelihood is Bernoulli; this placeholder exists only so
    # rxode2 has an error model to attach. Not a published quantity.
    addSd_prob_febrile_neutropenia <- fixed(0.001)
    label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli (no source residual) (fraction)") # not from source
  })

  model({
    logit_febrile_neutropenia <- logit_ref + cov_aag_logit * AAG + cov_auc_logit * AUC_DOCETAXEL
    prob_febrile_neutropenia <- expit(logit_febrile_neutropenia)

    prob_febrile_neutropenia ~ add(addSd_prob_febrile_neutropenia)
  })
}
