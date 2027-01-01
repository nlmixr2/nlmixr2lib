FDA_1996_docetaxel_neutropenia <- function() {
  description <- "Logistic-regression exposure-safety model for grade IV neutropenia in the first docetaxel cycle (100 mg/m^2, 1-h IV infusion every 3 weeks) in adults with solid tumours in the Phase II programme, fitted by the sponsor (Rhone-Poulenc Rorer Phase II integrated PK/PD statistical report, 14 July 1994; 534 patients) and reviewed by the FDA (NDA 20-449, 1996). logit(p) = 2.3804 - 0.1804 * baseline neutrophils (10^9/L) + 0.6602 * prior chemotherapy - 1.7777 * AAG (g/L) + 1.4040 * F1, where the PK factor F1 = 37.0 L/h / individual empirical-Bayes docetaxel clearance from the population PK model modellib('FDA_1996_docetaxel'). No PK layer: the individual clearance is supplied as data."
  reference <- paste(
    "US Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clinical Pharmacology and Biopharmaceutics Review, NDA 20-449",
    "(docetaxel, Taxotere for Injection Concentrate), submission ORIG-1,",
    "approval date 1996-05-14; pharmacokinetic review by L.C. Kaus and",
    "P.N. Zannikos, section 'Pharmacokinetic/Pharmacodynamic Relationships'",
    "(reviewer pages 97-101) and sponsor Table 3 'Summary of Logistic",
    "Regression Models - Neutropenia' (reviewer page 105; RP56976 Statistical",
    "Analysis Report - Phase II Integrated PKPD Approach, 14 July 1994).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/pre96/020449Orig1s000rev.pdf",
    sep = " "
  )
  vignette <- "FDA_1996_docetaxel"
  units <- list(
    time = "n/a (static first-cycle landmark exposure-safety model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters through the CL_INDIV covariate column)",
    concentration = "prob_neutropenia_grade4 (probability of grade IV neutropenia in cycle 1, 0-1)"
  )

  covariateData <- list(
    NEUT = list(
      description = "Baseline absolute neutrophil count before the first docetaxel cycle",
      units = "cells/mm^3",
      type = "continuous",
      reference_category = NULL,
      notes = "Source column BASENEUT in 10^9/L; converted in model() as NEUT / 1000. Enters the logit LINEARLY and UNCENTRED (-0.1804 per 10^9/L; odds ratio 0.835, 'decreased by 16% when baseline neutrophils increased by 1 x 10^9/L'). Cohort median 4.96 x 10^9/L (febrile-neutropenia univariate table, n = 520).",
      source_name = "BASENEUT"
    ),
    PRIOR_CHEMO = list(
      description = "Prior chemotherapy (1 = any prior chemotherapy, 0 = chemotherapy-naive)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Source PR_CHEMO, from the Integrated Summary of Safety. Odds ratio 1.935 ('increased by 90% for patients with prior chemotherapy'). 210 of 533 PK/PD patients had prior chemotherapy.",
      source_name = "PR_CHEMO"
    ),
    AAG = list(
      description = "Plasma alpha-1 acid glycoprotein concentration at baseline",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the logit LINEARLY and UNCENTRED (-1.7777 per g/L; odds ratio 0.169, 'decreased by 85% for each g/L increase in AAG'; the review prints 'mg/L', but the univariate table and the PK report give AAG in g/L = mg/mL). Cohort median 1.37 g/L.",
      source_name = "AAG"
    ),
    CL_INDIV = list(
      description = "Individual first-cycle docetaxel clearance, posterior Bayes (POSTHOC) estimate from the sponsor's population PK model No. 5 with the patient's own concentrations",
      units = "L/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Source CLj. The PK factor F1 = (mean CL) / CLj with mean CL = 37.0 L/h, the mean of CLj over the 577 Phase II PK/PD patients (sponsor Table 14: mean 37.0, SD 12.3, median 36.0, 5th-95th percentiles 17.6-59.8 L/h; F1 median 1.03, 5th-95th 0.62-2.10). To populate it for simulation, draw individual clearances from modellib('FDA_1996_docetaxel') (the cl variable), or set CL_INDIV = 37.0 for a typical patient (F1 = 1).",
      source_name = "CLj"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 534L,
    n_observations = "one binary cycle-1 grade IV neutropenia outcome per patient (landmark analysis)",
    disease_state = "Adults with advanced solid tumours (breast cancer, non-small cell lung cancer and other tumour types) treated in the docetaxel Phase II programme",
    dose_range = "Docetaxel 100 mg/m^2 (a few patients 75 mg/m^2) as a 1-h intravenous infusion, first cycle",
    notes = "534 patients evaluable for neutropenia; 34 excluded because of missing baseline values. Overall incidence of grade IV neutropenia in cycle 1 was 61.6%. The 'core' clinical model held baseline neutrophils and prior chemotherapy; AAG and then each PK factor (F1 to F4, with and without dose multiplication) were added and compared by the log-likelihood (sponsor Table 3). The printed SAS output is the core + AAG + F1 model (-2 log L 533.801). HEP12 was not significant once AAG was in the model (p = 0.248)."
  )

  ini({
    # Sponsor Table 3 'Summary of Logistic Regression Models - Neutropenia',
    # SAS 'Parameter Estimate' block for the core + AAG + F1 model
    # (reviewer page 105, review PDF page 718).
    logit_ref <- 2.3804
    label("Logit of the cycle-1 grade IV neutropenia probability at zero for every covariate (unitless)") # Table 3 INTERCPT 2.3804 (SE 0.3845)
    cov_neut_logit <- -0.1804
    label("Log-odds of grade IV neutropenia per 10^9/L of baseline neutrophils (1/(10^9/L))") # Table 3 BASENEUT -0.1804 (SE 0.0495), odds ratio 0.835
    cov_prior_chemo_logit <- 0.6602
    label("Log-odds shift of grade IV neutropenia with prior chemotherapy (unitless)") # Table 3 PR_CHEMO 0.6602 (SE 0.2275), odds ratio 1.935
    cov_aag_logit <- -1.7777
    label("Log-odds of grade IV neutropenia per g/L of AAG (1/(g/L))") # Table 3 AAG -1.7777 (SE 0.2849), odds ratio 0.169
    cov_f1_logit <- 1.4040
    label("Log-odds of grade IV neutropenia per unit of the PK factor F1 = mean CL / individual CL (unitless)") # Table 3 F1 1.4040 (SE 0.2957), odds ratio 4.072
    cl_mean <- fixed(37.0)
    label("Mean individual docetaxel clearance used as the numerator of F1 (L/h)") # sponsor Table 14 (reviewer page 81): CLj mean 37.0 L/h (SD 12.3), n = 577

    # The source likelihood is Bernoulli; this placeholder exists only so
    # rxode2 has an error model to attach. Not a published quantity.
    addSd_prob_neutropenia_grade4 <- fixed(0.001)
    label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli (no source residual) (fraction)") # not from source
  })

  model({
    # Reviewer page 97: f1 = (mean CL) / CLj, CLj = posterior Bayes clearance.
    f1 <- cl_mean / CL_INDIV
    neut_e9 <- NEUT / 1000

    logit_neutropenia_grade4 <- logit_ref +
      cov_neut_logit * neut_e9 +
      cov_prior_chemo_logit * PRIOR_CHEMO +
      cov_aag_logit * AAG +
      cov_f1_logit * f1
    prob_neutropenia_grade4 <- expit(logit_neutropenia_grade4)

    prob_neutropenia_grade4 ~ add(addSd_prob_neutropenia_grade4)
  })
}
