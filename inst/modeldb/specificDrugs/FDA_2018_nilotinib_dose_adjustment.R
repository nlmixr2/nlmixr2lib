FDA_2018_nilotinib_dose_adjustment <- function() {
  description <- "Binomial logistic exposure-safety model for the probability of an adverse event leading to dose modification against the natural log of nilotinib dose intensity in pediatric patients with Ph+ chronic myeloid leukemia in chronic phase resistant or intolerant to imatinib or dasatinib (Cohort 1), fitted by the Applicant (Novartis) and printed in the FDA Pediatric Clinical Pharmacology Review of NDA 022068 Supplement 027 (2018), Table 3. logit(p) = 7.32 - 1.22 * log(DI). The dose-intensity unit is not printed and is taken as mg/m^2/day (see the vignette). The slope is not statistically significant (odds ratio from the first to the third quartile of dose intensity 0.894, 95% CI 0.389-2.05). The newly diagnosed cohort's fit (Table 3, Cohort 2) is not packaged because its RCE5C term is not defined in the review."
  reference <- paste(
    "US Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Pediatric Clinical Pharmacology Review (BPCA), NDA 022068 Supplement 027",
    "(nilotinib, Tasigna capsules; Novartis), reviewers Liang Li and",
    "Olanrewaju Okusanya, signed 2018-02-27 and 2018-03-05, decision date",
    "2018-03-22. Section 3.3.2 Exposure-Safety Relationship, Table 3",
    "(Applicant's Summary of Clinical Pharmacology in Pediatric CML Table 3-9).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/264_22068S027-nilotinib-clinpharm-bpca.pdf",
    sep = " "
  )
  vignette <- "FDA_2018_nilotinib"
  units <- list(
    time = "n/a (static exposure-safety model; no time dimension)",
    dosing = "n/a (no dose events; dose intensity enters as the DOSE_NILOTINIB_MGM2D covariate column)",
    concentration = "prob_dose_adjustment (probability of an adverse event leading to dose modification, 0-1)"
  )

  covariateData <- list(
    DOSE_NILOTINIB_MGM2D = list(
      description = "Nilotinib dose intensity: the patient's actual cumulative nilotinib dose divided by the duration of treatment, normalised to body surface area",
      units = "mg/m^2/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the logit as its natural log, uncentred (Table 3 row 'Log DI'). The review does not print the unit or the definition of dose intensity (DI). mg/m^2/day is assumed because pediatric dosing is per m^2 (planned 230 mg/m^2 twice daily = 460 mg/m^2/day); a log10 or a per-kg DI is excluded because either would put the predicted probability near 0.98 against an observed rate of 54.5% (Table 2), but a mg/day DI is not excluded by anything printed. The quartile odds ratio is unit-free and does not pin the unit.",
      source_name = "DI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 41L,
    n_studies = 2L,
    age_range = "1 to <18 years",
    disease_state = "Ph+ chronic myeloid leukemia in chronic phase, resistant or intolerant to imatinib or dasatinib",
    dose_range = "Nilotinib 230 mg/m^2 orally twice daily, rounded to the nearest 50 mg (maximum single dose 400 mg)",
    regions = "Multinational (not stated in the review)",
    notes = "Pediatric Trials CAMN107A2120 and CAMN107A2203 (resistant/intolerant cohort). The exposure-safety text names 41 resistant/intolerant patients; the pooled safety population has 44, of whom 24 (54.5%) had AEs requiring dose adjustment or interruption (Table 2). Only one dose level was studied, so dose intensity varies only through rounding, interruptions and reductions."
  )

  ini({
    # Table 3 (review page 12), cohort 'Imatinib/dasatinib resistant
    # intolerant Ph+ CML-CP'. Coefficients are on the logit scale.
    logit_ref <- 7.32; label("Logit of the probability of an AE leading to dose modification at log(dose intensity) = 0 (unitless)") # Table 3 Cohort 1 'Intercept' = 7.3200 (SE 28.1000; 95% CI -47.8 to 62.5)
    cov_logdose_logit <- -1.22; label("Change in the logit per unit natural log of dose intensity (unitless)") # Table 3 Cohort 1 'Log DI' = -1.2200 (SE 4.6000; 95% CI -10.2 to 7.79)

    addSd_prob_dose_adjustment <- fixed(0.001); label("Placeholder additive residual SD on prob_dose_adjustment; the source likelihood is binomial (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_dose_adjustment <- logit_ref + cov_logdose_logit * log(DOSE_NILOTINIB_MGM2D)
    prob_dose_adjustment <- expit(logit_dose_adjustment)

    prob_dose_adjustment ~ add(addSd_prob_dose_adjustment)
  })
}
