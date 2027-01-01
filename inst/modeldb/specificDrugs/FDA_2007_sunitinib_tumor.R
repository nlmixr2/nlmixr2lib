FDA_2007_sunitinib_tumor <- function() {
  description <- paste(
    "Tumour growth dynamics model for the sum of longest diameters of target",
    "lesions in adults with metastatic renal cell carcinoma treated with oral",
    "sunitinib (50 mg once daily, 4 weeks on / 2 weeks off), developed by the",
    "sponsor and replicated by the FDA reviewer on the pooled studies",
    "RTKC-0511-014, A6181006 and A6181034 (FDA 2007 Pharmacometrics Review,",
    "page 63 equation and Table PM6). Exponential growth KL with a",
    "log-linear kill KD * AUC whose effect decays with time as",
    "R(t) = exp(-lambda * t) (resistance): dy/dt = KL * y - KD * AUC * R(t) * y,",
    "y(0) = observed baseline. KL = 0.00308 /day, KD = 0.00558 per",
    "(ug*h/mL) per day, lambda = 0.00652 /day, 65% and 77% between-subject",
    "variability on KD and lambda, additive residual 11 mm. Exposure is a",
    "per-subject steady-state AUC supplied as data; the values that",
    "reproduce the review's dose simulations are total-drug (sunitinib plus",
    "SU12662) AUCs in ug*h/mL. No covariates were retained."
  )
  reference <- paste(
    "US Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Sutent (sunitinib malate) capsules, NDA 021938 (supplements S-002 to S-005)",
    "and NDA 021968 (supplements S-002 to S-006): Clinical Pharmacology and",
    "Biopharmaceutics Review, Section 5 Pharmacometrics Review (exposure-response",
    "analyses in metastatic renal cell carcinoma). Action date 2 February 2007.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2007/021938_s002_sutent.pdf",
    sep = " "
  )
  vignette <- "FDA_2007_sunitinib_mrcc_exposure_response"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; exposure enters as the AUC_SUNITOT covariate column)",
    concentration = "mm (tumor_size is the sum of longest diameters of target lesions)"
  )

  covariateData <- list(
    AUC_SUNITOT = list(
      description = "Steady-state AUC over the 24 h dosing interval of total drug (sunitinib plus its active metabolite SU12662), per subject, computed by the sponsor as average dose / (CL/F)_sunitinib + 0.21 * average dose / (CL/F)_SU12662 from individual base-model population PK clearances.",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "The review's tumour-model section calls the exposure 'the AUC for sunitinib' in 'ng.h/mL', and prints no AUC per dose. Total-drug AUCs proportional to dose and anchored at the review's median 1.99 ug*h/mL for 50 mg reproduce Figure PM7 and Table PM7 (simulated 26, 46 and 63% responders at 25, 37.5 and 50 mg versus printed 23.0, 41.3 and 61.8%); sunitinib-only AUCs (about half as large) give 6, 15, 27 and 47% at 25-75 mg. Set to 0 to simulate off-treatment intervals.",
      source_name = "AUC"
    ),
    TUM_SLD = list(
      description = "Observed baseline sum of longest diameters of target lesions",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Initial condition y(0) = y0 of the tumour-size state (review page 63). Baseline tumour size was tested on KD and lambda and not retained (Table PM5).",
      source_name = "y0"
    )
  )

  compartmentData <- list(
    tumor_size = list(
      analyte = "sum of longest diameters of target lesions",
      units = "mm",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 188L,
    n_studies = 3L,
    age_range = "study means 56, 59 and 62 years",
    weight_range = "study means 88 kg",
    sex_female_pct = 34.4,
    race_ethnicity = c(White = 92.6, Other = 7.4),
    disease_state = "Metastatic renal cell carcinoma, cytokine-refractory (second-line; studies RTKC-0511-014 and A6181006) and treatment-naive (first-line; study A6181034) patients with PK data and tumour-size measurements.",
    dose_range = "Sunitinib 50 mg orally once daily on schedule 4/2 (4 weeks on, 2 weeks off), with dose reductions to 25-37.5 mg (range 25-62.5 mg).",
    regions = "Multinational (sponsor phase 2 and phase 3 trials).",
    notes = "The review states that 14 of the 188 patients in the tumour-size analysis were of a race other than White (page 64). Two patients in A6181034 and four in RTKC-0511-014 with a left-censored TTP were removed from the lesion-size analysis (Table PM2 footnote). The sex percentage is that of the 192 patients with PK data (Table PM2). Tumour sizes were assessed by CT or MRI every 6-12 weeks for up to about 500 days (Figure PM5)."
  )

  ini({
    lkgrow <- log(0.00308); label("Exponential tumour growth rate constant KL (1/day)") # Table PM6 'KL (day-1)' 0.00308 (SE 0.00122)
    lkkill <- log(0.00558); label("Tumour kill rate constant per unit exposure KD (mL/(ug*h*day))") # Table PM6 'KD (ng.hr.ml-1.day-1)' 0.00558 (SE 0.00076)
    lkdecay_drug_effect <- log(0.00652); label("Rate constant of resistance lambda, R(t) = exp(-lambda*t) (1/day)") # Table PM6 'lambda (day-1)' 0.00652 (SE 0.00235)

    etalkkill ~ 0.4225 # Table PM6 KD inter-individual variability 65% (RSE 29%) -> 0.65^2; Table PM5 header 'ETASD KD'
    etalkdecay_drug_effect ~ 0.5929 # Table PM6 lambda inter-individual variability 77% (RSE 37%) -> 0.77^2; Table PM5 header 'ETASD lambda'

    addSd <- 11; label("Additive residual error on the sum of longest diameters (mm)") # Table PM6 'Residual Error (mm)' 11 (SE 4.8)
  })

  model({
    kgrow <- exp(lkgrow)
    kkill <- exp(lkkill + etalkkill)
    kdecay_drug_effect <- exp(lkdecay_drug_effect + etalkdecay_drug_effect)

    # Review page 63: dy/dt = KL*y(t) - KD*AUC*R(t)*y(t), R(t) = exp(-lambda*t),
    # with t the time since the start of sunitinib treatment.
    d/dt(tumor_size) <- kgrow * tumor_size - kkill * AUC_SUNITOT * exp(-kdecay_drug_effect * t) * tumor_size
    tumor_size(0) <- TUM_SLD

    tumor_size ~ add(addSd)
  })
}
