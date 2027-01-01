FDA_2007_sunitinib_ttpd_base <- function() {
  description <- paste(
    "Weibull time-to-event model for time to tumour progression or death",
    "(TTPD) in adults with metastatic renal cell carcinoma treated with oral",
    "sunitinib (50 mg once daily, 4 weeks on / 2 weeks off), base model",
    "without an exposure effect, fitted by the sponsor in NONMEM V to the",
    "pooled studies RTKC-0511-014, A6181006 and A6181034 (FDA 2007",
    "Pharmacometrics Review Table PM3, model 1). S(t) = exp(-(lambda * t)^gamma)",
    "with lambda = ln(2) / E0, E0 = 263 days, gamma = 2.1 and 84.5%",
    "between-subject variability on E0. This is the model the review",
    "retained: adding total-drug AUC (FDA_2007_sunitinib_ttpd_linear,",
    "FDA_2007_sunitinib_ttpd_emax) did not lower the objective function",
    "significantly."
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
    dosing = "n/a (no dose events; the base model has no exposure term)",
    concentration = "probability (the output `sur` is the probability of remaining free of tumour progression or death at time t, not a drug concentration)"
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 192L,
    n_studies = 3L,
    age_range = "study means 56, 59 and 62 years",
    weight_range = "study means 88 kg",
    sex_female_pct = 34.4,
    race_ethnicity = c(White = 92.7, Black = 1.6, Asian_Pacific_Islander = 2.6, Other = 3.1),
    disease_state = "Metastatic renal cell carcinoma: 148 cytokine-refractory (second-line; studies RTKC-0511-014 and A6181006) and 44 treatment-naive (first-line; study A6181034) patients with PK data.",
    dose_range = "Sunitinib 50 mg orally once daily on schedule 4/2 (4 weeks on, 2 weeks off), with dose reductions to 25-37.5 mg (range 25-62.5 mg).",
    regions = "Multinational (sponsor phase 2 and phase 3 trials).",
    notes = "Table PM2 of the review (192 patients with PK data). Two patients in study A6181034 and four in RTKC-0511-014 with a left-censored TTP were removed from the TTP analysis (Table PM2 footnote), so about 186 patients entered the fit; the exact number is not printed. Few events were observed among first-line patients."
  )

  ini({
    le0 <- log(263); label("Weibull time-scale parameter E0 at zero exposure, lambda = ln(2)/E0 (day)") # Table PM3 (parametric survival) model 1 'Base' B1 = 263; OBJ 1010.214
    lhaz_shape <- log(2.1); label("Weibull shape parameter gamma (unitless)") # Table PM3 (parametric survival) model 1 'Base' gamma = 2.1

    etale0 ~ 0.714025 # Table PM3 (parametric survival) model 1 'Base' ETA 84.5% -> 0.845^2; the review does not name the parameter carrying the ETA (assumed E0, see vignette)
  })

  model({
    # Review page 59: S(t) = exp(-lambda*t)^gamma with lambda = ln2/(Eo + Slope*AUC);
    # Slope fixed to 0 in the base model. The exponent is read as applying to
    # (lambda*t), the standard Weibull form the review names.
    e0 <- exp(le0 + etale0)
    lam <- log(2) / e0
    alfa <- exp(lhaz_shape)
    cumhaz <- (lam * t)^alfa
    sur <- exp(-cumhaz)
  })
}
