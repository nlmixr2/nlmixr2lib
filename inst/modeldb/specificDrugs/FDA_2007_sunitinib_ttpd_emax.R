FDA_2007_sunitinib_ttpd_emax <- function() {
  description <- paste(
    "Weibull time-to-event model for time to tumour progression or death",
    "(TTPD) in adults with metastatic renal cell carcinoma treated with oral",
    "sunitinib (50 mg once daily, 4 weeks on / 2 weeks off), with an Emax",
    "effect of total-drug exposure on the time scale, fitted by the sponsor",
    "in NONMEM V to the pooled studies RTKC-0511-014, A6181006 and A6181034",
    "(FDA 2007 Pharmacometrics Review Table PM3, model 3).",
    "S(t) = exp(-(lambda * t)^gamma) with lambda = ln(2) / (E0 + Emax *",
    "AUC_SUNITOT / (EC50 + AUC_SUNITOT)), E0 = 170 days, Emax = 645 days,",
    "EC50 = 11.8 ug*h/mL, gamma = 2.1 and 83.5% between-subject variability.",
    "The exposure effect was not significant (objective function 1009.380",
    "versus 1010.214 for the base model, FDA_2007_sunitinib_ttpd_base)."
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
    concentration = "probability (the output `sur` is the probability of remaining free of tumour progression or death at time t, not a drug concentration)"
  )

  covariateData <- list(
    AUC_SUNITOT = list(
      description = "Steady-state AUC over the 24 h dosing interval of total drug (sunitinib plus its active metabolite SU12662), per subject, computed by the sponsor as average dose / (CL/F)_sunitinib + 0.21 * average dose / (CL/F)_SU12662 from individual base-model population PK clearances.",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Review median 1.956 ug*h/mL (Kaplan-Meier split, Figure PM1). The fitted EC50 of 11.8 ug*h/mL lies far above the observed exposures (about 0.7-3.9 ug*h/mL), so within the data range the Emax term is close to linear. The review text writes the unit as ng.h/mL but its figure axes read ug*hr/ml.",
      source_name = "AUCT"
    )
  )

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
    notes = "Table PM2 of the review (192 patients with PK data). Two patients in study A6181034 and four in RTKC-0511-014 with a left-censored TTP were removed from the TTP analysis (Table PM2 footnote), so about 186 patients entered the fit; the exact number is not printed."
  )

  ini({
    le0 <- log(170); label("Weibull time-scale parameter E0 at zero exposure (day)") # Table PM3 (parametric survival) model 3 'Emax' B1 = 170; OBJ 1009.380
    lemax <- log(645); label("Maximal increase of the Weibull time scale with total-drug AUC, Emax (day)") # Table PM3 (parametric survival) model 3 'Emax' Emax = 645
    lauc50 <- log(11.8); label("Total-drug AUC giving half the maximal increase of the time scale, EC50 (ug*h/mL)") # Table PM3 (parametric survival) model 3 'Emax' EC50 = 11.8
    lhaz_shape <- log(2.1); label("Weibull shape parameter gamma (unitless)") # Table PM3 (parametric survival) model 3 'Emax' gamma = 2.1

    etale0 ~ 0.697225 # Table PM3 (parametric survival) model 3 'Emax' ETA 83.5% -> 0.835^2; the review does not name the parameter carrying the ETA (assumed E0, see vignette)
  })

  model({
    # Review page 59 prints the linear form lambda = ln2/(Eo + Slope*AUC) and
    # says 'both linear and Emax models were used'; the Emax term replaces
    # Slope*AUC with Emax*AUC/(EC50 + AUC). The exponent gamma is read as
    # applying to (lambda*t), the standard Weibull form.
    e0 <- exp(le0 + etale0)
    emax <- exp(lemax)
    auc50 <- exp(lauc50)
    lam <- log(2) / (e0 + emax * AUC_SUNITOT / (auc50 + AUC_SUNITOT))
    alfa <- exp(lhaz_shape)
    cumhaz <- (lam * t)^alfa
    sur <- exp(-cumhaz)
  })
}
