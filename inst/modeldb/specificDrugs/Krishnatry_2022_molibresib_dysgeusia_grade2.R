Krishnatry_2022_molibresib_dysgeusia_grade2 <- function() {
  description <- "Logistic-regression exposure-safety model for the first occurrence of a Grade 2 or higher treatment-related dysgeusia adverse event in adults with advanced solid tumours treated with oral molibresib (GSK525762, a BET bromodomain inhibitor) in the first-time-in-human study BET115521 (n = 193; 18 patients with the event, Table S2). logit(p) = intercept + slope * CMAX_GSK3529246, with GSK3529246 Cmax in ng/mL from individual post hoc predictions of the Krishnatry 2021 popPK model. This is the best-fitting of the exposure metrics screened for this endpoint (Krishnatry 2022 Table S3). No random effects and no residual error (binomial generalized linear model). Companion models: the platelet PK/PD model, the dQTcF model and the other three Grade 2+ GI adverse-event models in the Krishnatry_2022_molibresib_* family."
  reference <- paste(
    "Krishnatry AS, Hanze E, Bergsma T, Dhar A, Prohn M, Ferron-Brady G",
    "(2022). Exposure-response analysis of adverse events associated with",
    "molibresib and its active metabolites in patients with solid tumors.",
    "CPT Pharmacometrics Syst Pharmacol 11(5):556-568.",
    "doi:10.1002/psp4.12724. Coefficients from Table S3 (exposure units",
    "inferred; see the vignette). Exposure metrics come from the Krishnatry 2021 popPK",
    "model (doi:10.1002/psp4.12639), packaged as Krishnatry_2021_molibresib.",
    sep = " "
  )
  vignette <- "Krishnatry_2022_molibresib_adverse_events"
  units <- list(
    time = "n/a (static landmark exposure-safety model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CMAX_GSK3529246 covariate column)",
    concentration = "prob_dysgeusia_grade2 (probability of a first Grade 2+ dysgeusia event, 0-1; also logit_dysgeusia_grade2)"
  )

  covariateData <- list(
    CMAX_GSK3529246 = list(
      description = "Individual model-predicted maximum plasma concentration of GSK3529246 (active metabolite composite of molibresib) on the dosing day associated with the event",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Derived from the Krishnatry 2021 popPK model (individual post hoc parameters, individual dosing history, baseline weight and time-varying AST; Methods, Population PK model). Table S3 does not print units. Figure S8 shows the TAM rows are in nM, but the single-analyte rows are in ng/mL: for a logistic regression with an intercept the mean fitted probability equals the observed incidence, which places the typical molibresib and GSK3529246 exposures implied by each row at about 700 and 400 (Cmax), 27 and 90 (Cmin); only in ng/mL (424 and 396 g/mol) do these sum to the TAM values implied in nM (about 2550 and 300). See the vignette. From Krishnatry_2021_molibresib, ng/mL = umol/L * molecular weight.",
      source_name = "GSK3529246 Cmax"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 193L,
    n_studies = 1L,
    age_range = "16-86 years (median 58; Table S1)",
    weight_range = "34-120 kg (median 69.9; Table S1)",
    sex_female_pct = 53,
    race_ethnicity = c(White = 83, Asian = 6, Black = 6, Missing = 5),
    disease_state = "Advanced solid tumours: breast, colorectal, prostate, NUT carcinoma, lung, gastrointestinal stromal tumour, neuroblastoma, multiple myeloma (Table S1).",
    dose_range = "2-100 mg once daily or 20-40 mg twice daily (amorphous free base), 80 mg once daily besylate substudy, 75 mg once daily besylate in Part 2 (Table S2).",
    regions = "Not reported.",
    notes = "Grade 2+ treatment-related dysgeusia events by dose in Table S2; 101 first occurrences of Grade 2+ GI adverse events in total across nausea, dysgeusia, diarrhea and vomiting. Patients without a Grade 2+ event carry the exposure of the last day of their highest administered dose (Methods, GI AE modeling). Binomial GLM fitted in R 3.5.2."
  )

  ini({
    # Results: 'For dysgeusia, GSK3529246 Cmax provided the best improvements in AIC and OFV, while TAM Cmax provided the best improvement in the statistical significance of the slope.' The slope is negative and not significant (p = 0.073); the paper concludes Grade 2+ dysgeusia was not associated with any exposure metric.
    # Table S3 prints 'Intercept' and 'Slope' on the logit scale of a
    # binomial GLM; the intercept is the logit at zero exposure.
    logit_ref <- -1.340
    label("Logit of the Grade 2+ dysgeusia probability at zero exposure (unitless)") # Table S3 'Dysgeusia' block, row 'GSK3529246 Cmax', Intercept -1.340 (Loglik -58.1, OFV 116.1)
    cov_conc_logit <- -0.00238
    label("Log-odds of Grade 2+ dysgeusia per ng/mL of GSK3529246 Cmax (mL/ng)") # Table S3 'Dysgeusia' block, row 'GSK3529246 Cmax', Slope -0.00238 (p = 0.073)

    # Bernoulli likelihood: the fixed additive residual below only gives
    # rxode2 an error model; it is not a published quantity.
    addSd_prob_dysgeusia_grade2 <- fixed(0.001)
    label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_dysgeusia_grade2 <- logit_ref + cov_conc_logit * CMAX_GSK3529246
    prob_dysgeusia_grade2 <- expit(logit_dysgeusia_grade2)
    prob_dysgeusia_grade2 ~ add(addSd_prob_dysgeusia_grade2)
  })
}
