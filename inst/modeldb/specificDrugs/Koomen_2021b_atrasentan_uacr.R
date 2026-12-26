Koomen_2021b_atrasentan_uacr <- function() {
  description <- paste0(
    "Exposure-response Emax model for the percent change from baseline in ",
    "urine albumin-to-creatinine ratio (UACR) after 6 weeks of oral ",
    "atrasentan 0.75 mg once daily in adults with type 2 diabetes and ",
    "chronic kidney disease (SONAR enrichment period, Koomen 2021 Table S1). ",
    "Algebraic and time-independent: an Emax function of the individual ",
    "steady-state atrasentan AUC0-24 with no baseline term. No inter-",
    "individual or residual variability was reported. Supply ",
    "AUC_ATRASENTAN from the companion PK model Koomen_2021b_atrasentan.R ",
    "as 1000 x daily dose (mg) / CL/F (L/h)."
  )
  reference <- paste0(
    "Koomen JV, Stevens J, Bakris G, Correa-Rotter R, Hou FF, Kitzman DW, ",
    "Kohan D, Makino H, McMurray JJV, Parving HH, Perkovic V, Tobe SW, ",
    "de Zeeuw D, Heerspink HJL. Inter-individual variability in atrasentan ",
    "exposure partly explains variability in kidney protection and fluid ",
    "retention responses: A post hoc analysis of the SONAR trial. Diabetes ",
    "Obes Metab. 2021;23(2):561-568. doi:10.1111/dom.14252. Estimates: ",
    "Supporting Information Table S1; curve: Figure 1. PK layer: ",
    "modellib('Koomen_2021b_atrasentan')."
  )
  vignette <- "Koomen_2021b_atrasentan"
  units <- list(
    time = "h",
    dosing = "n/a (no dosing events; atrasentan exposure is supplied as the AUC_ATRASENTAN covariate in ng*h/mL)",
    concentration = "percent (uacrcfb is the percent change from baseline in UACR at week 6; negative = reduction)"
  )

  covariateData <- list(
    AUC_ATRASENTAN = list(
      description = "Individual steady-state atrasentan AUC over the 24 h once-daily dosing interval",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Time-fixed per subject. The authors computed it as the dose ",
        "divided by the individual post hoc CL/F at the last visit of the ",
        "enrichment period (Methods); Table S1 calls it AUC0-24h. Compute ",
        "it from modellib('Koomen_2021b_atrasentan') as 1000 * 0.75 / cl ",
        "with cl in L/h. The cohort median was 43.8 ng*h/mL (IQR 28.8-69.6). ",
        "Set to 0 for no atrasentan, which gives no change."
      ),
      source_name = "AUC"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste0(
        "In the separate multivariable linear regression of Table 3 only ",
        "(-0.26 percentage points per year); that regression prints no ",
        "intercept and is not packaged. Not part of the Emax model."
      )
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "In the Table 3 multivariable linear regression only (-6.30 per 10 mL/min/1.73 m^2); not part of the Emax model."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "In the Table 3 multivariable linear regression only (-0.87 per 10 kg); not part of the Emax model."
    ),
    RACE_BLACK = list(
      description = "Black race indicator",
      units = "(binary)",
      type = "binary",
      notes = "In the Table 3 multivariable linear regression only (+7.06 vs Caucasian); not part of the Emax model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 4775L,
    n_studies = 1L,
    age_mean = "64.3 years (SD 8.8)",
    weight_mean = "85.8 kg (SD 19.7)",
    sex_female_pct = 26.9,
    race_ethnicity = c(Asian = 31.5, Black = 6.7, Caucasian = 58.1, Other = 3.6, HispanicOrLatino = 23.5),
    disease_state = paste0(
      "Type 2 diabetes with chronic kidney disease: eGFR 25-75 mL/min/1.73 ",
      "m^2 (mean 41.75), UACR 300-5000 mg/g (median 829 mg/g), BNP <= 200 ",
      "pg/mL, on a stable ACE inhibitor or ARB."
    ),
    dose_range = "Atrasentan 0.75 mg orally once daily for 6 weeks (open-label enrichment).",
    regions = "Multinational (SONAR trial)",
    notes = paste0(
      "Response = UACR change from baseline to the end of the 6-week ",
      "enrichment period; median -36.0% (2.5th-97.5th percentile -76.2% ",
      "to 44.5%). The Emax model was fitted with the R stats package ",
      "(nonlinear regression)."
    )
  )

  ini({
    emax <- -45.7; label("Maximal percent change from baseline in UACR (%)") # Table S1 'Urine albumin-to-creatinine ratio | Emax (%)' = -45.7 (RSE 3.3%); Results 95% CI -42.7 to -48.7
    lauc50 <- log(11.0); label("Steady-state AUC0-24 giving half the maximal UACR change (ng*h/mL)") # Table S1 'AUC50 (ng.h/mL)' = 11.0 (RSE 15.5%); Figure 1 'AUC50 = 11.0 ng.h/mL'
    addSd <- fixed(0); label("Additive residual SD; not reported (%)") # Table S1 reports no residual error for the Emax fit
  })
  model({
    auc50 <- exp(lauc50)
    uacrcfb <- emax * AUC_ATRASENTAN / (auc50 + AUC_ATRASENTAN)
    uacrcfb ~ add(addSd)
  })
}
