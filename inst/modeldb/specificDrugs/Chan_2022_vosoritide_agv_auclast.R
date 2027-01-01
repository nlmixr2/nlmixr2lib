Chan_2022_vosoritide_agv_auclast <- function() {
  description <- paste(
    "Sigmoid Emax exposure-efficacy model relating the individual mean",
    "plasma vosoritide AUC from time zero to the last measurable",
    "concentration (AUC0-t) to the change in annualized growth velocity",
    "(AGV) from baseline to day 183, in children aged 5-14 years with",
    "achondroplasia receiving daily subcutaneous vosoritide 2.5-30 ug/kg",
    "in the phase II dose-finding study (Chan 2022 Table 3, AUC0-t row).",
    "E0 = -0.311 cm/yr, Emax = 2.41 cm/yr, EC50 = 20,500 pg*min/mL,",
    "Hill coefficient 2.26: the response is steep between the 2.5 and",
    "7.5 ug/kg exposures and saturated at the 15 and 30 ug/kg exposures",
    "(Figure 3a). Static landmark regression with no PK layer and no ODE:",
    "the exposure metric is supplied as the AUC_VOSORITIDE_LAST data",
    "column, and the residual SD is not reported. The Cmax form of the",
    "same analysis is modellib('Chan_2022_vosoritide_agv_cmax')."
  )
  reference <- "Chan ML, Qi Y, Larimore K, Cherukuri A, Seid L, Jayaram K, Jeha G, Fisheleva E, Day J, Huntsman-Labed A, Savarirayan R, Irving M, Bacino CA, Hoover-Fong J, Ozono K, Mohnike K, Wilcox WR, Horton WA, Henshaw J. Pharmacokinetics and exposure-response of vosoritide in children with achondroplasia. Clin Pharmacokinet. 2022;61(2):263-280. doi:10.1007/s40262-021-01059-1"
  vignette <- "Chan_2022_vosoritide"
  units <- list(
    time = "n/a (static exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_VOSORITIDE_LAST covariate column)",
    concentration = "agvcfb (change in annualized growth velocity from baseline to day 183 of the phase II study, cm/yr)"
  )

  covariateData <- list(
    AUC_VOSORITIDE_LAST = list(
      description = "Individual mean plasma vosoritide AUC from time zero to the last measurable concentration (AUC0-t) over the PK visits of the first 6 months of the phase II study. Supplied as data: this model has no PK layer.",
      units = "pg*min/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma vosoritide by ELISA; AUC0-t by the linear-up /",
        "log-down trapezoidal rule (Phoenix WinNonlin) from the full PK",
        "profiles on days 1, 10, 29, 85 and 183, averaged per patient (Chan",
        "2022 Methods 'Pharmacokinetic Analysis'). Day-1 cohort means were",
        "1370, 32,200, 175,000 and 689,000 pg*min/mL at 2.5, 7.5, 15 and 30",
        "ug/kg (Chan 2022 Table 1). Because the last measurable time",
        "depends on the assay LLOQ (391 pg/mL), AUC0-t is not",
        "interchangeable with AUC0-inf or with AUC_VOSORITIDE_60MIN."
      ),
      source_name = "individual mean AUC0-t"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_studies = 1L,
    age_range = "5-14 years",
    disease_state = "children with achondroplasia (open growth plates)",
    dose_range = "vosoritide 2.5 (cohort 1), 7.5 (cohort 2), 15 (cohort 3) or 30 (cohort 4) ug/kg by daily subcutaneous injection for 6 months",
    regions = "multinational (phase II study 111-202, NCT02055157)",
    notes = paste(
      "Chan 2022 Methods 'Clinical Study Design': open-label phase II",
      "dose-escalation study, 35 patients aged 5-14 years. The Emax fit uses",
      "the initial 6-month period (day 1 to day 183), before the optional",
      "extension phase in which cohorts 1 and 2 moved to 15 ug/kg. Baseline",
      "weight, sex and race of the cohort are not reported in Chan 2022.",
      "Plasma vosoritide was measured by ELISA (LLOQ 391 pg/mL)."
    )
  )

  paper_specific_compartments <- c("agvcfb")

  ini({
    # Chan 2022 Table 3 (sigmoid) Emax model parameter estimates, AUC0-t row.
    # The 95% CIs are symmetric on the natural scale (several EC50 CIs
    # cross zero), so the authors estimated every parameter untransformed;
    # EC50 is carried on the log scale here by library convention, with the
    # same point estimate.
    e0 <- -0.311
    label("Change in annualized growth velocity at zero vosoritide exposure, E0 (cm/year)") # Table 3, AUC0-t row: E0 = -0.311 (95% CI -1.69 to 1.07)
    emax <- 2.41
    label("Maximum exposure-driven increase in the change in annualized growth velocity, Emax (cm/year)") # Table 3, AUC0-t row: Emax = 2.41 (95% CI 0.729-4.10)
    lec50 <- log(20500)
    label("Individual mean AUC0-t producing half of Emax, EC50 (pg*min/mL)") # Table 3, AUC0-t row: EC50 = 20500 pg*min/mL (95% CI -16,000 to 57,000)
    hill <- 2.26
    label("Hill coefficient of the exposure-response curve (unitless)") # Table 3, AUC0-t row: h = 2.26 (95% CI -5.48 to 10.0)

    # Residual variability is not reported in Chan 2022; encoded as zero, so
    # the model returns the typical-value exposure-response curve.
    addSd <- fixed(0)
    label("Additive residual SD on the change in annualized growth velocity; not reported in the source (cm/year)") # not reported in Chan 2022
  })

  model({
    ec50 <- exp(lec50)
    # Chan 2022 Equation 2: E = E0 + PK^h * Emax / (PK^h + EC50^h)
    agvcfb <- e0 + emax * AUC_VOSORITIDE_LAST^hill / (AUC_VOSORITIDE_LAST^hill + ec50^hill)

    agvcfb ~ add(addSd)
  })
}
