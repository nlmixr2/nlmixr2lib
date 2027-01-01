Chan_2022_vosoritide_agv_cmax <- function() {
  description <- paste(
    "Emax exposure-efficacy model (Hill coefficient held at 1) relating",
    "the individual mean observed plasma vosoritide Cmax to the change in",
    "annualized growth velocity (AGV) from baseline to day 183, in",
    "children aged 5-14 years with achondroplasia receiving daily",
    "subcutaneous vosoritide 2.5-30 ug/kg in the phase II dose-finding",
    "study (Chan 2022 Table 3, Cmax row; the data did not support",
    "estimating a Hill coefficient). E0 = -0.282 cm/yr, Emax = 2.80",
    "cm/yr, EC50 = 1500 pg/mL. Static landmark regression with no PK",
    "layer and no ODE: the exposure metric is supplied as the CMAX data",
    "column, and the residual SD is not reported. The AUC0-t form of the",
    "same analysis is modellib('Chan_2022_vosoritide_agv_auclast')."
  )
  reference <- "Chan ML, Qi Y, Larimore K, Cherukuri A, Seid L, Jayaram K, Jeha G, Fisheleva E, Day J, Huntsman-Labed A, Savarirayan R, Irving M, Bacino CA, Hoover-Fong J, Ozono K, Mohnike K, Wilcox WR, Horton WA, Henshaw J. Pharmacokinetics and exposure-response of vosoritide in children with achondroplasia. Clin Pharmacokinet. 2022;61(2):263-280. doi:10.1007/s40262-021-01059-1"
  vignette <- "Chan_2022_vosoritide"
  units <- list(
    time = "n/a (static exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CMAX covariate column)",
    concentration = "agvcfb (change in annualized growth velocity from baseline to day 183 of the phase II study, cm/yr)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Individual mean observed maximum plasma vosoritide concentration (Cmax) over the PK visits of the first 6 months of the phase II study. Supplied as data: this model has no PK layer.",
      units = "pg/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma vosoritide by ELISA, from non-compartmental analysis",
        "(Phoenix WinNonlin) of the full PK profiles on days 1, 10, 29, 85",
        "and 183, averaged per patient -- an OBSERVED, not model-predicted,",
        "value (Chan 2022 Methods 'Pharmacokinetic Analysis': individual",
        "mean Cmax calculated from all visit days). Day-1 cohort means were",
        "549, 1360, 4750 and 16,800 pg/mL at 2.5, 7.5, 15 and 30 ug/kg",
        "(Chan 2022 Table 1)."
      ),
      source_name = "individual mean Cmax"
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
    # Chan 2022 Table 3 (sigmoid) Emax model parameter estimates, Cmax row.
    # The 95% CIs are symmetric on the natural scale (several EC50 CIs
    # cross zero), so the authors estimated every parameter untransformed;
    # EC50 is carried on the log scale here by library convention, with the
    # same point estimate.
    e0 <- -0.282
    label("Change in annualized growth velocity at zero vosoritide exposure, E0 (cm/year)") # Table 3, Cmax row: E0 = -0.282 (95% CI -1.84 to 1.28)
    emax <- 2.8
    label("Maximum exposure-driven increase in the change in annualized growth velocity, Emax (cm/year)") # Table 3, Cmax row: Emax = 2.8 (95% CI 0.819-4.78)
    lec50 <- log(1500)
    label("Individual mean Cmax producing half of Emax, EC50 (pg/mL)") # Table 3, Cmax row: EC50 = 1500 pg/mL (95% CI -2920 to 5920)
    hill <- fixed(1)
    label("Hill coefficient of the exposure-response curve (unitless)") # Table 3 footnote a: data did not support estimation of h for Cmax; modelled with h = 1

    # Residual variability is not reported in Chan 2022; encoded as zero, so
    # the model returns the typical-value exposure-response curve.
    addSd <- fixed(0)
    label("Additive residual SD on the change in annualized growth velocity; not reported in the source (cm/year)") # not reported in Chan 2022
  })

  model({
    ec50 <- exp(lec50)
    # Chan 2022 Equation 2: E = E0 + PK^h * Emax / (PK^h + EC50^h)
    agvcfb <- e0 + emax * CMAX^hill / (CMAX^hill + ec50^hill)

    agvcfb ~ add(addSd)
  })
}
