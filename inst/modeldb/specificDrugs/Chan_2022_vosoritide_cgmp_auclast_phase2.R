Chan_2022_vosoritide_cgmp_auclast_phase2 <- function() {
  description <- paste(
    "Sigmoid Emax exposure-biomarker model relating the visit-matched",
    "plasma vosoritide AUC from time zero to the last measurable",
    "concentration (AUC0-t) to the maximum post-dose increase in urine",
    "cyclic guanosine monophosphate normalised to creatinine (cGMP/Cr, a",
    "biomarker of NPR-B pharmacological activity) over the same visit's",
    "pre-dose value, in children aged 5-14 years with achondroplasia",
    "receiving daily subcutaneous vosoritide 2.5-30 ug/kg during the",
    "first 6 months of the phase II dose-finding study (Chan 2022 Table 5,",
    "AUC0-t row). E0 = 393, Emax = 11,800 pmol/mg Cr, EC50 = 2.22e5",
    "pg*min/mL, Hill coefficient 1.12; the mean AUC0-t at 30 ug/kg",
    "(1.27e6 pg*min/mL) is about sixfold the EC50, so systemic cGMP",
    "activity is near maximal at the highest dose. Static per-visit",
    "regression with no PK layer and no ODE: the exposure metric is",
    "supplied as the AUC_VOSORITIDE_LAST data column, and the residual SD",
    "is not reported. Sibling fits:",
    "modellib('Chan_2022_vosoritide_cgmp_cmax_phase2') (Cmax) and the",
    "phase III models Chan_2022_vosoritide_cgmp_cmax_phase3 and",
    "Chan_2022_vosoritide_cgmp_auc60_phase3."
  )
  reference <- "Chan ML, Qi Y, Larimore K, Cherukuri A, Seid L, Jayaram K, Jeha G, Fisheleva E, Day J, Huntsman-Labed A, Savarirayan R, Irving M, Bacino CA, Hoover-Fong J, Ozono K, Mohnike K, Wilcox WR, Horton WA, Henshaw J. Pharmacokinetics and exposure-response of vosoritide in children with achondroplasia. Clin Pharmacokinet. 2022;61(2):263-280. doi:10.1007/s40262-021-01059-1"
  vignette <- "Chan_2022_vosoritide"
  units <- list(
    time = "n/a (static exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_VOSORITIDE_LAST covariate column)",
    concentration = "ucgmpcrcfb (maximum post-dose increase in urine cGMP normalised to urine creatinine over the same visit's pre-dose value, pmol cGMP per mg creatinine)"
  )

  covariateData <- list(
    AUC_VOSORITIDE_LAST = list(
      description = "Visit-matched plasma vosoritide AUC from time zero to the last measurable concentration (AUC0-t) at one PK visit of the first 6 months of the phase II study. Supplied as data: this model has no PK layer.",
      units = "pg*min/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma vosoritide by ELISA; AUC0-t by the linear-up /",
        "log-down trapezoidal rule from the PK profile on the same visit as",
        "the urine cGMP collection (days 1, 10, 29, 85 and 183), one per",
        "patient-visit. AUC values that could not be estimated because",
        "samples were below the limit of quantitation were set to zero",
        "(Chan 2022 Methods 'Analysis of Pharmacokinetics and Biomarkers').",
        "The mean AUC0-t at 30 ug/kg over the first 6 months was 1.27e6",
        "pg*min/mL (Chan 2022 Results 'Pharmacokinetics and Biomarkers')."
      ),
      source_name = "visit-matched AUC0-t"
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

  paper_specific_compartments <- c("ucgmpcrcfb")

  ini({
    # Chan 2022 Table 5 (sigmoid) Emax model parameter estimates, AUC0-t row.
    # The 95% CIs are symmetric on the natural scale (several EC50 CIs
    # cross zero), so the authors estimated every parameter untransformed;
    # EC50 is carried on the log scale here by library convention, with the
    # same point estimate.
    e0 <- 393
    label("Maximum post-dose increase in urine cGMP per mg creatinine at zero vosoritide exposure, E0 (pmol/mg)") # Table 5, AUC0-t row: E0 = 393 (95% CI -503 to 1290)
    emax <- 11800
    label("Maximum exposure-driven increase in urine cGMP per mg creatinine, Emax (pmol/mg)") # Table 5, AUC0-t row: Emax = 11800 (95% CI 8140-15,400)
    lec50 <- log(222000)
    label("Visit-matched AUC0-t producing half of Emax, EC50 (pg*min/mL)") # Table 5, AUC0-t row: EC50 = 222000 pg*min/mL (2.22e5, 95% CI 7.48e4 to 3.69e5)
    hill <- 1.12
    label("Hill coefficient of the exposure-response curve (unitless)") # Table 5, AUC0-t row: h = 1.12 (95% CI 0.486-1.76)

    # Residual variability is not reported in Chan 2022; encoded as zero, so
    # the model returns the typical-value exposure-response curve.
    addSd <- fixed(0)
    label("Additive residual SD on the post-dose increase in urine cGMP per mg creatinine; not reported in the source (pmol/mg)") # not reported in Chan 2022
  })

  model({
    ec50 <- exp(lec50)
    # Chan 2022 Equation 4: E = E0 + PK^h * Emax / (PK^h + EC50^h)
    ucgmpcrcfb <- e0 + emax * AUC_VOSORITIDE_LAST^hill / (AUC_VOSORITIDE_LAST^hill + ec50^hill)

    ucgmpcrcfb ~ add(addSd)
  })
}
