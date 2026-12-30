Chan_2022_vosoritide_cgmp_auc60_phase3 <- function() {
  description <- paste(
    "Emax exposure-biomarker model (Hill coefficient held at 1) relating",
    "the visit-matched plasma vosoritide AUC from time zero to 60 min",
    "after the dose (AUC0-60min) to the maximum post-dose increase in",
    "urine cyclic guanosine monophosphate normalised to creatinine",
    "(cGMP/Cr, a biomarker of NPR-B pharmacological activity) over the",
    "same visit's pre-dose value, in children aged 5-18 years with",
    "achondroplasia receiving daily subcutaneous vosoritide 15 ug/kg for",
    "52 weeks in the phase III placebo-controlled study (Chan 2022",
    "Table 6, AUC0-60min row). E0 = 4.54, Emax = 21,900 pmol/mg Cr,",
    "EC50 = 4.79e5 pg*min/mL. Static per-visit regression with no PK",
    "layer and no ODE: the exposure metric is supplied as the",
    "AUC_VOSORITIDE_60MIN data column, and the residual SD is not",
    "reported. The Cmax form of the same analysis is",
    "modellib('Chan_2022_vosoritide_cgmp_cmax_phase3')."
  )
  reference <- "Chan ML, Qi Y, Larimore K, Cherukuri A, Seid L, Jayaram K, Jeha G, Fisheleva E, Day J, Huntsman-Labed A, Savarirayan R, Irving M, Bacino CA, Hoover-Fong J, Ozono K, Mohnike K, Wilcox WR, Horton WA, Henshaw J. Pharmacokinetics and exposure-response of vosoritide in children with achondroplasia. Clin Pharmacokinet. 2022;61(2):263-280. doi:10.1007/s40262-021-01059-1"
  vignette <- "Chan_2022_vosoritide"
  units <- list(
    time = "n/a (static exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_VOSORITIDE_60MIN covariate column)",
    concentration = "ucgmpcrcfb (maximum post-dose increase in urine cGMP normalised to urine creatinine over the same visit's pre-dose value, pmol cGMP per mg creatinine)"
  )

  covariateData <- list(
    AUC_VOSORITIDE_60MIN = list(
      description = "Visit-matched plasma vosoritide AUC from time zero to 60 min after the dose (AUC0-60min) at one PK visit of the phase III study. Supplied as data: this model has no PK layer.",
      units = "pg*min/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma vosoritide by electrochemiluminescence assay;",
        "AUC0-60min by the linear-up / log-down trapezoidal rule (Phoenix",
        "WinNonlin) from the PK profile at a visit with urine cGMP",
        "collection, one per patient-visit. Mean AUC0-60min was 208,000,",
        "205,000 and 212,000 pg*min/mL on day 1, week 26 and week 52 at 15",
        "ug/kg (Chan 2022 Table 2)."
      ),
      source_name = "visit-matched AUC0-60min"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 60L,
    n_studies = 1L,
    age_range = "5-18 years",
    disease_state = "children with achondroplasia (open growth plates)",
    dose_range = "vosoritide 15 ug/kg by daily subcutaneous injection for 52 weeks (60 of 121 randomised patients; the other 61 received placebo)",
    regions = "multinational (phase III study 111-301, NCT03197766)",
    notes = paste(
      "Chan 2022 Methods 'Clinical Study Design': randomised, double-blind,",
      "placebo-controlled phase III study. Only the vosoritide arm enters the",
      "exposure-response fit. Baseline weight, sex and race of the cohort are",
      "not reported in Chan 2022. Plasma vosoritide was measured by",
      "electrochemiluminescence assay (LLOQ 137 pg/mL)."
    )
  )

  paper_specific_compartments <- c("ucgmpcrcfb")

  ini({
    # Chan 2022 Table 6 (sigmoid) Emax model parameter estimates, AUC0-60min row.
    # The 95% CIs are symmetric on the natural scale (several EC50 CIs
    # cross zero), so the authors estimated every parameter untransformed;
    # EC50 is carried on the log scale here by library convention, with the
    # same point estimate.
    e0 <- 4.54
    label("Maximum post-dose increase in urine cGMP per mg creatinine at zero vosoritide exposure, E0 (pmol/mg)") # Table 6, AUC0-60min row: E0 = 4.54 (95% CI -2730 to 2740)
    emax <- 21900
    label("Maximum exposure-driven increase in urine cGMP per mg creatinine, Emax (pmol/mg)") # Table 6, AUC0-60min row: Emax = 21900 (95% CI 11,800-32,000)
    lec50 <- log(479000)
    label("Visit-matched AUC0-60min producing half of Emax, EC50 (pg*min/mL)") # Table 6, AUC0-60min row: EC50 = 479000 pg*min/mL (4.79e5, 95% CI -9.25e4 to 1.05e6)
    hill <- fixed(1)
    label("Hill coefficient of the exposure-response curve (unitless)") # Methods 'Analysis of Pharmacokinetics and Biomarkers': phase III data were modelled using an Emax model, where h is 1

    # Residual variability is not reported in Chan 2022; encoded as zero, so
    # the model returns the typical-value exposure-response curve.
    addSd <- fixed(0)
    label("Additive residual SD on the post-dose increase in urine cGMP per mg creatinine; not reported in the source (pmol/mg)") # not reported in Chan 2022
  })

  model({
    ec50 <- exp(lec50)
    # Chan 2022 Equation 4: E = E0 + PK^h * Emax / (PK^h + EC50^h)
    ucgmpcrcfb <- e0 + emax * AUC_VOSORITIDE_60MIN^hill / (AUC_VOSORITIDE_60MIN^hill + ec50^hill)

    ucgmpcrcfb ~ add(addSd)
  })
}
