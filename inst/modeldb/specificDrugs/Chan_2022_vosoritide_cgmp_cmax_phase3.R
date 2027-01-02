Chan_2022_vosoritide_cgmp_cmax_phase3 <- function() {
  description <- paste(
    "Emax exposure-biomarker model (Hill coefficient held at 1) relating",
    "the visit-matched observed plasma vosoritide Cmax to the maximum",
    "post-dose increase in urine cyclic guanosine monophosphate",
    "normalised to creatinine (cGMP/Cr, a biomarker of NPR-B",
    "pharmacological activity) over the same visit's pre-dose value, in",
    "children aged 5-18 years with achondroplasia receiving daily",
    "subcutaneous vosoritide 15 ug/kg for 52 weeks in the phase III",
    "placebo-controlled study (Chan 2022 Table 6, Cmax row). E0 = -3014,",
    "Emax = 18,160 pmol/mg Cr, EC50 = 5020 pg/mL. The negative E0 is an",
    "extrapolation below the narrow single-dose exposure range of the",
    "study; within that range the predicted increase is positive. Static",
    "per-visit regression with no PK layer and no ODE: the exposure",
    "metric is supplied as the CMAX data column, and the residual SD is",
    "not reported. The AUC0-60min form of the same analysis is",
    "modellib('Chan_2022_vosoritide_cgmp_auc60_phase3')."
  )
  reference <- "Chan ML, Qi Y, Larimore K, Cherukuri A, Seid L, Jayaram K, Jeha G, Fisheleva E, Day J, Huntsman-Labed A, Savarirayan R, Irving M, Bacino CA, Hoover-Fong J, Ozono K, Mohnike K, Wilcox WR, Horton WA, Henshaw J. Pharmacokinetics and exposure-response of vosoritide in children with achondroplasia. Clin Pharmacokinet. 2022;61(2):263-280. doi:10.1007/s40262-021-01059-1"
  vignette <- "Chan_2022_vosoritide"
  units <- list(
    time = "n/a (static exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CMAX covariate column)",
    concentration = "ucgmpcrcfb (maximum post-dose increase in urine cGMP normalised to urine creatinine over the same visit's pre-dose value, pmol cGMP per mg creatinine)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Visit-matched observed maximum plasma vosoritide concentration (Cmax) at one PK visit of the phase III study. Supplied as data: this model has no PK layer.",
      units = "pg/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma vosoritide by electrochemiluminescence assay, from",
        "non-compartmental analysis of the PK profile at a visit with urine",
        "cGMP collection (day 1, week 26 and week 52 carry both) -- an",
        "OBSERVED value, one per patient-visit. Mean Cmax was 7180, 6520",
        "and 5800 pg/mL on day 1, week 26 and week 52 at 15 ug/kg (Chan",
        "2022 Table 2)."
      ),
      source_name = "visit-matched Cmax"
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
    # Chan 2022 Table 6 (sigmoid) Emax model parameter estimates, Cmax row.
    # The 95% CIs are symmetric on the natural scale (several EC50 CIs
    # cross zero), so the authors estimated every parameter untransformed;
    # EC50 is carried on the log scale here by library convention, with the
    # same point estimate.
    e0 <- -3014
    label("Maximum post-dose increase in urine cGMP per mg creatinine at zero vosoritide exposure, E0 (pmol/mg)") # Table 6, Cmax row: E0 = -3014 (95% CI -8800 to 2770)
    emax <- 18160
    label("Maximum exposure-driven increase in urine cGMP per mg creatinine, Emax (pmol/mg)") # Table 6, Cmax row: Emax = 18160 (95% CI 13,800-22,600)
    lec50 <- log(5020)
    label("Visit-matched Cmax producing half of Emax, EC50 (pg/mL)") # Table 6, Cmax row: EC50 = 5020 pg/mL (95% CI -714 to 10,800)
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
    ucgmpcrcfb <- e0 + emax * CMAX^hill / (CMAX^hill + ec50^hill)

    ucgmpcrcfb ~ add(addSd)
  })
}
