Lues_2015_varoglutamstat_serum_qc <- function() {
  description <- paste0(
    "Direct inhibitory Emax (Imax fixed at 100%, Hill coefficient 1) ",
    "concentration-response model of ex vivo serum glutaminyl cyclase (QC) ",
    "activity versus varoglutamstat (PQ912) in healthy nonelderly and ",
    "elderly adults (Lues 2015, phase 1 single- and multiple-ascending-dose ",
    "study). QC activity (% of the individual predose value) = ",
    "100 * EC50 / (EC50 + C), with EC50 = 14.19 ng/mL (42 nM), where C is ",
    "the UNBOUND varoglutamstat concentration in the QC assay well: the ",
    "measured total plasma concentration divided by the 1:3 assay dilution ",
    "and multiplied by the assay fraction unbound 0.46. Fitted by nonlinear ",
    "regression to day-1 multiple-dose cohort data; no between-subject ",
    "variability or residual error was reported. There is no PK layer and ",
    "no ODE: the exposure enters as the CONC_VAROGLUTAMSTAT_NGML data ",
    "column. Companion models: Lues_2015_varoglutamstat_csf_qc (CSF QC ",
    "activity) and Lues_2015_varoglutamstat_csf_projection (CSF exposure ",
    "and target inhibition from plasma AUC)."
  )
  reference <- paste(
    "Lues I, Weber F, Meyer A, Buhring U, Hoffmann T, Kuhn-Wache K,",
    "Manhart S, Heiser U, Pokorny R, Chiesa J, Glund K.",
    "A phase 1 study to evaluate the safety and pharmacokinetics of PQ912,",
    "a glutaminyl cyclase inhibitor, in healthy subjects.",
    "Alzheimers Dement (N Y). 2015;1(3):182-195.",
    "doi:10.1016/j.trci.2015.08.002.",
    sep = " "
  )
  vignette <- "Lues_2015_varoglutamstat"
  units <- list(
    time = "n/a (static concentration-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CONC_VAROGLUTAMSTAT_NGML covariate column)",
    concentration = "glutaminyl_cyclase_activity (% of individual predose serum QC activity)"
  )

  covariateData <- list(
    CONC_VAROGLUTAMSTAT_NGML = list(
      description = "Varoglutamstat (PQ912) concentration in the ex vivo glutaminyl cyclase assay well. For this serum model it is the UNBOUND assay concentration derived from the measured plasma concentration.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Compute from the measured (or PK-model-predicted) TOTAL plasma",
        "varoglutamstat concentration Cp as Cp / 3 * 0.46: the assay mixes",
        "1 part serum with 2 parts buffer/substrate (dilution factor 3) and",
        "the fraction unbound in the diluted assay matrix is 0.46",
        "(Supplementary Methods 2.2.2). This is the x-axis of Figure 4A",
        "('[PQ912]free in QC assay'). Set to 0 for drug-free records.",
        "Supplying the plasma concentration directly overstates the driver",
        "about 6.5-fold."
      ),
      source_name = "[PQ912]free in QC assay"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 206L,
    n_studies = 1L,
    age_range = "22-55 years (nonelderly), 65-77 years (elderly)",
    weight_range = "cohort mean body weight about 70-81 kg (Supplementary Table 1)",
    sex_female_pct = NA_real_,
    race_ethnicity = "predominantly White (Supplementary Table 1)",
    disease_state = "healthy volunteers",
    dose_range = "single oral doses 10-3600 mg; multiple oral doses 20-800 mg twice daily for 7 or 11 days",
    regions = "Switzerland (Basel) and United Kingdom (Leeds)",
    notes = paste0(
      "Randomized, double-blind, placebo-controlled single- and ",
      "multiple-ascending-dose study: 104 subjects in the single-dose part ",
      "and 102 in the multiple-dose part (Results 3.1). The serum ",
      "concentration-response fit used day-1 data of the multiple-dose ",
      "cohorts (Methods 2.4; Supplementary Methods 2.2.2); the number of ",
      "points is not stated. Most cohorts were mostly male; per-cohort sex ",
      "counts are in Supplementary Table 1."
    )
  )

  paper_specific_compartments <- c("glutaminyl_cyclase_activity")

  ini({
    # Lues 2015 Methods 2.4: 'QC activity (% of baseline) = 100 x EC50 /
    # (EC50 + C)', i.e. Imax fixed at 100% and Hill coefficient 1.
    lec50 <- log(14.19)
    label("Unbound assay varoglutamstat concentration giving 50% serum QC activity, EC50 (ng/mL)") # Figure 4A annotation 'EC50 14.19'; Results 3.3 '14 ng/mL (42 nM)'

    # No residual error is reported for the GraphPad nonlinear regression.
    addSd <- fixed(0)
    label("Additive residual SD on serum QC activity as percent of baseline, not reported (%)") # not reported; fixed to 0
  })

  model({
    ec50 <- exp(lec50)

    glutaminyl_cyclase_activity <- 100 * ec50 / (ec50 + CONC_VAROGLUTAMSTAT_NGML)

    glutaminyl_cyclase_activity ~ add(addSd)
  })
}
