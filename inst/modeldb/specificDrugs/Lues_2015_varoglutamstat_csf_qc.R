Lues_2015_varoglutamstat_csf_qc <- function() {
  description <- paste0(
    "Direct inhibitory Emax (Imax fixed at 100%, Hill coefficient 1) ",
    "concentration-response model of ex vivo cerebrospinal-fluid (CSF) ",
    "glutaminyl cyclase (QC) activity versus varoglutamstat (PQ912) in ",
    "healthy nonelderly and elderly adults (Lues 2015, phase 1 ",
    "multiple-ascending-dose cohorts with lumbar CSF sampling). QC activity ",
    "(% of the individual baseline) = 100 * EC50 / (EC50 + C), with EC50 = ",
    "10.88 ng/mL (32 nM), where C is the varoglutamstat concentration in ",
    "the QC assay well: the measured CSF concentration divided by the 1:3 ",
    "assay dilution. Fitted by nonlinear regression to day-7/11 data; no ",
    "between-subject variability or residual error was reported. There is ",
    "no PK layer and no ODE: the exposure enters as the ",
    "CONC_VAROGLUTAMSTAT_NGML data column. Companion models: ",
    "Lues_2015_varoglutamstat_serum_qc (serum QC activity) and ",
    "Lues_2015_varoglutamstat_csf_projection (CSF exposure and target ",
    "inhibition from plasma AUC)."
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
    concentration = "glutaminyl_cyclase_activity (% of individual baseline CSF QC activity)"
  )

  covariateData <- list(
    CONC_VAROGLUTAMSTAT_NGML = list(
      description = "Varoglutamstat (PQ912) concentration in the ex vivo glutaminyl cyclase assay well. For this CSF model it is the measured CSF concentration divided by the assay dilution.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Compute from the measured lumbar CSF varoglutamstat concentration",
        "Ccsf as Ccsf / 3: the assay mixes 1 part CSF with 2 parts",
        "buffer/substrate (dilution factor 3); no protein-binding correction",
        "is applied to CSF (Supplementary Methods 2.2.2). This is the x-axis",
        "of Figure 4B ('[PQ912] in QC assay'). Set to 0 for drug-free",
        "records. Supplying the CSF concentration directly overstates the",
        "driver 3-fold."
      ),
      source_name = "[PQ912] in QC assay"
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
    dose_range = "CSF-sampled multiple-dose cohorts: 50, 100 and 400 mg twice daily (nonelderly, 11 days) and 300 and 500 mg twice daily (elderly, 7 days)",
    regions = "Switzerland (Basel) and United Kingdom (Leeds)",
    notes = paste0(
      "206 subjects took part in the whole study (Results 3.1). The CSF ",
      "concentration-response fit used day-7/11 CSF samples of the ",
      "multiple-dose cohorts listed under dose_range (Methods 2.3; ",
      "Supplementary Methods 2.2.2); subjects had at most four lumbar ",
      "punctures and the number of fitted points is not stated."
    )
  )

  paper_specific_compartments <- c("glutaminyl_cyclase_activity")

  ini({
    # Lues 2015 Methods 2.4: 'QC activity (% of baseline) = 100 x EC50 /
    # (EC50 + C)', i.e. Imax fixed at 100% and Hill coefficient 1.
    lec50 <- log(10.88)
    label("Assay varoglutamstat concentration giving 50% CSF QC activity, EC50 (ng/mL)") # Figure 4B annotation 'EC50 10.88'; Results 3.3 '11 ng/mL (32 nM)'

    # No residual error is reported for the GraphPad nonlinear regression.
    addSd <- fixed(0)
    label("Additive residual SD on CSF QC activity as percent of baseline, not reported (%)") # not reported; fixed to 0
  })

  model({
    ec50 <- exp(lec50)

    glutaminyl_cyclase_activity <- 100 * ec50 / (ec50 + CONC_VAROGLUTAMSTAT_NGML)

    glutaminyl_cyclase_activity ~ add(addSd)
  })
}
