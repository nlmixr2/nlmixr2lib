Lues_2015_varoglutamstat_csf_projection <- function() {
  description <- paste0(
    "Algebraic projection of steady-state cerebrospinal-fluid (CSF) ",
    "varoglutamstat (PQ912) exposure and CSF glutaminyl cyclase (QC) target ",
    "inhibition from the plasma dosing-interval AUC in healthy adults ",
    "(Lues 2015 Table 2). CSF AUC0-12h = 0.05 * plasma AUC0-12h; the mean ",
    "CSF concentration is CSF AUC / 12 h; the 3-h (peak) and 12-h (trough) ",
    "CSF concentrations are 1.6 and 0.53 times the mean; QC inhibition (%) ",
    "= 100 * C / (Ki + C) with the in vitro Ki = 29 nM applied to the ",
    "undiluted CSF concentration. The observation output is the CSF QC ",
    "activity at the mean concentration (100 minus the mean inhibition); ",
    "the peak and trough concentrations and inhibitions are returned as ",
    "derived variables. All constants are fixed assumptions of the authors; ",
    "nothing was estimated. The exposure enters as the AUC_VAROGLUTAMSTAT ",
    "data column. Companion models: Lues_2015_varoglutamstat_serum_qc and ",
    "Lues_2015_varoglutamstat_csf_qc (fitted ex vivo concentration-response ",
    "models)."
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
  paper_specific_parameters <- c("f_csf_max", "f_csf_min")
  units <- list(
    time = "h (only the 12-h twice-daily dosing interval enters, as a constant)",
    dosing = "n/a (no dose events; exposure enters as the AUC_VAROGLUTAMSTAT covariate column)",
    concentration = "ng/mL for the CSF concentrations Ccsf, ccsf_max, ccsf_min; glutaminyl_cyclase_activity in % of drug-free CSF QC activity"
  )

  covariateData <- list(
    AUC_VAROGLUTAMSTAT = list(
      description = "Steady-state plasma varoglutamstat (PQ912) AUC over one 12-h twice-daily dosing interval (AUC0-12h on day 7 or 11).",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total (bound plus unbound) plasma concentration, by",
        "non-compartmental analysis in the founding study (Table 1, day",
        "7/11). Table 2 uses the cohort geometric means, from 120 ng*h/mL",
        "at 20 mg twice daily to 24,549 ng*h/mL at 800 mg twice daily. The",
        "model divides by the 12-h interval, so a 24-h AUC must not be",
        "supplied under this name. Set to 0 for drug-free records."
      ),
      source_name = "AUC(0-12 h) day 7/11"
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
    dose_range = "Table 2 applies the projection to the multiple-dose cohorts, 20-800 mg twice daily for 7 or 11 days",
    regions = "Switzerland (Basel) and United Kingdom (Leeds)",
    notes = paste0(
      "The CSF:plasma AUC ratio was set at 5%, somewhat above the 4.6% ",
      "overall mean of the CSF-sampled cohorts (Results 3.4; per-cohort ",
      "ratios 3.97-5.27% in Supplementary Table 3), because the 3-h ",
      "sample was taken to be the CSF peak and the CSF AUC is therefore a ",
      "low estimate (Results 3.2.3)."
    )
  )

  paper_specific_compartments <- c("glutaminyl_cyclase_activity")

  ini({
    # Lues 2015 Table 2 footnote and Results 3.4, 'assumptions of model'.
    lkp_csf <- fixed(log(0.05))
    label("CSF-to-plasma AUC0-12h ratio (unitless)") # Table 2 footnote 'CSF AUC = plasma AUC x 0.05'; Results 3.4 assumption (1)
    f_csf_max <- fixed(1.6)
    label("Ratio of the 3-h (peak) CSF concentration to the dosing-interval mean (unitless)") # Table 2 footnote, 'multiplying mean concentrations by 1.6'
    f_csf_min <- fixed(0.53)
    label("Ratio of the 12-h (trough) CSF concentration to the dosing-interval mean (unitless)") # Table 2 footnote, 'and 0.53, respectively'
    lec50 <- fixed(log(29))
    label("In vitro QC inhibition constant Ki used as the CSF concentration for 50% inhibition (nM)") # Table 2 footnote 'Ki = 29 nM'; Results 3.4 assumption (3)
    mw <- fixed(336.4)
    label("Varoglutamstat molecular weight (g/mol)") # not printed; C19H20N4O2 free base; reproduces all 30 Table 2 inhibition values

    # Deterministic projection: no residual error.
    addSd <- fixed(0)
    label("Additive residual SD on projected CSF QC activity, none for a deterministic projection (%)") # deterministic projection; fixed to 0
  })

  model({
    kp_csf <- exp(lkp_csf)
    ec50 <- exp(lec50)
    tau <- 12

    auc_csf <- kp_csf * AUC_VAROGLUTAMSTAT
    Ccsf <- auc_csf / tau
    ccsf_max <- f_csf_max * Ccsf
    ccsf_min <- f_csf_min * Ccsf

    # ng/mL -> nM: 1 ng/mL = 1000 / mw nM
    ccsf_nm <- Ccsf * 1000 / mw
    ccsf_max_nm <- ccsf_max * 1000 / mw
    ccsf_min_nm <- ccsf_min * 1000 / mw

    qc_inhibition <- 100 * ccsf_nm / (ec50 + ccsf_nm)
    qc_inhibition_max <- 100 * ccsf_max_nm / (ec50 + ccsf_max_nm)
    qc_inhibition_min <- 100 * ccsf_min_nm / (ec50 + ccsf_min_nm)

    glutaminyl_cyclase_activity <- 100 - qc_inhibition

    glutaminyl_cyclase_activity ~ add(addSd)
  })
}
