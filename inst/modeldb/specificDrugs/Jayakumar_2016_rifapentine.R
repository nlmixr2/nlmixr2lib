Jayakumar_2016_rifapentine <- function() {
  description <- paste(
    "Linear mixed-effects exposure-response model for the sputum Xpert MTB/RIF",
    "cycle threshold (CT) over the first 12 weeks of treatment in adults with",
    "smear-positive pulmonary tuberculosis given daily rifapentine (10, 15 or",
    "20 mg/kg) or rifampin (10 mg/kg) with isoniazid, pyrazinamide and",
    "ethambutol in TBTC Study 29X, fitted in NONMEM 7.3 with M3 upper",
    "censoring of undetectable samples (Jayakumar 2016). CT rises linearly",
    "from a log-normal baseline (median 19.81, 24% BSV) at a log-normal",
    "weekly rate (102% BSV) that increases by 11% per 100 ug*h/mL of the",
    "individual rifapentine AUC (0 for the rifampin arm)."
  )
  reference <- paste(
    "Jayakumar A, Savic RM, Everett CK, Benator D, Alland D, Heilig CM,",
    "Weiner M, Friedrich SO, Martinson NA, Kerrigan A, Zamudio C, Goldberg SV,",
    "Whitworth WC, Davis JL, Nahid P. Xpert MTB/RIF Assay Shows Faster",
    "Clearance of Mycobacterium tuberculosis DNA with Higher Levels of",
    "Rifapentine Exposure. J Clin Microbiol. 2016;54(12):3028-3033.",
    "doi:10.1128/JCM.01313-16"
  )
  vignette <- "Jayakumar_2016_rifapentine"
  units <- list(
    time = "week",
    dosing = "n/a (no dose events; rifapentine exposure enters as the AUC_RIFAPENTINE covariate column)",
    concentration = "cycles (the output xpert_cycle_threshold is the Xpert MTB/RIF PCR cycle threshold, not a drug concentration)"
  )

  paper_specific_compartments <- c("xpert_cycle_threshold")

  covariateData <- list(
    AUC_RIFAPENTINE = list(
      description = "Individual rifapentine plasma AUC derived from the Study 29X population pharmacokinetic model (Dorman 2015), one value per subject.",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed. Set to 0 for subjects on the rifampin (control) arm, so",
        "the slope at AUC_RIFAPENTINE = 0 is the rifampin-arm slope of the",
        "joint model. Uncentred: enters as AUC_RIFAPENTINE / 100. The 5th",
        "and 95th percentiles in the substudy were about 206 and 742",
        "ug*h/mL (Figure 2 vertical lines). The source does not state the",
        "AUC interval (the parent trial reports the 0-24 h steady-state AUC)."
      ),
      source_name = "AUC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 115L,
    n_studies = 1L,
    age_range = "adults >= 18 years (47% 18-35, 25% 36-50, 28% > 50 years)",
    weight_range = "not reported; BMI < 16 in 3%, 16-18.5 in 32%, 18.6-25 in 52%, >= 25 kg/m^2 in 10%",
    sex_female_pct = 33,
    race_ethnicity = c(Black = 65, White = 22, Asian = 3, Multiracial = 2, Not_reported = 9),
    disease_state = "Smear-positive pulmonary tuberculosis; 74% with cavitation on chest radiograph; 7% HIV infected.",
    dose_range = paste(
      "Rifapentine 10 (n = 34), 15 (n = 25) or 20 (n = 29) mg/kg/day or",
      "rifampin 10 mg/kg/day (n = 27), each with isoniazid, pyrazinamide",
      "and ethambutol at standard doses during the intensive phase."
    ),
    regions = "Spain, Peru, Kenya, South Africa, United States (10 sites of TBTC Study 29X, NCT00694629).",
    notes = paste(
      "Table 1. 786 sputum Xpert MTB/RIF results at weeks 0, 2, 4, 6, 8 and",
      "12, of which 217 had no detectable M. tuberculosis DNA and entered",
      "the fit as upper-censored (M3) at the assay ceiling of 40 cycles",
      "(Figure 1). The minimum of the five rpoB probe CT values was",
      "modelled."
    )
  )

  ini({
    lrbase <- log(19.81); label("Median baseline Xpert MTB/RIF cycle threshold, in PCR cycles (unitless)") # Results p. 3030 'Median baseline CT was estimated ... to be 19.81 (95% CI, 18.64 to 20.98)'
    lslope <- log(0.80); label("Median weekly rate of change of the cycle threshold at zero rifapentine AUC, in PCR cycles per week (1/week)") # Figure 2 solid median line at AUC = 0, digitised by the maintainers (0.80)
    cov_auc_slope <- 0.11; label("Fractional increase in the CT slope per 100 ug*h/mL rifapentine AUC (unitless)") # Results p. 3030 '0.11 ... (95% CI, 0.05 to 0.17)' per 100 ug*h/mL; Figure 2 slope 0.088 = 0.80 * 0.11

    etalrbase ~ log(1 + 0.24^2) # Results p. 3030 'with 24% between-subject variability'
    etalslope ~ log(1 + 1.02^2) # Results p. 3030 'between-subject variability ... (coefficient of variation, 102%)'

    addSd <- fixed(0); label("Additive residual error on the cycle threshold, in PCR cycles (unitless)") # not reported in the source; see vignette Errata
  })

  model({
    # Baseline CT and a linear weekly rate of change (Methods, Statistical
    # analysis). The exposure effect on the slope is proportional-linear,
    # slope = 0.80 * (1 + 0.11 * AUC / 100), which reproduces Figure 2.
    rbase <- exp(lrbase + etalrbase)
    slope <- exp(lslope + etalslope) *
      (1 + cov_auc_slope * AUC_RIFAPENTINE / 100)

    # Latent CT; the source treated results at or above the assay ceiling of
    # 40 cycles (no DNA detected) as upper-censored (M3).
    xpert_cycle_threshold <- rbase + slope * t
    xpert_cycle_threshold ~ add(addSd)
  })
}
