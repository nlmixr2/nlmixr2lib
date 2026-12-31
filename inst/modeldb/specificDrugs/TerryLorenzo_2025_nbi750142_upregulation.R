TerryLorenzo_2025_nbi750142_upregulation <- function() {
  description <- "Exposure-occupancy model with target upregulation for striatal vesicular monoamine transporter 2 (VMAT2) target occupancy by the experimental VMAT2 inhibitor NBI-750142 measured by [18F]AV-133 PET in healthy men, fitted to the scans at about 1.5 h (T1) and 18 h (T2) after a single oral dose together (Terry-Lorenzo 2025). Upregulation model of Rabiner and Gunn: an Emax term in the total average plasma NBI-750142 concentration over the 120-min PET scan (CAV) minus an apparent increase in available target governed by the upregulation factor urf, so that occupancy can be negative at low concentrations, as observed at T2. Fitted to the occipital cortex reference region analysis defined a priori (AIC 195 versus 204 for a simplified Emax model on the same data). No between-subject variability; additive residual error in percent occupancy units. The output ro is the target occupancy in percent averaged over caudate and putamen."
  reference <- paste(
    "Terry-Lorenzo R, Albrecht D, Crouch S, Wong R, Loewen G, Giri N, Skor H,",
    "Lin K, Sandiego C, Pajonas M, Rabiner EA, Gunn RN, Russell DS,",
    "Haubenberger D. Quantifying VMAT2 target occupancy at effective",
    "valbenazine doses and comparing to a novel VMAT2 inhibitor: a",
    "translational PET study. Neuropsychopharmacology. 2025;50(7):1093-1101.",
    "doi:10.1038/s41386-024-02046-3.",
    sep = " "
  )
  vignette <- "TerryLorenzo_2025_vmat2_occupancy"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    CAV = list(
      description = "Average total (bound plus unbound) plasma NBI-750142 concentration over the PET scan",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Mean of two plasma concentrations, one taken immediately before [18F]AV-133 injection and one just before the end of the 120-min PET scan (Terry-Lorenzo 2025 Methods 'Human PET'). The averaging window is the PET scan, not a dosing interval. This model was fitted on the total concentration (Supplementary Figure 2b x-axis), so CAV enters without a fraction-unbound correction.",
      source_name = "Cave"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    n_observations = "24 occupancy measures (T1 and T2 scans of each subject, Supplementary Figure 2b)",
    age_range = "29-54 years (mean 43.2)",
    sex_female_pct = 0,
    disease_state = "Healthy men.",
    dose_range = "Single oral NBI-750142 doses of 10 to 200 mg in five adaptive cohorts (two subjects per cohort, four in cohort 5).",
    notes = "T1 PET scan about 1.5 h and T2 about 18 h after the dose; BPND by non-invasive Logan analysis (t* = 20 min) in caudate and putamen with occipital cortex as reference region (Terry-Lorenzo 2025 Methods 'Human PET', Supplementary Figure 1). A post hoc reanalysis with a white-matter reference region (EC50 11 ng/mL, URF 1.9) is a sensitivity analysis and is not packaged."
  )

  paper_specific_parameters <- c("lsf_target_upregulation")

  ini({
    # Terry-Lorenzo 2025 Results 'Human NBI-750142 PET study', Supplementary
    # Figure 2b and Supplementary Table 1 (occipital cortex, defined a priori,
    # 'T1 and T2 - Upregulation model' columns); Eq. 4.
    lec50 <- log(6.3); label("Total plasma NBI-750142 concentration parameter EC50 of the upregulation model (ng/mL)") # Supp. Table 1 occipital 'EC50' = 6.3; Results 'an EC50 of 6.3 ng/mL'
    lsf_target_upregulation <- log(2.8); label("Target upregulation factor (unitless)") # Supp. Table 1 occipital 'URF' = 2.8; Results 'a URF of 2.8'
    addSd <- 12.7; label("Additive residual error (%)") # Supp. Table 1 occipital upregulation 'RSE' = 12.7 (residual standard error, percent occupancy)
  })

  model({
    ec50 <- exp(lec50)
    sf_target_upregulation <- exp(lsf_target_upregulation)

    # Eq. 4 (Rabiner and Gunn upregulation model), expressed in percent:
    # %TO = ([Drug] - EC50 * [Drug] / ([Drug] + EC50) * (URF - 1)) / ([Drug] + EC50)
    ro <- 100 * (CAV - ec50 * CAV / (CAV + ec50) * (sf_target_upregulation - 1)) / (CAV + ec50)
    ro ~ add(addSd)
  })
}
