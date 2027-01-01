Seurat_2020_cetuximab_drugM_tgi <- function() {
  description <- paste(
    "Methodology reference. Simulation (data-generating) exposure-tumor",
    "growth inhibition (TGI) model of Seurat 2020, a clinical-trial-simulation",
    "study comparing one-, two- and four-arm phase I designs for a combination",
    "of cetuximab with a HYPOTHETICAL new drug 'M' in refractory metastatic",
    "colorectal cancer, judged on early tumor shrinkage at week 8. Tumor size",
    "(sum of longest diameters, mm) follows exponential growth minus a",
    "resistance-damped kill rate: d/dt(tumor_size) = p * tumor_size - kd *",
    "exp(-res * t) * tumor_size, where kd = kkill_soc + kkill_cetuximab *",
    "AUC_C + kkill_drugm * AUC_M * (1 + INT * AUC_C / (AUC50_INT + AUC_C)) is",
    "linear in each drug's 2-week AUC with a Wicha-type interaction by which",
    "cetuximab exposure modulates the effect of drug M. AUC_C = dose (mg/m^2)",
    "* BSA / (CL_C * (BSA/1.85)^0.75) and AUC_M = dose / CL_M, both constant",
    "per subject. Drug M has no INN, no structure and no dose in the paper: the",
    "dose must be supplied as DOSE_DRUGM_MG. Defaults are the synergy scenario",
    "(INT = 2); the additivity scenario is ini(int_drugm_cetuximab = 0,",
    "etaint_drugm_cetuximab = fixed(0)) and the no-effect (H0) scenario is",
    "ini(kkill_drugm = 0). Cetuximab and TGI values were taken by the authors",
    "from an earlier cetuximab analysis (Girard 2013, a congress abstract);",
    "the drug M and interaction values are author-chosen.",
    sep = " "
  )
  reference <- paste(
    "Seurat J, Girard P, Goteti K, Mentre F. Comparison of Various Phase I",
    "Combination Therapy Designs in Oncology for Evaluation of Early Tumor",
    "Shrinkage Using Simulations. CPT Pharmacometrics Syst Pharmacol.",
    "2020;9(12):686-694. doi:10.1002/psp4.12564.",
    "Values from Table 1; structure from Equations 1-4 and the Monolix model",
    "file of the Supplementary Material.",
    sep = " "
  )
  vignette <- "Seurat_2020_cetuximab_drugM_tgi"
  units <- list(
    time = "week",
    dosing = "none (no dose events; the per-administration doses of cetuximab and drug M enter as the covariates DOSE_CETUXIMAB_MGM2 and DOSE_DRUGM_MG and are converted to 2-week AUCs)",
    concentration = "mm (the output tumor_size is the sum of the longest diameters of target lesions, not a drug concentration)"
  )

  paper_specific_parameters <- c("int_drugm_cetuximab")

  compartmentData <- list(
    tumor_size = list(
      analyte = "tumor size (sum of the longest diameters of target lesions)",
      units = "mm",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Scales the cetuximab dose (mg/m^2 x BSA) and its clearance by a fixed power 0.75 normalised to 1.85 m^2, the median BSA expected before the trial (Equation 1). The simulations drew BSA from a log-normal distribution with median 1.75 m^2 and 10% interindividual variability (Methods); the BSA formula is not stated.",
      source_name = "BSA"
    ),
    DOSE_CETUXIMAB_MGM2 = list(
      description = "Cetuximab dose per administration, every 2 weeks",
      units = "mg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. 500 (C500), 400 (C400) or 200 (C200) mg/m^2 every 2 weeks in the simulated arms (Methods). Converted to the 2-week AUC of Equation 1. Set to 0 for an arm without cetuximab (the paper has none).",
      source_name = "DoseC"
    ),
    DOSE_DRUGM_MG = list(
      description = "Dose of the hypothetical drug M per administration, every 2 weeks",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. The paper fixes drug M at 'its standard dose' without giving a value; 0 for the cetuximab-alone arm. The units are implied by Table 1: KDM is in L/(mg*week^2) and CL_M in L/week, so the AUC = dose / CL_M is in mg*week/L and the dose in mg. The vignette back-solves a dose of 800 mg (typical AUC_M 160 mg*week/L) from the printed median early tumor shrinkage of the M + C500 arm under additivity (43%); the synergy median (55%) then reproduces without further adjustment.",
      source_name = "DoseM"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 60L,
    n_studies = 0L,
    disease_state = "Virtual adults with refractory metastatic colorectal cancer (wild-type RAS assumed by the cetuximab indication) receiving standard of care plus cetuximab, alone or with the hypothetical drug M, in a simulated 8-week phase I combination trial. Inclusion: baseline tumor size > 20 mm.",
    dose_range = "Cetuximab 500, 400 or 200 mg/m^2 every 2 weeks; drug M at a fixed, unstated 'standard dose' every 2 weeks.",
    regions = "None (simulation study)",
    notes = "Seurat 2020 Methods 'Simulation settings': 60 virtual patients per trial (one arm of 60, two arms of 30, or four arms of 15), tumor size simulated at baseline and weeks 2, 4, 6 and 8, values below 10 mm censored; 500 trials per design and scenario. No real patients were analysed. BSA ~ log-normal, median 1.75 m^2, 10% IIV."
  )

  ini({
    # Table 1. Footnote a marks the parameters estimated when the authors
    # refitted every simulated trial in Monolix 2018R2; the others were held
    # at their simulation values in that refit and are fixed() here.

    # Exposure models (Equations 1 and 2).
    lcl_cetuximab <- fixed(log(3.9))
    label("Cetuximab clearance CL_C at BSA 1.85 m^2 (L/week)") # Table 1 CLC = 3.9 L.week-1
    cov_bsa_cl_cetuximab <- fixed(0.75)
    label("Power exponent of BSA/1.85 on cetuximab clearance (unitless)") # Equation 1 (BSA/1.85)^0.75
    lcl_drugm <- fixed(log(5.0))
    label("Clearance of drug M CL_M (L/week)") # Table 1 CLM = 5.0 L.week-1

    # Tumor growth inhibition model (Equation 3).
    lrbase <- log(100)
    label("Typical baseline tumor size TS0 (mm)") # Table 1 TS0 = 100 mm (a)
    lkgrow <- fixed(log(0.001))
    label("Natural tumor growth rate KS (1/week)") # Table 1 KS = 0.001 week-1
    lkkill_soc <- fixed(log(0.015))
    label("Standard-of-care (chemotherapy, incl. placebo response) kill rate KDSoC (1/week)") # Table 1 KDSoC = 0.015 week-1
    lkkill_cetuximab <- log(0.00025)
    label("Cetuximab kill rate per unit 2-week AUC, KDC (L/(mg*week^2))") # Table 1 KDC = 0.00025 L x mg-1.week-2 (a)
    # Linear scale so that the no-effect (H0) scenario, KDM = 0, can be set
    # directly with ini(kkill_drugm = 0).
    kkill_drugm <- 0.00025
    label("Drug M kill rate per unit 2-week AUC, KDM (L/(mg*week^2))") # Table 1 KDM = 0.00025 L x mg-1.week-2 (a); Methods 'Scenarios': muKDM = 0.00025, or KDM = 0 under H0
    lkdecay_drug_effect <- fixed(log(0.2))
    label("Rate of resistance development KR (1/week)") # Table 1 KR = 0.2 week-1
    int_drugm_cetuximab <- 2
    label("Interaction: maximal fractional increase of the drug M effect by cetuximab exposure, INT (unitless)") # Table 1 INT synergy = 2 (a), additivity = 0
    lauc50_int <- fixed(log(75))
    label("Cetuximab 2-week AUC giving half the maximal interaction, INT50 (mg*week/L)") # Table 1 INT50 synergy = 75 mg x week/L

    # Interindividual variability. Table 1 omega^2 are variances of the
    # random effects; exponential model theta_i = mu * exp(eta_i) for all
    # parameters except INT, which is additive theta_i = mu + eta_i
    # (Methods, Equation 4).
    etalcl_cetuximab ~ fixed(0.0025) # Table 1 omega2 CLC = 0.0025
    etalcl_drugm ~ fixed(0.01) # Table 1 omega2 CLM = 0.01
    etalrbase ~ 0.5 # Table 1 omega2 TS0 = 0.5 (a)
    etalkkill_soc ~ fixed(1.5) # Table 1 omega2 KDSoC = 1.5
    # Table 1 Cov(eta KR, eta KDC) = 1 (a), rho = 0.82 = 1 / sqrt(1.5 * 1).
    # The KR variance was fixed in the refit and the covariance and KDC
    # variance estimated; a block cannot be partly fixed, so it is not fixed.
    etalkkill_cetuximab + etalkdecay_drug_effect ~ c(1.5, 1, 1) # Table 1 omega2 KDC = 1.5 (a), Cov = 1 (a), omega2 KR = 1
    etakkill_drugm ~ 1 # Table 1 omega2 KDM = 1 (a)
    etaint_drugm_cetuximab ~ 0.16 # Table 1 omega2 INT synergy = 0.16 (a), additive random effect

    # Equation 4: Var(eps) = f^2 * sigma_prop^2.
    propSd <- 0.1517
    label("Proportional residual error on tumor size (fraction)") # Table 1 sigma2 prop = 0.023 (a); sqrt(0.023) = 0.1517
  })
  model({
    # Equations 1 and 2: 2-week AUCs (mg*week/L), constant per subject and
    # used as regressors in the TGI model.
    cl_cetuximab <- exp(lcl_cetuximab + cov_bsa_cl_cetuximab * log(BSA / 1.85) + etalcl_cetuximab)
    cl_drugm <- exp(lcl_drugm + etalcl_drugm)
    auc_c <- DOSE_CETUXIMAB_MGM2 * BSA / cl_cetuximab
    auc_m <- DOSE_DRUGM_MG / cl_drugm

    rbase <- exp(lrbase + etalrbase)
    kgrow <- exp(lkgrow)
    kkill_soc_i <- exp(lkkill_soc + etalkkill_soc)
    kkill_cetuximab_i <- exp(lkkill_cetuximab + etalkkill_cetuximab)
    kkill_drugm_i <- kkill_drugm * exp(etakkill_drugm)
    kdecay_drug_effect <- exp(lkdecay_drug_effect + etalkdecay_drug_effect)
    int_i <- int_drugm_cetuximab + etaint_drugm_cetuximab
    auc50_int <- exp(lauc50_int)

    # Equation 3 (and the Supplementary Monolix model with its extra
    # interaction terms at zero): pooled kill rate, then exponential growth
    # minus the resistance-damped kill. t is time since the first dose.
    kd <- kkill_soc_i + kkill_cetuximab_i * auc_c +
      kkill_drugm_i * auc_m * (1 + int_i * auc_c / (auc50_int + auc_c))
    tumor_size(0) <- rbase
    d/dt(tumor_size) <- kgrow * tumor_size - kd * exp(-kdecay_drug_effect * t) * tumor_size

    tumor_size ~ prop(propSd)
  })
}
