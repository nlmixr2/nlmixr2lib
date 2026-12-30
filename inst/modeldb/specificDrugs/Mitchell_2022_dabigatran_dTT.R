Mitchell_2022_dabigatran_dTT <- function() {
  description <- paste(
    "Pediatric direct concentration-effect pharmacodynamic model relating",
    "total dabigatran plasma concentration (after alkaline cleavage of the",
    "acyl-glucuronide) to the diluted thrombin time (dTT) in children",
    "treated for venous thromboembolism (Mitchell 2022, combined data from",
    "five pediatric trials). dTT rises linearly with dabigatran",
    "concentration as a fold-increase from baseline (Supplementary Table S2,",
    "Figure 3), on average a 0.37% change in dTT per ng/mL dabigatran. No",
    "age-related difference was detected for dTT, so the baseline and slope",
    "carry no covariate effect; sex was screened and not retained. Only this",
    "PD layer is reproduced: the paper develops no PK model and drives the",
    "response with observed total dabigatran plasma concentration, supplied",
    "here by the user as the time-varying covariate CP_DABIGATRAN_NGML",
    "(ng/mL, e.g. the Cc output of a dabigatran popPK model such as",
    "modellib('Yang_2024_dabigatran')).",
    sep = " "
  )
  reference <- paste(
    "Mitchell LG, Brandao LR, Albisetti M, Biss T, Male C, Prins M,",
    "Saracco P, Gropper S, Reilly PA, Brueckmann M, Halton J, on behalf of",
    "the DIVERSITY and 1160.106 Study Investigators.",
    "Anticoagulant Effects of Dabigatran on Coagulation Laboratory",
    "Parameters in Pediatric Patients: Combined Data from Five Pediatric",
    "Clinical Trials. Thromb Haemost. 2022;122(12):2099-2109.",
    "doi:10.1055/s-0042-1744542. PD parameters from Supplementary Table S2",
    "(final dTT model).",
    sep = " "
  )
  vignette <- "Mitchell_2022_dabigatran"

  paper_specific_etas <- c("etalslope")

  units <- list(
    time = "h",
    dosing = "(not applicable; total dabigatran plasma concentration is supplied as the CP_DABIGATRAN_NGML covariate, not as a dose record)",
    concentration = "ng/mL (total dabigatran via CP_DABIGATRAN_NGML); the PD output dTT is in seconds"
  )

  covariateData <- list(
    CP_DABIGATRAN_NGML = list(
      description = "Instantaneous total dabigatran plasma concentration (parent plus acyl-glucuronide after alkaline cleavage), ng/mL, supplied as the time-varying driver of the linear dTT equation",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Mitchell 2022 Methods ('plasma concentrations of total dabigatran",
        "[after alkaline cleavage of glucuronide conjugates] were obtained by",
        "HPLC tandem mass spectrometry'). This is TOTAL (not unbound) dabigatran",
        "and the unit is ng/mL, so it is distinct from CONC_DABIGATRAN_UNBOUND_UM (the",
        "unbound sum dabigatran in umol/L used by Fuhr_2020_dabigatran.R).",
        "Downstream users supply it from a dabigatran popPK model (e.g. the Cc of",
        "Yang_2024_dabigatran.R or Liesenfeld_2013_dabigatran.R) or from measured",
        "total concentrations. Set to 0 at baseline / pre-dose, which returns dTT",
        "to its baseline value. The paper notes dTT is linear to dabigatran at",
        "concentrations above ~50 ng/mL."
      ),
      source_name = "total dabigatran plasma concentration (Mitchell 2022 Methods; Figure 3 x-axis 'Dabigatran concentration (ng/mL)')"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at the observation (years)",
      units = "years",
      type = "continuous",
      notes = "Screened on baseline and slope by the stepwise covariate model and not retained for dTT ('no age-related differences were identified in children'; Mitchell 2022 Results, Supplementary Table S2 reports no age effect for dTT)."
    ),
    SEXF = list(
      description = "Biological sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Screened on baseline and drug-effect parameters by the stepwise covariate model and not retained for dTT (Mitchell 2022 Methods, Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 324L,
    n_observations = 2348L,
    n_studies = 5L,
    age_range = "birth to <18 years (median 13.6 years; youngest group median 0.2 years)",
    weight_range = "3.7-132 kg",
    sex_female_pct = NA_real_,
    race_ethnicity = "Predominantly Caucasian; few Asian and Black patients (Mitchell 2022 Results; exact proportions not tabulated).",
    disease_state = "Children with venous thromboembolism treated with oral dabigatran etexilate (capsules, pellets, or oral solution) under an age- and weight-based dosing algorithm.",
    dose_range = "Age- and weight-based dabigatran etexilate dosing algorithm (DIVERSITY first dose 1.71 mg/kg [80% of the weight-adjusted adult dose] then 2.14 mg/kg); one dose adjustment allowed if the plasma concentration was <50 or >=250 ng/mL.",
    regions = "Five pediatric trials (NCT02223260, NCT01083732, NCT00844415, DIVERSITY/NCT01895777, NCT02197416), conducted August 2009 to November 2019.",
    notes = paste(
      "The dTT analysis comprised 2,348 dTT measurements from 324 children",
      "(Mitchell 2022 Table 1). The model refines the prior Maas et al. 2013",
      "(reference 16) pediatric linear dTT model. Fit in NONMEM 7.3.0. The",
      "observed baseline dTT was similar between children and adults (32.1 vs.",
      "31.9 s) and showed the least unexplained and between-patient variability",
      "of the three assays. Age group median baseline dTT: 0 to <6 mo 31.8 s,",
      "6 mo to <2 y 32.0 s, 2 to <12 y 32.2 s, 12 to <18 y 32.3 s (Table 2)."
    )
  )

  ini({
    # -------------------------------------------------------------------
    # Pediatric dTT linear model (Mitchell 2022 Supplementary Table S2,
    # Figure 3 'dTT fold increase'):
    #
    #   dTT = baseline * (1 + slope * C)
    #
    # with C = total dabigatran plasma concentration (ng/mL) and slope the
    # fractional change per ng/mL (0.0037 = 0.37% per ng/mL). Confirmed
    # against Figure 3: at C = 600 ng/mL the children's curve reaches
    # 1 + 0.0037 * 600 = 3.22, as plotted. No age effect for dTT.
    # -------------------------------------------------------------------
    lrbase <- log(32.1)
    label("Log baseline dTT (s)") # Table S2 'Baseline, s' 32.1 (RSE 0.600%)
    lslope <- log(0.0037)
    label("Log fractional dTT slope per ng/mL dabigatran (1/(ng/mL))") # Table S2 'Slope, ng/mL^-1' 0.0037 (RSE 2.46%)

    # -------------------------------------------------------------------
    # Inter-individual variability (Mitchell 2022 Supplementary Table S2),
    # omega block between baseline and slope. omega^2 = log(1 + CV^2),
    # covariance = corr * omega_baseline * omega_slope:
    #   baseline CV 0.067 -> omega^2 = log(1 + 0.067^2) = 0.004479
    #   slope    CV 0.301 -> omega^2 = log(1 + 0.301^2) = 0.086733
    #   corr -0.646        -> cov = -0.646 * 0.066925 * 0.294505 = -0.012733
    # -------------------------------------------------------------------
    etalrbase + etalslope ~ c(
      0.004479, # Table S2 'IIV baseline, CV' 0.067 (RSE 14.9%)
      -0.012733, # Table S2 'Correlation' -0.646 (RSE 20.6%)
      0.086733 # Table S2 'IIV slope, CV' 0.301 (RSE 15.5%)
    )

    # -------------------------------------------------------------------
    # Residual error: proportional on dTT (Mitchell 2022 Supplementary
    # Table S2 'Prop RUV, CV' 0.107).
    # -------------------------------------------------------------------
    propSd <- 0.107
    label("Proportional residual error on dTT (fraction)") # Table S2 'Prop RUV, CV' 0.107 (RSE 5.71%)
  })

  model({
    # 1. Total dabigatran plasma concentration (ng/mL), supplied by the
    #    user. Direct effect (no effect compartment).
    conc <- CP_DABIGATRAN_NGML

    # 2. Typical-value parameters (no age covariate for dTT).
    rbase <- exp(lrbase + etalrbase)
    slope <- exp(lslope + etalslope)

    # 3. dTT linear fold-increase from baseline (Supplementary Table S2).
    dTT <- rbase * (1 + slope * conc)
    dTT ~ prop(propSd)
  })
}
