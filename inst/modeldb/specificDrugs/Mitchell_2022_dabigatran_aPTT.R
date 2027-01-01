Mitchell_2022_dabigatran_aPTT <- function() {
  description <- paste(
    "Pediatric direct concentration-effect pharmacodynamic model relating",
    "total dabigatran plasma concentration (after alkaline cleavage of the",
    "acyl-glucuronide) to the activated partial thromboplastin time (aPTT)",
    "in children treated for venous thromboembolism (Mitchell 2022,",
    "combined data from five pediatric trials). aPTT rises nonlinearly with",
    "dabigatran concentration via an Emax fold-increase from baseline",
    "(Supplementary Table S2, Figure 3). The mean baseline aPTT is higher",
    "in children younger than an estimated 5.8-month breakpoint. Covariate",
    "screening (sex, age) by a stepwise covariate model retained only the",
    "baseline age step; sex was not retained. Only this PD layer is",
    "reproduced: the paper develops no PK model and drives the response",
    "with observed total dabigatran plasma concentration, supplied here by",
    "the user as the time-varying covariate CP_DABIGATRAN_NGML (ng/mL,",
    "e.g. the Cc output of a dabigatran popPK model such as",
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
    "(final aPTT model).",
    sep = " "
  )
  vignette <- "Mitchell_2022_dabigatran"

  paper_specific_etas <- c("etalemax")

  paper_specific_parameters <- c(
    "dlbase"
  )

  units <- list(
    time = "h",
    dosing = "(not applicable; total dabigatran plasma concentration is supplied as the CP_DABIGATRAN_NGML covariate, not as a dose record)",
    concentration = "ng/mL (total dabigatran via CP_DABIGATRAN_NGML); the PD output aPTT is in seconds"
  )

  covariateData <- list(
    CP_DABIGATRAN_NGML = list(
      description = "Instantaneous total dabigatran plasma concentration (parent plus acyl-glucuronide after alkaline cleavage), ng/mL, supplied as the time-varying driver of the Emax aPTT equation",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Mitchell 2022 Methods ('plasma concentrations of total dabigatran",
        "[after alkaline cleavage of glucuronide conjugates] were obtained by",
        "HPLC tandem mass spectrometry'). This is TOTAL (not unbound) dabigatran",
        "and the unit is ng/mL, so it is distinct from CONC_DABIGATRAN_UNBOUND_UM (the",
        "unbound sum dabigatran in umol/L used by Fuhr_2020_dabigatran.R). In the",
        "source the concentration is the observed assay value; downstream users",
        "supply it from a dabigatran popPK model (e.g. the Cc of",
        "Yang_2024_dabigatran.R or Liesenfeld_2013_dabigatran.R) or from measured",
        "total concentrations. Set to 0 at baseline / pre-dose, which returns aPTT",
        "to its baseline value."
      ),
      source_name = "total dabigatran plasma concentration (Mitchell 2022 Methods; Figure 3 x-axis 'Dabigatran concentration (ng/mL)')"
    ),
    AGE = list(
      description = "Age at the observation (years); drives the baseline aPTT step at the estimated 5.8-month breakpoint",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Mitchell 2022 Supplement: age in months was used in the final model;",
        "the baseline step applies below an estimated breakpoint of 5.8 months",
        "(= 5.8/12 = 0.483 years). Mean baseline aPTT was 44.8 s for children",
        "younger than 5.8 months versus 36.1 s for older children (a 1.24-fold",
        "increase; Supplementary Table S2). Time-varying: the supplement states",
        "time-dependent covariates (body weight, age) used the actual value at",
        "the time of the observation."
      ),
      source_name = "Age, y / Age, mo (Mitchell 2022 Tables 1-2, Supplementary Table S2)"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Screened on baseline and drug-effect parameters by the stepwise covariate model and not retained for aPTT (Mitchell 2022 Methods, Results; Supplementary Table S2 reports no sex effect)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 358L,
    n_observations = 2925L,
    n_studies = 5L,
    age_range = "birth to <18 years (median 14.5 years; youngest group median 0.2 years)",
    weight_range = "3.7-132 kg",
    sex_female_pct = NA_real_,
    race_ethnicity = "Predominantly Caucasian; few Asian and Black patients (Mitchell 2022 Results; exact proportions not tabulated).",
    disease_state = "Children with venous thromboembolism treated with oral dabigatran etexilate (capsules, pellets, or oral solution) under an age- and weight-based dosing algorithm.",
    dose_range = "Age- and weight-based dabigatran etexilate dosing algorithm (DIVERSITY first dose 1.71 mg/kg [80% of the weight-adjusted adult dose] then 2.14 mg/kg); one dose adjustment allowed if the plasma concentration was <50 or >=250 ng/mL.",
    regions = "Five pediatric trials (NCT02223260, NCT01083732, NCT00844415, DIVERSITY/NCT01895777, NCT02197416), conducted August 2009 to November 2019.",
    notes = paste(
      "The aPTT analysis comprised 2,925 aPTT measurements from 358 children",
      "(Mitchell 2022 Table 1). The model refines the prior Maas et al. 2013",
      "(reference 16) pediatric Emax aPTT model. Fit in NONMEM 7.3.0. Age group",
      "medians: 0 to <6 mo (median 0.2 y, baseline aPTT 41.1 s), 6 mo to <2 y",
      "(34.6 s), 2 to <12 y (34.6 s), 12 to <18 y (34.2 s) (Table 2). The paper",
      "also reports adult comparator predictions (Maas et al. 2013) but only the",
      "pediatric model parameters are extracted here."
    )
  )

  ini({
    # -------------------------------------------------------------------
    # Pediatric aPTT Emax model (Mitchell 2022 Supplementary Table S2,
    # Figure 3 'aPTT fold increase'):
    #
    #   aPTT = baseline * (1 + Emax * C / (EC50 + C))
    #
    # with C = total dabigatran plasma concentration (ng/mL). The
    # fold-increase form is confirmed against Figure 3: at C = 600 ng/mL
    # the children's curve reaches 1 + 2.02 * 600/(368+600) = 2.25, as
    # plotted. 'baseline' is 36.1 s for age >= 5.8 months and 44.8 s for
    # age < 5.8 months.
    # -------------------------------------------------------------------
    lrbase <- log(36.1)
    label("Log baseline aPTT for age >= 5.8 months (s)") # Table S2 'Baseline, s' 36.1 (RSE 1.64%)
    dlbase <- log(44.8 / 36.1)
    label("Log fold increase in baseline aPTT for age < 5.8 months (unitless)") # Table S2 'Baseline < 5.8 mo, s' 44.8 (RSE 6.85%) vs 36.1
    lec50 <- log(368)
    label("Log EC50 of the aPTT Emax effect (ng/mL)") # Table S2 'EC50, ng/mL' 368 (RSE 16.1%)
    lemax <- log(2.02)
    label("Log Emax fold increase in aPTT at infinite dabigatran concentration (unitless)") # Table S2 'Emax' 2.02 (RSE 12.7%)

    # -------------------------------------------------------------------
    # Inter-individual variability (Mitchell 2022 Supplementary Table S2),
    # omega block between baseline and Emax. The table reports IIV as CV
    # on the approximate SD scale and the correlation as an omega block;
    # variances on the internal log scale use omega^2 = log(1 + CV^2) and
    # covariance = corr * omega_baseline * omega_Emax:
    #   baseline CV 0.285 -> omega^2 = log(1 + 0.285^2) = 0.078115
    #   Emax     CV 0.749 -> omega^2 = log(1 + 0.749^2) = 0.445316
    #   corr -0.722        -> cov = -0.722 * 0.279490 * 0.667320 = -0.134661
    # -------------------------------------------------------------------
    etalrbase + etalemax ~ c(
      0.078115, # Table S2 'IIV baseline, CV' 0.285 (RSE 13.7%)
      -0.134661, # Table S2 'Correlation' -0.722 (RSE 20.5%)
      0.445316 # Table S2 'IIV Emax, CV' 0.749 (RSE 17.4%)
    )

    # -------------------------------------------------------------------
    # Residual error: proportional on aPTT (Mitchell 2022 Supplementary
    # Table S2 'Prop RUV, CV' 0.178).
    # -------------------------------------------------------------------
    propSd <- 0.178
    label("Proportional residual error on aPTT (fraction)") # Table S2 'Prop RUV, CV' 0.178 (RSE 5.25%)
  })

  model({
    # 1. Total dabigatran plasma concentration (ng/mL), supplied by the
    #    user. The effect is direct (no effect compartment): Mitchell 2022
    #    relates the coagulation assay to the instantaneous concentration.
    conc <- CP_DABIGATRAN_NGML

    # 2. Baseline aPTT with the age < 5.8-month step (5.8/12 = 0.483 y).
    #    The infant indicator adds dlbase on the log scale, giving
    #    36.1 * (44.8/36.1) = 44.8 s for infants.
    infant <- (AGE < 5.8 / 12)
    rbase <- exp(lrbase + infant * dlbase + etalrbase)

    # 3. Emax effect parameters (EC50 has no reported IIV).
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50)

    # 4. aPTT fold-increase from baseline (Supplementary Table S2).
    aPTT <- rbase * (1 + emax * conc / (ec50 + conc))
    aPTT ~ prop(propSd)
  })
}
