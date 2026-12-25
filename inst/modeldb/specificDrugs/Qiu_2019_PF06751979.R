Qiu_2019_PF06751979 <- function() {
  description <- paste(
    "Joint indirect-response population PD model of cerebrospinal fluid (CSF)",
    "amyloid-beta 1-40 (Abeta1-40) and amyloid-beta 1-42 (Abeta1-42) inhibition",
    "by the selective oral BACE1 inhibitor PF-06751979 in healthy adults",
    "(Qiu 2019). Production of both CSF Abeta species is inhibited via a shared",
    "hyperbolic Imax function of PF-06751979 plasma concentration, with turnover",
    "rate constants taken from Ahn et al. (2019/2020; modellib('Ahn_2020_PF06648671')).",
    "PD-only model: Qiu 2019 did not publish the stage-1 two-compartment PK",
    "parameter estimates, so PF-06751979 plasma concentration is supplied",
    "externally via CP_PF06751979_NGML (ng/mL), and CSF states are normalized",
    "to unit baseline (1.0 = baseline) because raw baseline pg/mL values were",
    "not published.",
    sep = " "
  )
  reference <- paste(
    "Qiu R, Ahn JE, Alexander R, Brodney MA, He P, Leurent C, Mancuso J,",
    "Margolin RA, Tankisheva E, Chen D (2019). Safety, Tolerability,",
    "Pharmacokinetics, and Pharmacodynamic Effects of PF-06751979, a Potent",
    "and Selective Oral BACE1 Inhibitor: Results from Phase I Studies in",
    "Healthy Adults and Healthy Older Subjects. J Alzheimers Dis",
    "71(2):581-595. doi:10.3233/JAD-190228.",
    "CSF Abeta turnover rate constants taken from Ahn et al. (2020)",
    "Clin Pharmacol Ther 107(1):211-220; see modellib('Ahn_2020_PF06648671').",
    sep = " "
  )
  vignette <- "Qiu_2019_PF06751979"

  # CSF amyloid-beta turnover states, matching Ahn_2020_PF06648671.R.
  paper_specific_compartments <- c(
    "abeta40_csf",
    "abeta42_csf"
  )

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by external PF-06751979 plasma concentration covariate)",
    concentration = "ng/mL"
  )

  compartmentData <- list(
    abeta40_csf = list(
      analyte = "amyloid-beta 1-40",
      units = "fraction of baseline",
      specimen = "CSF",
      verified = TRUE
    ),
    abeta42_csf = list(
      analyte = "amyloid-beta 1-42",
      units = "fraction of baseline",
      specimen = "CSF",
      verified = TRUE
    )
  )

  covariateData <- list(
    CP_PF06751979_NGML = list(
      description = "Instantaneous PF-06751979 plasma concentration driving inhibition of CSF Abeta1-40 and Abeta1-42 production",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying covariate supplied externally because Qiu 2019 did not",
        "publish the stage-1 two-compartment population PK parameter estimates",
        "(only NCA summaries in Table 4). Set to 0 for drug-free / placebo",
        "records. In Table 4 (healthy adults, Day 14 MAD), geometric mean",
        "Cmax/Cmin/Cavg were 245.7/120.4/176.5 ng/mL at 50 mg QD,",
        "837.6/390.3/582.9 ng/mL at 125 mg QD, and 1869/868.5/1227.9 ng/mL",
        "at 275 mg QD."
      ),
      source_name = "PF-06751979 plasma concentration"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 100L,
    n_subjects_csf_pd = 38L,
    n_studies = 2L,
    age_range = "18-75 years (Parts A-B healthy adults: 18-55 years; Part C healthy older subjects: 62-75 years)",
    bmi_range = "18.3-30.9 kg/m2 (Table 2; body weight not tabulated separately)",
    sex_female_pct = 13.0,
    race_ethnicity = c(White = 62.0, Black = 22.0, Asian = 14.0, Other = 2.0),
    disease_state = "Healthy adults and healthy older subjects (Phase I studies B8271001 and B8271004)",
    dose_range = "3-540 mg oral single dose (Part A); 5-275 mg oral QD for 14 days in healthy adults (Part B; CSF lumbar puncture in 50, 125, and 275 mg QD and placebo cohorts); 50 or 125 mg oral QD for 14 days in healthy older subjects (Part C)",
    regions = "United States (Glendale, CA; B8271001) and Belgium (Brussels; B8271004)",
    notes = paste(
      "Demographics from Table 2 and Results 'Subjects' across the two",
      "studies pooled for PK/PD modeling (B8271001 NCT02509117 and B8271004",
      "NCT02793232; 101 randomized, 100 treated: 16 Part A male healthy",
      "adults, 60 Part B male healthy adults, 24 Part C healthy older",
      "subjects [11 male, 13 female]). CSF Abeta1-40 and Abeta1-42 lumbar",
      "punctures were collected at baseline (Day 0 or Day -3) and 24 h after",
      "the Day 14 dose (Day 15) in Part B male healthy adults only (Table 5:",
      "n = 38 total: pooled placebo n = 10, 50 mg QD n = 8, 125 mg QD n = 12,",
      "275 mg QD n = 8). Study B8271007 (n = 12, midazolam DDI) was not part",
      "of the CSF PK/PD model."
    )
  )

  ini({
    # Normalized CSF Abeta baselines: raw pg/mL baseline estimates are not
    # reported in Qiu 2019 (Table 5, Fig. 1, and Fig. S2 report percent change
    # from baseline). Anchoring rbase = 1 yields fractional remaining Abeta
    # (1.0 at baseline; (abeta - 1) * 100 = percent change from baseline).
    lrbase_abeta40 <- fixed(log(1))
    label("Normalized baseline CSF Abeta1-40; raw baseline not published (unitless)") # Anchor = 1; raw baseline not reported in Qiu 2019
    lrbase_abeta42 <- fixed(log(1))
    label("Normalized baseline CSF Abeta1-42; raw baseline not published (unitless)") # Anchor = 1; raw baseline not reported in Qiu 2019

    # CSF Abeta first-order turnover rate constants, taken from Ahn et al.
    # (2019/2020, Ref. 25) and held constant during NONMEM 7.3 PPP&D fitting.
    lkout_abeta40 <- fixed(log(0.084))
    label("First-order turnover rate constant of CSF Abeta1-40, taken from Ahn 2019 (1/h)") # Methods 'PK/PD modeling for CSF Abeta1-40 and Abeta1-42': 'fixed to 0.084/h for Abeta1-40'
    lkout_abeta42 <- fixed(log(0.12))
    label("First-order turnover rate constant of CSF Abeta1-42, taken from Ahn 2019 (1/h)") # Methods 'PK/PD modeling for CSF Abeta1-40 and Abeta1-42': 'and 0.12/h for Abeta1-42'

    # Shared inhibitory drug-effect parameters estimated simultaneously across
    # CSF Abeta1-40 and Abeta1-42 (NONMEM 7.3, PPP&D approach).
    limax <- log(0.984)
    label("Maximum fractional inhibition of CSF Abeta1-40 and Abeta1-42 production, Imax (fraction)") # Results 'PK/PD modelling for CSF Abeta1-40 and Abeta1-42': 'Imax of 0.984 (relative standard error [RSE], 1.71%)'
    lic50 <- log(63.7)
    label("Plasma PF-06751979 concentration for half-maximal inhibition of CSF Abeta production, IC50 (ng/mL)") # Results 'PK/PD modelling for CSF Abeta1-40 and Abeta1-42': 'IC50 of 63.7 ng/mL (RSE, 20.3%)'

    # PD IIV (including baseline correlation between Abeta1-40 and Abeta1-42)
    # and PD residual error were not reported in Qiu 2019. No IIV is invented;
    # residual SDs are held at zero for deterministic typical-value predictions.
    propSd_abeta40_csf <- fixed(0)
    label("Proportional residual error on CSF Abeta1-40; not published (fraction)") # not reported in Qiu 2019
    propSd_abeta42_csf <- fixed(0)
    label("Proportional residual error on CSF Abeta1-42; not published (fraction)") # not reported in Qiu 2019
  })

  model({
    rbase_abeta40 <- exp(lrbase_abeta40)
    rbase_abeta42 <- exp(lrbase_abeta42)
    kout_abeta40 <- exp(lkout_abeta40)
    kout_abeta42 <- exp(lkout_abeta42)
    kin_abeta40 <- kout_abeta40 * rbase_abeta40
    kin_abeta42 <- kout_abeta42 * rbase_abeta42
    imax <- exp(limax)
    ic50 <- exp(lic50)

    # Shared hyperbolic inhibition of CSF Abeta production by plasma PF-06751979
    cp <- max(CP_PF06751979_NGML, 0)
    inh <- imax * cp / (ic50 + cp)

    # Type I indirect-response ODEs (inhibition of zero-order production)
    d/dt(abeta40_csf) <- kin_abeta40 * (1 - inh) - kout_abeta40 * abeta40_csf
    d/dt(abeta42_csf) <- kin_abeta42 * (1 - inh) - kout_abeta42 * abeta42_csf
    abeta40_csf(0) <- rbase_abeta40
    abeta42_csf(0) <- rbase_abeta42

    abeta40_csf ~ prop(propSd_abeta40_csf)
    abeta42_csf ~ prop(propSd_abeta42_csf)
  })
}
