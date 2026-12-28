Markovic_2024_vedolizumab <- function() {
  description <- paste(
    "Two-compartment linear population PK model for vedolizumab (humanised",
    "anti-alpha4-beta7 integrin IgG1 monoclonal antibody) in adult patients with",
    "ulcerative colitis or Crohn's disease receiving real-world intravenous",
    "induction and maintenance therapy, with prior anti-TNF-alpha therapy",
    "increasing clearance (Markovic 2024)."
  )
  reference <- paste(
    "Markovic S, Kralj D, Svorcan P, Knezevic Ivanovski T, Odanovic O,",
    "Obradovic S, Homsek A, Jovanovic M, Savic R, Vucicevic KM. Vedolizumab",
    "Clearance as a Surrogate Marker for Remission in Inflammatory Bowel",
    "Disease Patients: Insights from Real-World Pharmacokinetics.",
    "Pharmaceutics. 2024;16(12):1629. doi:10.3390/pharmaceutics16121629",
    "(PMID 39771608; PMCID PMC11677246). Informative NONMEM $PRIOR priors for",
    "Vc, Q, Vp, and IIV on Vc were drawn from Rosario et al. (2015); see",
    "modellib('Rosario_2015_vedolizumab')."
  )
  vignette <- "Markovic_2024_vedolizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "vedolizumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "vedolizumab",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    PRIOR_TNF = list(
      description = "Prior anti-TNF-alpha therapy indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no prior anti-TNF-alpha therapy)",
      notes = paste(
        "Time-constant. Fractional multiplicative effect on CL:",
        "TVCL = 0.159 * (1 + 0.264 * PRIOR_TNF) (Markovic 2024 Equation 1 and",
        "Table 2). Patients with a history of anti-TNF-alpha therapy (44/106,",
        "41.5%) exhibited a 26.4% higher clearance on average."
      ),
      source_name = "ATNF"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in automated stepwise covariate modelling (SCM; Methods 2.4) but not retained in the final model.",
      source_name = "Age"
    ),
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in automated stepwise covariate modelling (SCM; Methods 2.4) but not retained in the final model.",
      source_name = "Body weight"
    ),
    IBD_CD = list(
      description = "IBD diagnosis indicator (Crohn's disease vs ulcerative colitis)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ulcerative colitis)",
      notes = "Evaluated in covariate analysis (Results); no statistically significant difference in vedolizumab CL between UC and CD patients.",
      source_name = "IBD diagnosis"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 106L,
    n_studies = 1L,
    age_range = "21-78 years",
    age_mean = "49.76 years (SD 17.43)",
    weight_range = "44-110 kg",
    weight_mean = "71.94 kg (SD 12.76)",
    sex_female_pct = 48.1,
    disease_state = "Adult inflammatory bowel disease: ulcerative colitis (N = 62, 58.5%) and Crohn's disease (N = 44, 41.5%)",
    dose_range = "300 mg 30-min IV infusion at weeks 0, 2, and 6 (induction), followed by 300 mg every 4 (n = 56), 6 (n = 14), or 8 (n = 36) weeks (maintenance)",
    regions = "Serbia (University Medical Center Zvezdara, Belgrade)",
    prior_tnf_pct = 41.5,
    concomitant_immunomodulators_pct = 81.1,
    albumin_mean = "39.77 g/L (SD 5.92; range 26-52; N-Miss = 42)",
    notes = paste(
      "Single-centre retrospective real-world TDM cohort (Oct 2021-Aug 2022);",
      "114 trough vedolizumab serum samples across 106 adult IBD patients",
      "(mean 1.08 samples/patient). Demographics and baseline labs from Table 1;",
      "disease phenotypes from Table S1. Note minor internal count typos in",
      "source prose (Abstract states 61 UC / 45 CD and 116 samples; Results",
      "text states 62 UC / 45 CD); Table 1 and Table S1 consistently report",
      "N = 106 (62 UC, 44 CD)."
    )
  )

  ini({
    # Structural PK parameters -- Markovic 2024 Table 2 (NONMEM 7.5 with $PRIOR
    # from Rosario 2015 for Vc, Q, Vp, and IIV on Vc; non-linear elimination
    # omitted because it did not improve model fit).
    lcl <- log(0.159)
    label("Typical clearance for anti-TNF-naive patients (L/day)") # Table 2, row 'CL (L/day)' = 0.159 (RSE 4.8%; bootstrap median 0.160, 95% CI 0.143-0.177)
    lvc <- log(3.19)
    label("Central volume of distribution (L)") # Table 2, row 'Vc (L)' = 3.19 (RSE 1%; bootstrap median 3.19, 95% CI 3.191-3.192; informative $PRIOR from Rosario 2015)
    lq <- log(0.120)
    label("Intercompartmental clearance (L/day)") # Table 2, row 'Q (L/day)' = 0.120 (RSE 3.8%; bootstrap median 0.120, 95% CI 0.119-0.120; informative $PRIOR from Rosario 2015)
    lvp <- log(1.66)
    label("Peripheral volume of distribution (L)") # Table 2, row 'Vp (L)' = 1.66 (RSE 1.8%; bootstrap median 1.66, 95% CI 1.65-1.66; informative $PRIOR from Rosario 2015)

    # Covariate effect on CL -- Equation (1) and Table 2.
    cov_prior_tnf_cl <- 0.264
    label("Fractional increase in clearance for prior anti-TNF-alpha therapy (unitless)") # Table 2, row 'ATNF' = 0.264 (RSE 28.3%; bootstrap median 0.263, 95% CI 0.105-0.453); Equation (1)

    # Interindividual variability -- Table 2 (%CV converted via omega^2 = log(CV^2 + 1)).
    etalcl ~ 0.026541 # Table 2, row 'IIVCL (%)' = 16.4 (RSE 25.3%; bootstrap median 15.9, 95% CI 7.91-32.3); log(0.164^2 + 1) = 0.026541
    etalvc ~ 0.035098 # Table 2, row 'IIVVc (%)' = 18.9 (RSE 2.8%; bootstrap median 18.9, 95% CI 18.9-18.9; informative $PRIOR from Rosario 2015); log(0.189^2 + 1) = 0.035098

    # Residual error -- Table 2 (proportional error SD on fraction scale).
    propSd <- 0.458
    label("Proportional residual error (fraction)") # Table 2, row 'Proportional residual error' = 0.458 (RSE 11.1%; bootstrap median 0.453, 95% CI 0.226-0.520)
  })

  model({
    # Individual PK parameters (Equation 1: TVCL = 0.159 * (1 + 0.264 * ATNF)).
    cl <- exp(lcl + etalcl) * (1 + cov_prior_tnf_cl * PRIOR_TNF)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    # Micro-constants.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment linear ODEs (30-min IV infusion into central).
    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Observation and proportional residual error.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
