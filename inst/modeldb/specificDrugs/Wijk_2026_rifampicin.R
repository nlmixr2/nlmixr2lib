Wijk_2026_rifampicin <- function() {
  description <- "Empirical exponential longitudinal time-to-positivity (TTP) exposure-response model for the first 12 weeks of standard weight-based first-line treatment (rifampicin, isoniazid, pyrazinamide, ethambutol) in South African adults and adolescents with drug-susceptible pulmonary tuberculosis. MGIT liquid-culture TTP (days) rises exponentially from a baseline B0TTP at a first-order rate kTTP, TTP = B0TTP * exp(kTTP * time). Baseline sputum acid-fast-bacillus smear grade (1+, 2+/3+ vs none/scanty) and lung cavitation lower B0TTP; lung cavitation and older age slow kTTP and a higher steady-state rifampicin plasma AUC0-24 speeds it (linear on log2 AUC). Exponential IIV on B0TTP and kTTP; proportional residual error; TTP above 42 days is censored (upper limit of quantification). A $PRED regression on time with no differential equations and no dosing events; rifampicin exposure enters as a per-subject covariate."
  reference <- paste(
    "Wijk M, Denti P, Gausi K, Myers B, Carney T, White LF, Theron D,",
    "Parry CDH, Horsburgh CR, Rawoot N, Warren RM, Court R, Kulkarni SG,",
    "Farhat MR, Buys C, Malatesta S, Weber SE, Kulkarni S, McIlleron H,",
    "Jacobson KR, Kloprogge F. Insights into the Role of Rifampicin Exposure",
    "and Clinical Baseline Covariates on the Response to Pulmonary",
    "Tuberculosis Treatment. Clin Infect Dis. 2026;82(5):e1014-e1022.",
    "doi:10.1093/cid/ciaf586.",
    "Structure from Equation 1 and the NONMEM $PRED code of Supplementary H;",
    "final estimates from the Supplementary H $THETA / $OMEGA blocks, which",
    "agree with Table 2. Rifampicin AUC0-24 was derived from the companion",
    "popPK model: Wijk M et al. J Antimicrob Chemother. 2024;79(8):2022-2030.",
    "doi:10.1093/jac/dkae206 (modellib('Wijk_2024_rifampicin')).",
    sep = " "
  )
  vignette <- "Wijk_2026_rifampicin"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "day (ttp, MGIT time to positivity); no drug concentration"
  )

  # No d/dt() states: ttp is the algebraic prediction (canonical output in
  # data-raw/registers/compartments/).

  covariateData <- list(
    SPUTUM_SMEAR_1PLUS = list(
      description = "Baseline sputum acid-fast-bacillus smear grade 1+ (1 = 1+, 0 = none, scanty, 2+ or 3+)",
      units = "(binary)",
      type = "binary",
      reference_category = "0; family reference level is a negative or scanty smear (SPUTUM_SMEAR_1PLUS = 0 and SPUTUM_SMEAR_GE2PLUS = 0)",
      notes = "Ziehl-Neelsen grade of the baseline sputum sample. Supplementary H codes SMEAR_GRADE 0 = none or scanty, 1 = 1+, 2 = 2+, 3 = 3+; SPUTUM_SMEAR_1PLUS = as.integer(SMEAR_GRADE == 1). 75 of 402 participants (19%) were 1+ (Table 1).",
      source_name = "SMEAR_GRADE"
    ),
    SPUTUM_SMEAR_GE2PLUS = list(
      description = "Baseline sputum acid-fast-bacillus smear grade 2+ or 3+ (1 = 2+ or 3+, 0 = none, scanty or 1+)",
      units = "(binary)",
      type = "binary",
      reference_category = "0; family reference level is a negative or scanty smear (SPUTUM_SMEAR_1PLUS = 0 and SPUTUM_SMEAR_GE2PLUS = 0)",
      notes = "SPUTUM_SMEAR_GE2PLUS = as.integer(SMEAR_GRADE %in% c(2, 3)). Grades 2+ and 3+ share one effect because their B0TTP reductions were similar (Supplementary E). 167 of 402 participants (42%) were 2+ or 3+ (Table 1).",
      source_name = "SMEAR_GRADE"
    ),
    LUNG_CAVITY = list(
      description = "Cavitation on the baseline chest radiograph (1 = present, 0 = absent)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no cavitation)",
      notes = "Present in 268, absent in 99, inconclusive in 9 and missing in 26 of 402 participants (Table 1). In the source fit a NONMEM $MIX mixture model assigned cavitation status to the participants with missing data, with the probability of cavitation fixed to 0.51 for a negative or scanty smear and 0.86 for a 1+, 2+ or 3+ smear (Supplementary E and H, $THETA(13) and $THETA(14)). That imputation is a data-handling device and is not part of this model, which takes the observed status. Supplementary H estimates separate typical B0TTP and kTTP for each cavitation level ($THETA(1)/$THETA(5) and $THETA(2)/$THETA(6)); the effects here are the exact ratios of those estimates (-18.43% and -33.50%), which Table 2 rounds to -18.7% and -33.2%.",
      source_name = "CAVITATION"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "year",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect on kTTP centred at 38 years, the cohort median used in Supplementary H (Table 1 reports median 37, IQR 26-48). Eligibility was age >= 15 years.",
      source_name = "AGE"
    ),
    AUC_RIF = list(
      description = "Steady-state rifampicin plasma AUC0-24",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Steady-state (induced) AUC over 24 h, 4-8 weeks into treatment, from the empirical Bayes estimates of the companion popPK model (modellib('Wijk_2024_rifampicin')) in the 104 participants without HIV who had pharmacokinetic sampling, and predicted from dose and covariates with that model for everyone else. Enters as log2(AUC_RIF) centred at 4.61 (2^4.61 = 24.4 mg*h/L; the text gives the median as 25 mg*h/L and Table 1 as 24.1 mg*h/L). Supplied as the precomputed column RIF_AUC_LOG2 in the source dataset.",
      source_name = "RIF_AUC_LOG2"
    )
  )

  covariatesDataExcluded <- list(
    PLI = list(
      description = "Percent of lung involved on the baseline chest radiograph",
      units = "%",
      type = "continuous",
      notes = "Significant on both B0TTP and kTTP in univariate testing (Supplementary Table S1) but replaced by lung cavitation, which lowered the objective function more; no final estimate is reported."
    ),
    HIV_POS = list(
      description = "HIV infection (1 = positive)",
      units = "(binary)",
      type = "binary",
      notes = "Tested on B0TTP and kTTP; not significant (Results)."
    ),
    SEXF = list(
      description = "Biological sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Tested on B0TTP and kTTP; not significant (Results)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Tested on B0TTP and kTTP; not significant (Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 402L,
    n_studies = 1L,
    age_range = "15 years and older; median 37 (IQR 26-48) years (Table 1)",
    weight_range = "median 47.3 (IQR 41.6-53.7) kg; BMI median 17.7 (IQR 16.2-19.4) kg/m^2 (Table 1)",
    sex_female_pct = 40,
    race_ethnicity = NULL,
    disease_state = "Drug-susceptible (rifampicin-susceptible by Xpert) pulmonary tuberculosis, starting treatment; 27% living with HIV; lung cavitation in 67%; baseline smear none 27%, scanty 13%, 1+ 19%, 2+ 15%, 3+ 26% (Table 1).",
    dose_range = "WHO weight-based first-line therapy: 2 months rifampicin, isoniazid, pyrazinamide and ethambutol, then 4 months rifampicin and isoniazid, directly observed 5 days a week. Steady-state rifampicin AUC0-24 median 24.1 (IQR 18.6-30.9) mg*h/L (Table 1).",
    regions = "Worcester, Western Cape, South Africa",
    notes = "Tuberculosis Treatment and Alcohol Use (TRUST) prospective cohort, enrolled May 2017 to March 2024. Weekly sputum MGIT TTP from baseline to week 12; 3348 non-contaminated samples, 57% culture-positive (Results). TTP above 42 days handled as above the upper limit of quantification with the M3 method."
  )

  ini({
    # Supplementary H $THETA / $OMEGA. Time and TTP in days.
    le0 <- log(12.0658); label("B0TTP, baseline TTP without lung cavitation, none/scanty smear (day)") # Supplementary H $THETA(1) 12.0658; Table 2 'B0TTP 12.1 days'
    lkgrow_ttp <- log(0.0555681); label("kTTP, exponential rate of TTP rise without lung cavitation, age 38 y, log2 AUC 4.61 (1/day)") # Supplementary H $THETA(2) 0.0555681 1/day; Table 2 'kTTP 0.389 (1/week)' = 0.0555681 * 7

    cov_lung_cavity_e0 <- -0.184286; label("Lung cavitation on B0TTP, fractional change (unitless)") # Supplementary H $THETA(5)/$THETA(1) - 1 = 9.84224/12.0658 - 1; Table 2 'Effect of lung cavitation on B0TTP -18.7%'
    cov_lung_cavity_kgrow_ttp <- -0.334964; label("Lung cavitation on kTTP, fractional change (unitless)") # Supplementary H $THETA(6)/$THETA(2) - 1 = 0.0369548/0.0555681 - 1; Table 2 'Effect of lung cavitation on kTTP -33.2%'
    cov_age_kgrow_ttp <- -0.0102128; label("Age on kTTP, fractional change per year from 38 years (1/year)") # Supplementary H $THETA(7); Table 2 'Effect of age on kTTP -10.2 %/10 y'
    cov_auc_rif_kgrow_ttp <- 0.15603; label("Rifampicin AUC0-24 on kTTP, fractional change per doubling from log2 AUC 4.61 (unitless)") # Supplementary H $THETA(8); Table 2 'Effect of rifampicin AUC on kTTP +15.6 %/doubling'
    cov_sputum_smear_1plus_e0 <- -0.302469; label("Smear grade 1+ on B0TTP, fractional change (unitless)") # Supplementary H $THETA(9); Table 2 'Effect of smear grade 1+ on B0TTP -30.2%'
    cov_sputum_smear_ge2plus_e0 <- -0.416236; label("Smear grade 2+/3+ on B0TTP, fractional change (unitless)") # Supplementary H $THETA(10); Table 2 'Effect of smear grade 2+/3+ on B0TTP -41.6%'

    # IIV, variances on the log scale (Table 2 reports sqrt(omega2) as %CV).
    etale0 ~ 0.057891 # Supplementary H $OMEGA 1 'BSVBL' 0.057891; Table 2 'BSV in B0TTP 24.1 %CV' = sqrt(0.057891)
    etalkgrow_ttp ~ 0.291819 # Supplementary H $OMEGA 2 'BSVSLOPE' 0.291819; Table 2 'BSV in kTTP 54.0 %CV' = sqrt(0.291819)

    propSd <- 0.288261; label("Proportional residual error (fraction)") # Supplementary H $THETA(3) 0.288261 with $SIGMA 1 FIX; Table 2 'Proportional error 28.8%'
  })

  model({
    # Supplementary H $PRED: the smear grades are mutually exclusive, so the
    # two indicators share one multiplier, as BL_SMEAR_GRADE does.
    e0 <- exp(le0 + etale0) *
      (1 + cov_lung_cavity_e0 * LUNG_CAVITY) *
      (1 + cov_sputum_smear_1plus_e0 * SPUTUM_SMEAR_1PLUS +
        cov_sputum_smear_ge2plus_e0 * SPUTUM_SMEAR_GE2PLUS)

    # Linear effects on the raw age deviation (years) and on the log2 AUC
    # deviation (doublings); centring values hardcoded in Supplementary H.
    kgrow_ttp <- exp(lkgrow_ttp + etalkgrow_ttp) *
      (1 + cov_lung_cavity_kgrow_ttp * LUNG_CAVITY) *
      (1 + cov_age_kgrow_ttp * (AGE - 38)) *
      (1 + cov_auc_rif_kgrow_ttp * (log(AUC_RIF) / log(2) - 4.61))

    # Equation 1; time is days after the start of treatment.
    ttp <- e0 * exp(kgrow_ttp * time)

    ttp ~ prop(propSd)
  })
}
