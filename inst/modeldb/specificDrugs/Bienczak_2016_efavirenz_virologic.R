Bienczak_2016_efavirenz_virologic <- function() {
  description <- paste(
    "Repeated-measures Cox proportional-hazards exposure-response model for",
    "virological nonsuppression (plasma HIV-1 RNA > 100 copies/mL) in",
    "treatment-naive HIV-infected African children on once-daily efavirenz",
    "in the CHAPAS-3 trial (Bienczak 2016, Table 3 final multivariate",
    "model). The exposure driver is CMID_INTERVAL, the steady-state",
    "efavirenz plasma concentration 12 h after the dose (C12h) predicted from",
    "the empirical Bayes estimates of the companion population PK model",
    "modellib('Bienczak_2016_efavirenz'); it enters on the log2 scale, each",
    "doubling multiplying the hazard by 0.61. The final model also retains a",
    "sex-by-age interaction (age dichotomised at 8 years; reference girls",
    "younger than 8 years) and clinical site (four sites in Uganda and Zambia,",
    "anonymised S1-S4; reference S1). Because the fit is a semiparametric",
    "Cox regression (Andersen-Gill repeated-outcomes framework, Efron ties),",
    "the baseline hazard is unspecified by construction; the model returns",
    "the RELATIVE hazard hr against a girl younger than 8 years at site S1",
    "with C12h = 1 mg/L, not an absolute survivor function. The model is",
    "algebraic and deterministic (no ODE state, no drug input, no IIV, no",
    "residual error). The three univariable models that dichotomise C12h,",
    "C24h and AUC0-24 at their profile-likelihood thresholds are",
    "modellib('Bienczak_2016_efavirenz_virologic_c12h_cutoff'),",
    "modellib('Bienczak_2016_efavirenz_virologic_c24h_cutoff') and",
    "modellib('Bienczak_2016_efavirenz_virologic_auc_cutoff')."
  )
  reference <- paste(
    "Bienczak A, Denti P, Cook A, Wiesner L, Mulenga V, Kityo C, Kekitiinwa A,",
    "Gibb DM, Burger D, Walker AS, McIlleron H.",
    "Plasma Efavirenz Exposure, Sex, and Age Predict Virological Response in",
    "HIV-Infected African Children.",
    "J Acquir Immune Defic Syndr. 2016;73(2):161-168.",
    "doi:10.1097/QAI.0000000000001032.",
    "Hazard ratios from Table 3 ('Final Multivariate Model' column).",
    "The upstream population PK model that generates the exposure covariate is",
    "Bienczak A, Cook A, Wiesner L, et al. Br J Clin Pharmacol.",
    "2016;82(1):185-198, doi:10.1111/bcp.12934; see",
    "modellib('Bienczak_2016_efavirenz').",
    sep = " "
  )
  vignette <- "Bienczak_2016_efavirenz_virologic"
  paper_specific_parameters <- c(
    "age_cut"
  )

  units <- list(
    time = "n/a (semiparametric Cox regression; the baseline hazard and hence the time scale are left unspecified by the method; the source analysis ran each interval from the preceding to the current viral-load measurement, about every 24 weeks from week 36)",
    dosing = "n/a (exposure-response model; efavirenz exposure enters as the CMID_INTERVAL covariate, not as a dose record)",
    concentration = "hr (hazard of virological nonsuppression relative to the reference subject, unitless); not a drug concentration"
  )

  covariateData <- list(
    CMID_INTERVAL = list(
      description = "Steady-state efavirenz plasma concentration 12 h after a once-daily dose (Bienczak 2016 'C12h', the mid-dose concentration).",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "(a) TOTAL efavirenz plasma concentration.",
        "(b) Landmark: 12 h after a once-daily (24 h interval) oral dose at",
        "steady state; one value per paired PK / viral-load visit, applied to",
        "the whole interval from the preceding to the current viral-load",
        "measurement, so the column is time-varying within a child.",
        "(c) Predicted, not measured: computed from the individual empirical",
        "Bayes parameters of the Bienczak 2016 population PK model",
        "(modellib('Bienczak_2016_efavirenz')) at each PK visit (Bienczak 2016",
        "Methods, 'Statistical Analysis').",
        "Enters as log2(CMID_INTERVAL / 1 mg/L); the paper does not state a",
        "centring value, and the choice only fixes which concentration has",
        "hr = 1, not any hazard ratio. Treatment-naive medians (IQR) by",
        "suppression group 1.40 (0.5-2.83) to 2.25 (1.43-4.11) mg/L (Table 1)."
      ),
      source_name = "C12h"
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = 1,
      notes = "Enters only through the sex-by-age interaction (Table 3 'Sex and age (reference girl <8 yrs)'). The paper codes male vs female; SEXF = 1 - male. Girls are the reference category of the interaction, so no sign change is needed: the three non-reference cells are boy < 8 y, girl >= 8 y and boy >= 8 y.",
      source_name = "Sex"
    ),
    AGE = list(
      description = "Current age at the paired PK / viral-load visit",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Current (time-varying) age, dichotomised at 8 years for the sex-by-age interaction (age_cut). The paper selected the interaction on continuous age (P = 0.01) and dichotomised at 8 years by univariable profile likelihood for presentation (Table 3 footnote); the hazard ratios encoded here are those of the dichotomised presentation. The paper writes the groups as '<8 yr' and '>8 yr'; a child aged exactly 8 years is placed in the older group here.",
      source_name = "Current age"
    ),
    STUDY_CHAPAS3_SITE2 = list(
      description = "1 = child enrolled at CHAPAS-3 clinical site S2; 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Site S1 is the reference (all three site indicators 0). The paper anonymises the four CHAPAS-3 sites in Uganda and Zambia as S1-S4 and does not name them.",
      source_name = "Site S2"
    ),
    STUDY_CHAPAS3_SITE3 = list(
      description = "1 = child enrolled at CHAPAS-3 clinical site S3; 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Site S1 is the reference (all three site indicators 0).",
      source_name = "Site S3"
    ),
    STUDY_CHAPAS3_SITE4 = list(
      description = "1 = child enrolled at CHAPAS-3 clinical site S4; 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Site S1 is the reference. S4 is 'the smallest site, which contributed only 5 children' (Bienczak 2016 Results, 'Multivariate Analysis').",
      source_name = "Site S4"
    )
  )

  covariatesDataExcluded <- list(
    WAZ = list(
      description = "Current weight-for-age Z-score",
      units = "(z-score)",
      type = "continuous",
      notes = "Associated with nonsuppression in the univariable analysis (HR 0.66 per unit higher, 95% CI 0.49-0.88, P = 0.005; Table 3) but removed by backward elimination; not in the final model."
    ),
    ADHERENCE_MEMS = list(
      description = "MEMS-cap adherence: proportion of days without a missed dose in the interval between the previous and current measurement (truncated at 0.5)",
      units = "(fraction)",
      type = "continuous",
      notes = "Marginal independent effect when added to the final model (P = 0.065; other effects similar to Table 3); no estimate printed and not retained. Not a registered canonical; recorded here as documentation only."
    ),
    SNP_CYP2B6_METAB = list(
      description = "CYP2B6 516G>T | 983T>C metabolizer status (extensive, intermediate, slow, ultraslow)",
      units = "(categorical)",
      type = "categorical",
      notes = "Added to the final model and not significant (P = 0.27); no estimate printed. Not a registered canonical; recorded here as documentation only. Genotype acts through the exposure covariate via the upstream PK model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 106L,
    n_studies = 1L,
    n_observations = 345L,
    n_events = 38L,
    age_range = "Children 13 years or younger at enrolment; treatment-naive baseline age medians (IQR) 3.5 (3.2-8.5) to 4.3 (3.5-4.7) years across suppression groups (Table 1)",
    weight_range = "Treatment-naive baseline weight medians (IQR) 12.3 (12.0-17.5) to 14.5 (13.5-16.0) kg across suppression groups (Table 1)",
    sex_female_pct = 53.2,
    race_ethnicity = "African (Uganda and Zambia)",
    disease_state = "HIV-1 infection, antiretroviral-therapy-naive at enrolment, starting first-line efavirenz-based combination therapy",
    dose_range = "Once-daily oral efavirenz by WHO weight bands with lamivudine plus abacavir, stavudine or zidovudine (CHAPAS-3)",
    regions = "Four clinical sites in Uganda and Zambia",
    notes = paste(
      "345 paired PK / viral-load samples from 106 treatment-naive children",
      "(of 128 on efavirenz in CHAPAS-3; 14 treatment-experienced children,",
      "5 with < 48 weeks follow-up and 3 with no paired sample excluded).",
      "Viral loads on PK sampling days from week 36 onward (weeks 36, 60, 84,",
      "108 and 132); samples before initial suppression excluded unless the",
      "child never suppressed. Event: viral load > 100 copies/mL. 38",
      "nonsuppressed samples (Table 5 counts). sex_female_pct is 58 of the",
      "109 treatment-naive children in Table 1 (the Cox set excludes 3 of",
      "them). Fitted with R survival (coxph, Efron ties)."
    )
  )

  ini({
    # ==================================================================
    # Bienczak 2016 Table 3, 'Final Multivariate Model':
    #
    #   h_ij(t) = h0(t) * exp( b_c12 * log2(C12h_ij)
    #                          + b_sexage[sex, age group]
    #                          + b_site[site] )
    #
    # Only hazard ratios are printed, so each log hazard ratio is encoded
    # as log(HR). No baseline hazard is encoded (semiparametric Cox), no
    # IIV and no residual error (Andersen-Gill, robust to within-child
    # correlation; no frailty term reported).
    # ==================================================================
    cov_cmid_interval_haz <- log(0.61); label("Log hazard ratio for virological nonsuppression per doubling of steady-state efavirenz C12h (unitless)") # Table 3 Final Multivariate Model, 'C12h (per doubling)': HR 0.61 (95% CI 0.50 to 0.76), P < 0.001

    # Age threshold chosen by univariable profile likelihood for the
    # presentation of the sex-by-age interaction; not estimated in the
    # final model, hence fixed().
    age_cut <- fixed(8); label("Age threshold dichotomising the sex-by-age interaction (year)") # Results 'Multivariate Analysis': 'we dichotomized age at 8 years (based on univariate profile likelihood as for PK exposures)'; Table 3 footnote

    cov_male_age_lt8_haz <- log(5.31); label("Log hazard ratio for boys younger than 8 years versus girls younger than 8 years (unitless)") # Table 3 Final Multivariate Model, 'Sex and age (reference girl <8 yrs)': Boy <8 yr HR 5.31 (1.58 to 17.82), P = 0.007
    cov_female_age_ge8_haz <- log(15.82); label("Log hazard ratio for girls aged 8 years or older versus girls younger than 8 years (unitless)") # Table 3 Final Multivariate Model: Girl >8 yr HR 15.82 (2.97 to 84.27), P = 0.001
    cov_male_age_ge8_haz <- log(12.47); label("Log hazard ratio for boys aged 8 years or older versus girls younger than 8 years (unitless)") # Table 3 Final Multivariate Model: Boy >8 yr HR 12.47 (1.31 to 119.08), P = 0.028

    cov_study_chapas3_site2_haz <- log(0.73); label("Log hazard ratio for CHAPAS-3 site S2 versus site S1 (unitless)") # Table 3 Final Multivariate Model, 'Site (reference S1)': S2 HR 0.73 (0.18 to 2.88), P = 0.653
    cov_study_chapas3_site3_haz <- log(1.04); label("Log hazard ratio for CHAPAS-3 site S3 versus site S1 (unitless)") # Table 3 Final Multivariate Model: S3 HR 1.04 (0.23 to 4.82), P = 0.956
    cov_study_chapas3_site4_haz <- log(4.96); label("Log hazard ratio for CHAPAS-3 site S4 versus site S1 (unitless)") # Table 3 Final Multivariate Model: S4 HR 4.96 (1.38 to 17.79), P = 0.014
  })

  model({
    # Sex-by-age cells; the reference cell (girl younger than 8 years)
    # has all three indicators 0.
    ageOld <- (AGE >= age_cut)
    male <- 1 - SEXF
    maleYoung <- male * (1 - ageOld)
    femaleOld <- SEXF * ageOld
    maleOld <- male * ageOld

    lhr <- cov_cmid_interval_haz * log2(CMID_INTERVAL) +
      cov_male_age_lt8_haz * maleYoung +
      cov_female_age_ge8_haz * femaleOld +
      cov_male_age_ge8_haz * maleOld +
      cov_study_chapas3_site2_haz * STUDY_CHAPAS3_SITE2 +
      cov_study_chapas3_site3_haz * STUDY_CHAPAS3_SITE3 +
      cov_study_chapas3_site4_haz * STUDY_CHAPAS3_SITE4
    hr <- exp(lhr)
  })
}
