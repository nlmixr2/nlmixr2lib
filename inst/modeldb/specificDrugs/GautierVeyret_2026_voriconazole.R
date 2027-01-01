GautierVeyret_2026_voriconazole <- function() {
  description <- paste0(
    "Linear mixed-effects regression of the steady-state voriconazole trough ",
    "concentration on the daily maintenance dose, CYP2C19 phenotype, ",
    "C-reactive protein, age and underlying disease in adults (Gautier-Veyret ",
    "2026, VORIPRED; 277 patients, 977 troughs pooled from six published ",
    "studies and seven French laboratories). The model is algebraic and has no ",
    "time dimension: Cmin (mg/L) is a linear function of standardized ",
    "predictors -- the natural log of the daily dose, RM/UM and IM/PM ",
    "indicators against normal metabolizers, CRP, an orthogonal quadratic ",
    "polynomial of age and a non-haematological-disease indicator -- with an ",
    "additive patient random intercept and an additive residual error, both on ",
    "the concentration scale. Solving it for the dose gives the paper's ",
    "dosing algorithm (Equation 2). The linear predictor is unbounded and can ",
    "return a negative trough at low doses."
  )
  reference <- paste(
    "Gautier-Veyret E, Giannoni O, Manceau M, Arrive C, Klomp S, Roustit M,",
    "et al. Development of a dosing algorithm integrating",
    "pharmacogenetic markers and inflammation for individualization of",
    "initial voriconazole maintenance doses. Antimicrob Agents Chemother.",
    "2026;70(10):e00278-26. doi:10.1128/aac.00278-26. Fixed effects, variance components and",
    "the standardization constants from the supplemental file 'Additional",
    "methodological considerations' (aac.00278-26-s0002) and the",
    "VORI_CALCULATOR workbook (aac.00278-26-s0003).",
    sep = " "
  )
  vignette <- "GautierVeyret_2026_voriconazole"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  paper_specific_parameters <- "cc_int"

  covariateData <- list(
    DOSE_VORI_MGD = list(
      description = "Patient's own total daily voriconazole maintenance dose",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Enters as the natural log, standardized with the building-cohort ",
        "mean 6.064545 and SD 0.3408803 of log(daily dose) (VORI_CALCULATOR ",
        "'Fixed_parameters' sheet; rounded to 6.0645 and 0.3409 in the ",
        "methodological supplement). Oral and intravenous doses are pooled; ",
        "the route was screened and not retained. Table 2: median 400 mg/day ",
        "(range 52-1054). Must be > 0."
      ),
      source_name = "VRC daily dose (log_vrc_daily_dose)"
    ),
    CYP2C19_RM = list(
      description = "CYP2C19 rapid metabolizer (*1/*17), CPIC phenotype",
      units = "(binary)",
      type = "binary",
      reference_category = "0; with CYP2C19_UM, CYP2C19_IM and CYP2C19_PM also 0 the reference is the normal metabolizer",
      notes = paste0(
        "Pooled with CYP2C19_UM into the paper's 'phenotype_URM.RM' ",
        "predictor (rapid + ultrarapid metabolizers, increased metabolic ",
        "capacity), which model() forms as CYP2C19_RM + CYP2C19_UM. Table 1: ",
        "70 RM (25.3%) and 7 UM (2.5%) of 277 patients."
      ),
      source_name = "CYP2C19 phenotype RM (phenotype_URM.RM)"
    ),
    CYP2C19_UM = list(
      description = "CYP2C19 ultrarapid metabolizer (*17/*17), CPIC phenotype",
      units = "(binary)",
      type = "binary",
      reference_category = "0; see CYP2C19_RM",
      notes = "Pooled with CYP2C19_RM into 'phenotype_URM.RM'; RM and UM share one coefficient.",
      source_name = "CYP2C19 phenotype UM (phenotype_URM.RM)"
    ),
    CYP2C19_IM = list(
      description = "CYP2C19 intermediate metabolizer, CPIC phenotype",
      units = "(binary)",
      type = "binary",
      reference_category = "0; see CYP2C19_RM",
      notes = paste0(
        "Pooled with CYP2C19_PM into the paper's 'phenotype_IM.PM' predictor ",
        "(decreased metabolic capacity), which model() forms as CYP2C19_IM + ",
        "CYP2C19_PM. Table 1: 75 IM (27.1%) and 9 PM (3.2%) of 277 patients."
      ),
      source_name = "CYP2C19 phenotype IM (phenotype_IM.PM)"
    ),
    CYP2C19_PM = list(
      description = "CYP2C19 poor metabolizer, CPIC phenotype",
      units = "(binary)",
      type = "binary",
      reference_category = "0; see CYP2C19_RM",
      notes = "Pooled with CYP2C19_IM into 'phenotype_IM.PM'; IM and PM share one coefficient.",
      source_name = "CYP2C19 phenotype PM (phenotype_IM.PM)"
    ),
    CRP = list(
      description = "C-reactive protein, standard assay (immunoturbidimetry in most centres, Table A1)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Time-varying in the fit: measured within +/- 48 h of each trough ",
        "(Methods). For the dosing algorithm, the CRP within 48 h before the ",
        "first individualized dose (VORI_CALCULATOR). Enters linearly, ",
        "standardized with the building-cohort mean 61.01871 and SD 74.73205 ",
        "mg/L ('crp_poly_1'). Table 2: median 29 mg/L (range 0.01-436). ",
        "Values below the LLOQ were imputed at the LLOQ."
      ),
      source_name = "CRP (crp_poly_1)"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Enters as the degree-1 and degree-2 orthogonal polynomials of R's ",
        "poly(age, 2) built on the building cohort (centre 53.01633, scales ",
        "485.7055 and 7740.8749, recurrence alpha -8.580456 and beta ",
        "241.4635), each then standardized by SD 0.03200922. Table 1: median ",
        "60.1 years (range 18.8-85.5). Adults only."
      ),
      no_reference = paste0(
        "Enters through the orthogonal quadratic polynomial poly(age, 2) of ",
        "the building cohort, centred at its mean 53.01633 years; a quadratic ",
        "in age has no single reference value."
      ),
      source_name = "Age (age_poly_1, age_poly_2)"
    ),
    DIS_HEME_MALIG = list(
      description = "Underlying disease: 1 = haematological malignancy, 0 = other",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (haematological malignancy) is the reference of the paper's 'underlying_disease_other' predictor",
      notes = paste0(
        "The paper's predictor is the complement, 'underlying_disease_other' ",
        "(1 = other immunocompromised disease); model() uses ",
        "1 - DIS_HEME_MALIG, standardized with mean 0.1656943 and SD ",
        "0.3720231. Table 1: 187 of 224 patients with known disease ",
        "(83.5%) had haematological malignancies; 19% missing, imputed by ",
        "k-nearest neighbours."
      ),
      source_name = "Underlying disease (underlying_disease_other)"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      notes = "Offered to the stepwise cross-validated selection (Figure 1); not retained. Table 1: 180 male (65%)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Offered to the stepwise selection; not retained. Table 1 median 65 kg (34-138)."
    ),
    ROUTE_IV = list(
      description = "Intravenous administration, 1 = IV, 0 = oral",
      units = "(binary)",
      type = "binary",
      notes = "Offered to the stepwise selection; not retained. Table 2: 23.1% of troughs on IV."
    ),
    CONMED_PPI = list(
      description = "Concomitant proton-pump inhibitor",
      units = "(binary)",
      type = "binary",
      notes = "Offered to the stepwise selection; not retained (Discussion). Table 2: 73% of troughs."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Offered to the stepwise selection; not retained. Table 2 median 28 U/L."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Offered to the stepwise selection; not retained. Table 2 median 31 U/L."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "25% missing; variables with more than 20% missing were excluded before selection (Methods)."
    ),
    INDIC_CURATIVE = list(
      description = "Curative (vs prophylactic) voriconazole indication",
      units = "(binary)",
      type = "binary",
      notes = "Offered to the stepwise selection; not retained. Table 1: 78.4% curative, 18% missing."
    ),
    CYP3A5_EXPR = list(
      description = "CYP3A5 *1 carrier (expresser)",
      units = "(binary)",
      type = "binary",
      notes = "31% missing; excluded before selection (more than 20% missing). CYP3A4*22 likewise (32% missing)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 277L,
    n_observations = 977L,
    n_studies = 7L,
    age_range = "18.8-85.5 years",
    age_median = "60.1 years",
    weight_range = "34-138 kg",
    weight_median = "65 kg",
    sex_female_pct = 35,
    race_ethnicity = "not reported (European centres: France and the cohorts of six published studies)",
    disease_state = paste0(
      "Adults on voriconazole with a known CYP2C19 genotype and a CRP within ",
      "48 h of a steady-state trough; 83.5% haematological malignancies, ",
      "78.4% curative treatment. Strong CYP inhibitor/inducer interactions ",
      "and troughs > 20 mg/L were excluded."
    ),
    dose_range = "Daily dose median 400 mg/day (range 52-1054); IV for 23.1% of troughs",
    cyp2c19_phenotype = "NM 41.9%, IM 27.1%, PM 3.2%, RM 25.3%, UM 2.5% (CPIC)",
    co_medication = "Proton-pump inhibitor with 73% of troughs (pantoprazole 25.0%, esomeprazole 16.7%)",
    regions = "France (cohort 1: six published studies; cohort 2: seven SFPT / RNPGx laboratories). External validation in 33 allo-HSCT patients from Leiden (not part of the fit).",
    notes = paste0(
      "Gautier-Veyret 2026 Tables 1 and 2. Building cohort only. Steady-state ",
      "troughs ranged < 0.1 to 11.2 mg/L (median 1.7). Fitted with lme4 ",
      "(REML) in R 4.3.3 after k-nearest-neighbour imputation of missing ",
      "covariates."
    )
  )

  ini({
    # lmer fit 'vrc ~ (1 | patient) + log_vrc_daily_dose + ...' printed in the
    # methodological supplement (aac.00278-26-s0002, section 1); Table 3 of
    # the article prints the same estimates to two significant figures.
    # Every predictor is standardized to mean 0 and SD 1 over the 977
    # building-cohort rows, so each coefficient is the change in Cmin (mg/L)
    # per SD of its predictor and the intercept is Cmin at the cohort means.
    cc_int <- 2.37008; label("Trough at the building-cohort mean of every standardized predictor (mg/L)") # Suppl. s0002 section 1 '(Intercept) 2.37008' (SE 0.09948); Table 3 2.37
    cov_logdose_cc <- 0.56549; label("Change in trough per SD of log daily dose (mg/L)") # Suppl. s0002 'log_vrc_daily_dose 0.56549' (SE 0.06560); Table 3 0.57
    cov_cyp2c19rmum_cc <- -0.42764; label("Change in trough per SD of the RM/UM indicator vs NM (mg/L)") # Suppl. s0002 'phenotype_URM.RM -0.42764' (SE 0.11113); Table 3 -0.43
    cov_cyp2c19impm_cc <- 0.08279; label("Change in trough per SD of the IM/PM indicator vs NM (mg/L)") # Suppl. s0002 'phenotype_IM.PM 0.08279' (SE 0.10077); Table 3 0.083
    cov_crp_cc <- 0.98238; label("Change in trough per SD of CRP (mg/L)") # Suppl. s0002 'crp_poly_1 0.98238' (SE 0.05303); Table 3 0.98
    cov_agepoly1_cc <- 0.59853; label("Change in trough per SD of the degree-1 orthogonal age polynomial (mg/L)") # Suppl. s0002 'age_poly_1 0.59853' (SE 0.09432); Table 3 0.60
    cov_agepoly2_cc <- 0.30923; label("Change in trough per SD of the degree-2 orthogonal age polynomial (mg/L)") # Suppl. s0002 'age_poly_2 0.30923' (SE 0.08962); Table 3 0.31
    cov_dis_other_cc <- 0.22571; label("Change in trough per SD of the non-haematological-disease indicator (mg/L)") # Suppl. s0002 'underlying_disease_other 0.22571' (SE 0.09993); Table 3 0.23

    # Patient random intercept, additive on the trough (mg/L).
    etacc_int ~ 1.714 # Suppl. s0002 'Random effects: patient (Intercept) Variance 1.714, Std.Dev. 1.309'

    addSd <- 1.291; label("Additive residual error SD (mg/L)") # Suppl. s0002 'Residual Variance 1.668, Std.Dev. 1.291'
  })

  model({
    # Standardization constants of the building cohort: methodological
    # supplement s0002 sections 2.2-2.4 and the VORI_CALCULATOR
    # 'Fixed_parameters' sheet (s0003), which carries the log-dose mean and SD
    # to more digits (6.064545, 0.3408803) than s0002 (6.0645, 0.3409).
    z_logdose <- (log(DOSE_VORI_MGD) - 6.064545) / 0.3408803

    # CPIC phenotypes grouped as in Methods: RM + UM (increased capacity) and
    # IM + PM (decreased capacity) against normal metabolizers.
    rmum <- CYP2C19_RM + CYP2C19_UM
    impm <- CYP2C19_IM + CYP2C19_PM
    z_rmum <- (rmum - 0.3357216) / 0.472484
    z_impm <- (impm - 0.2354145) / 0.4244749

    z_crp <- (CRP - 61.01871) / 74.73205

    # poly(age, 2) of R, rebuilt from its stored coefficients (s0002 section
    # 2.2): monic orthogonal polynomials of the centred age, P1 = a and
    # P2 = (a - alpha) * a - beta, each divided by its L2 norm (scale). The
    # column means are numerically zero (-2.6e-18, -2.0e-19) and are dropped;
    # both columns have SD 0.03200922 = 1 / sqrt(977 - 1).
    age_c <- AGE - 53.01633
    agepoly1 <- age_c / 485.7055
    agepoly2 <- ((age_c + 8.580456) * age_c - 241.4635) / 7740.8749
    z_agepoly1 <- agepoly1 / 0.03200922
    z_agepoly2 <- agepoly2 / 0.03200922

    dis_other <- 1 - DIS_HEME_MALIG
    z_dis_other <- (dis_other - 0.1656943) / 0.3720231

    # Equation 1: Cmin_i = sum_j beta_j x_ij + nu_patient + epsilon_i.
    Cc <- cc_int + etacc_int +
      cov_logdose_cc * z_logdose +
      cov_cyp2c19rmum_cc * z_rmum +
      cov_cyp2c19impm_cc * z_impm +
      cov_crp_cc * z_crp +
      cov_agepoly1_cc * z_agepoly1 +
      cov_agepoly2_cc * z_agepoly2 +
      cov_dis_other_cc * z_dis_other

    Cc ~ add(addSd)
  })
}
