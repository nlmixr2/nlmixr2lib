Pitoy_2024_isatuximab <- function() {
  description <- "Joint serum M-protein and progression-free survival (PFS) model for intravenous isatuximab alone, with dexamethasone, or with pomalidomide and dexamethasone in adults with relapsed/refractory multiple myeloma (Pitoy 2024). A Claret tumor-growth-inhibition model of serum M-protein, in which an isatuximab Emax effect and linear dexamethasone and pomalidomide K-PD effects additively drive tumor shrinkage subject to exponential resistance, is linked to a log-logistic PFS hazard through the instantaneous M-protein slope dM/dt. Isatuximab exposure comes from the Fau 2020 two-compartment population PK model, embedded here with its parameters fixed and converted to days."
  reference <- paste(
    "Pitoy A, Desmee S, Riglet F, Thai HT, Klippel Z, Semiond D,",
    "Veyrat-Follet C, Bertrand J. Isatuximab-dexamethasone-pomalidomide",
    "combination effects on serum M protein and PFS in myeloma:",
    "Development of a joint model using phase I/II data.",
    "CPT Pharmacometrics Syst Pharmacol. 2024;13(12):2087-2101.",
    "doi:10.1002/psp4.13206. Isatuximab PK layer: Fau JB et al. CPT",
    "Pharmacometrics Syst Pharmacol. 2020;9(11):649-658.",
    "doi:10.1002/psp4.12561; see modellib('Fau_2020_isatuximab').",
    sep = " "
  )
  vignette <- "Pitoy_2024_isatuximab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")
  dosing <- c("central", "depot_kpd_dexamethasone", "depot_kpd_pomalidomide")

  paper_specific_parameters <- c(
    "lk_resistance_on",
    "llambda_pfs"
  )

  compartmentData <- list(
    central = list(analyte = "isatuximab", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "isatuximab", units = "mg", specimen = "plasma", verified = TRUE),
    depot_kpd_dexamethasone = list(analyte = "dexamethasone", units = "mg", specimen = "plasma", verified = TRUE),
    depot_kpd_pomalidomide = list(analyte = "pomalidomide", units = "mg", specimen = "plasma", verified = TRUE),
    mprotein = list(analyte = "serum M-protein", units = "g/L", specimen = "serum", verified = TRUE),
    cumhaz_pfs = list(
      analyte = "PFS cumulative hazard",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Isatuximab PK layer only (Fau 2020): power covariate on CLinf (0.621), Vc (0.472), Vp (0.719), and Q (0.477) with reference 75.6 kg. Also needed to convert mg/kg isatuximab doses to mg.",
      source_name = "WTBL"
    ),
    B2M = list(
      description = "Baseline serum beta-2-microglobulin",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Two roles. (1) Isatuximab PK layer (Fau 2020): power covariate (B2M/3.90)^0.343 on CLinf. (2) PFS hazard (Pitoy 2024 Table 3, beta_B2MBL = 0.52), encoded as exp(0.52 * log(B2M/4.38)) centered on the Table 2 population median of 4.38 mg/L.",
      source_name = "B2MBL"
    ),
    MM_NIGG = list(
      description = "Multiple-myeloma immunoglobulin type: 1 = non-IgG MM, 0 = IgG MM",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (IgG MM)",
      notes = "Exponential effects in the M-protein model (Pitoy 2024 Table 3) on M0 (-0.26), kg (0.58), and ks (0.634), and in the Fau 2020 isatuximab PK layer on CLinf (-0.751) and KCL (-0.931).",
      source_name = "IGGTYPE"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (ALB/35)^-1.8 on M0 (Pitoy 2024 Table 3, beta_M0,ALBN = -1.8). The source covariate ALBN is albumin divided by the laboratory ULN, whose analysis-set median is unreported; in a ratio-to-median power form the ULN cancels, so absolute albumin centered on 35 g/L (from the overlapping Thai 2023 NCT01084252 cohort, sharing 170/203 patients) is equivalent.",
      source_name = "ALBN"
    ),
    ALPR = list(
      description = "Baseline serum alkaline phosphatase divided by the laboratory upper limit of normal",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (ALPR/1)^-0.28 on M0 (Pitoy 2024 Table 3, beta_M0,ALKN = -0.28). The analysis-set median is unreported; centered at the laboratory ULN (ALPR = 1), matching Thai_2023_isatuximab.",
      source_name = "ALKN"
    ),
    ASTR = list(
      description = "Baseline serum aspartate aminotransferase divided by the laboratory upper limit of normal",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (ASTR/1)^0.16 on M0 (Pitoy 2024 Table 3, beta_M0,ASTN = 0.16). The analysis-set median is unreported; centered at the laboratory ULN (ASTR = 1).",
      source_name = "ASTN"
    ),
    BONE_MARROW_PLASMA_CELL_PCT = list(
      description = "Baseline percentage of plasma cells in bone marrow",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (BONE_MARROW_PLASMA_CELL_PCT/30.0)^0.045 on M0 (Pitoy 2024 Table 3, beta_M0,BMPC = 0.045), centered on the Table 2 population median of 30.0%. Must be strictly positive in the log-centered power form.",
      source_name = "BMPC"
    ),
    N_PRIOR_LINES = list(
      description = "Number of prior lines of anticancer therapy",
      units = "(count)",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (N_PRIOR_LINES/4)^0.21 on M0 (Pitoy 2024 Table 3, beta_M0,LINE = 0.21), centered on the Table 2 population median of 4 prior lines (range 1-12).",
      source_name = "LINE"
    ),
    STUDY_TED10893 = list(
      description = "Study indicator: 1 = phase I/II TED10893 (NCT01084252), 0 = phase Ib TCD14079 (NCT02283775)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (TCD14079 / NCT02283775)",
      notes = "Exponential effect on M0 (Pitoy 2024 Table 3, beta_M0,STUD_TED10893 = -0.36; Figure S5G confirms M0 = 25.6 g/L in TCD14079 and 17.8 g/L in TED10893).",
      source_name = "STUD"
    ),
    TUM_CYTOGENETIC_HIGH_RISK = list(
      description = "Cytogenetic risk at initial diagnosis: 1 = high risk, 0 = standard risk",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (standard risk)",
      notes = "Exponential effect on resistance appearance rate R (Pitoy 2024 Table 3, beta_R,CYTO_HighRisk = 1.23, raising R from 0.015 to 0.051 /day in high-risk patients). Missing values (18.2%) were imputed to the mode (standard risk) during fitting.",
      source_name = "CYTO"
    ),
    CONMED_DEXAMETHASONE = list(
      description = "Dexamethasone co-administration: 1 = dexamethasone co-administered (Id-P2S2 or IPd-P1), 0 = no dexamethasone (I-P2S1 or I-P2S2)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no dexamethasone)",
      notes = "Exponential effect on the PFS hazard (Pitoy 2024 Table 3, beta_DEX = -0.59), applied in addition to the dexamethasone exposure effect on M-protein shrinkage from doses into depot_kpd_dexamethasone.",
      source_name = "DEX"
    ),
    FORM_ISA_P2F2 = list(
      description = "Isatuximab drug material: 1 = P2F2 (commercial-bound), 0 = P1F1 (early-phase)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (P1F1)",
      notes = "Isatuximab PK layer only (Fau 2020): exponential effect -0.137 on Vc.",
      source_name = "Drug_mat"
    ),
    RACE_ASIAN = list(
      description = "Race indicator: 1 = Asian, 0 = non-Asian",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = "Isatuximab PK layer only (Fau 2020): exponential effect -0.275 on Vc.",
      source_name = "Asian"
    ),
    SEXF = list(
      description = "Biological sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Isatuximab PK layer only (Fau 2020): exponential effect -0.126 on Vc.",
      source_name = "Sex"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 203L,
    n_observations = 1879L,
    n_studies = 2L,
    age_range = "37.0-84.0 years",
    age_median = "65.0 years",
    weight_range = "39.9-152.5 kg",
    weight_median = "72.4 kg",
    sex_female_pct = 46.8,
    race_ethnicity = c(White = 84.7, Black = 6.9, Asian = 0.5, Other = 7.9),
    disease_state = "Relapsed and/or refractory multiple myeloma (RRMM) with measurable serum M-protein (>= 2 serum M-protein measurements including baseline). IgG MM 68.5%; high-risk cytogenetics 22.2%; plasmacytomas 13.8%; ISS stage I/II/III 30.5/36.9/32.5%; ECOG 0/1/2 38.9/52.7/8.4%; lenalidomide-refractory 68.5%; pomalidomide-refractory 81.8%.",
    dose_range = "Isatuximab IV 3 mg/kg q2w, 10 mg/kg q2w, 10 mg/kg q2w-q4w, or 5, 10, or 20 mg/kg qw-q2w (weekly for 4 weeks then every 2 weeks); dexamethasone 40 mg (20 mg if >= 75 years) on days 1, 8, 15, and 22 of each 28-day cycle (n = 68); pomalidomide 4 mg orally on days 1-21 of each 28-day cycle (n = 30).",
    regions = "Multinational phase I/II TED10893 / NCT01084252 (n = 173: I-P2S1 n = 64, I-P2S2 n = 71, Id-P2S2 n = 38) and phase Ib TCD14079 / NCT02283775 (n = 30: IPd-P1).",
    notes = "Baseline demographics from Pitoy 2024 Tables 1-2 (median baseline B2M 4.38 mg/L, serum M-protein 27.10 g/L, BMPC 30.0%, eGFR 72.12 mL/min/1.73 m2, prior lines 4, lymphocyte count 1.05 giga/L, corrected calcium 9.22 mg/dL). Median observed PFS 33 weeks (95% CI 27-45); 114 (56%) events and 89 (44%) censored. Monolix 2021R2 SAEM joint fit."
  )

  ini({
    # --- Isatuximab PK layer: Fau 2020 Table S3 final estimates, held constant.
    # Pitoy 2024 used individual post-hoc PK parameters from Fau 2020 as
    # regressors during joint model fitting (Methods; Supplement IV mlxtran).
    # Converted from hours to days: CL, Q, and Vm * 24; KCL / 24.
    lcl <- fixed(log(0.00955 * 24)); label("Steady-state linear clearance CLinf at reference covariates (L/day)") # Fau 2020 Table S3: CLinf = 0.00955 L/h
    lvc <- fixed(log(5.13)); label("Central volume of distribution Vc at reference covariates (L)") # Fau 2020 Table S3: Vc = 5.13 L
    lq <- fixed(log(0.0432 * 24)); label("Intercompartmental clearance Q at reference covariates (L/day)") # Fau 2020 Table S3: Q = 0.0432 L/h
    lvp <- fixed(log(3.62)); label("Peripheral volume of distribution Vp at reference covariates (L)") # Fau 2020 Table S3: Vp = 3.62 L
    lvmax <- fixed(log(0.136 * 24)); label("Michaelis-Menten maximum elimination rate Vm (mg/L/day)") # Fau 2020 Table S3: Vm = 0.136 mg/L/h
    lkm <- fixed(log(0.300)); label("Michaelis-Menten constant Km (mg/L)") # Fau 2020 Table S3: Km = 0.300 mg/L
    cl_time_max <- fixed(0.664); label("Log-ratio of baseline to steady-state linear clearance, CLm (unitless)") # Fau 2020 Table S3: CLm = 0.664
    lcl_t50 <- fixed(log(1055 / 24)); label("Time to half of the linear-clearance change, KCL (day)") # Fau 2020 Table S3: KCL = 1055 h
    cl_time_hill <- fixed(3.91); label("Sigmoidicity of the time-varying linear clearance, gamma (unitless)") # Fau 2020 Table S3: gamma = 3.91
    cov_wt_cl <- fixed(0.621); label("Power exponent of WT/75.6 on CLinf (unitless)") # Fau 2020 Table S3: CLinf ~ Wght
    cov_wt_vc <- fixed(0.472); label("Power exponent of WT/75.6 on Vc (unitless)") # Fau 2020 Table S3: Vc ~ Wght
    cov_wt_vp <- fixed(0.719); label("Power exponent of WT/75.6 on Vp (unitless)") # Fau 2020 Table S3: Vp ~ Wght
    cov_wt_q <- fixed(0.477); label("Power exponent of WT/75.6 on Q (unitless)") # Fau 2020 Table S3: Q ~ Wght
    cov_b2m_cl <- fixed(0.343); label("Power exponent of B2M/3.90 on CLinf (unitless)") # Fau 2020 Table S3: CLinf ~ B2M
    cov_nigg_cl <- fixed(-0.751); label("Exponential coefficient of non-IgG MM on CLinf (unitless)") # Fau 2020 Table S3: CLinf ~ IgType=Not_IgG
    cov_nigg_cl_t50 <- fixed(-0.931); label("Exponential coefficient of non-IgG MM on KCL (unitless)") # Fau 2020 Table S3: KCL ~ IgType=Not_IgG
    cov_p2f2_vc <- fixed(-0.137); label("Exponential coefficient of P2F2 drug material on Vc (unitless)") # Fau 2020 Table S3: Vc ~ Formulation=P2F2
    cov_asian_vc <- fixed(-0.275); label("Exponential coefficient of Asian race on Vc (unitless)") # Fau 2020 Table S3: Vc ~ Race=Asian
    cov_sexf_vc <- fixed(-0.126); label("Exponential coefficient of female sex on Vc (unitless)") # Fau 2020 Table S3: Vc ~ Sex=Female

    # Fau 2020 Table S3 reports IIV as CV; omega^2 = log(1 + CV^2) for the
    # log-normal parameters and (0.664 * CV)^2 for the normal CLm.
    etalcl ~ fixed(log(1 + 0.475^2)) # Fau 2020 Table S3: CLinf 47.5% CV
    etacl_time_max ~ fixed((0.664 * 0.972)^2) # Fau 2020 Table S3: CLm 97.2% CV (additive normal eta)
    etalcl_t50 ~ fixed(log(1 + 1.15^2)) # Fau 2020 Table S3: KCL 115% CV
    etacl_time_hill ~ fixed(log(1 + 1.18^2)) # Fau 2020 Table S3: gamma 118% CV
    etalvc ~ fixed(log(1 + 0.257^2)) # Fau 2020 Table S3: Vc 25.7% CV
    etalq ~ fixed(log(1 + 0.858^2)) # Fau 2020 Table S3: Q 85.8% CV
    etalvp ~ fixed(log(1 + 0.456^2)) # Fau 2020 Table S3: Vp 45.6% CV
    etalvmax ~ fixed(log(1 + 0.615^2)) # Fau 2020 Table S3: Vm 61.5% CV
    etalkm ~ fixed(log(1 + 0.889^2)) # Fau 2020 Table S3: Km 88.9% CV

    # --- Dexamethasone and pomalidomide K-PD layers (Supplement IV mlxtran).
    lkel_dexamethasone <- fixed(log(7.7 / 76.3 * 24)); label("Dexamethasone K-PD elimination rate constant KDEd (1/day)") # Supplement IV mlxtran: KDEd = 7.7/76.3*24 (Spoorenberg 2014; text rounds to 0.10 /h)
    lkel_pomalidomide <- fixed(log(8.52 / 58.3 * 24)); label("Pomalidomide K-PD elimination rate constant KDEp (1/day)") # Supplement IV mlxtran: KDEp = 8.52/58.3*24 (Li 2015; text rounds to 0.15 /h)

    # --- Serum M-protein Claret TGI submodel (Pitoy 2024 Table 3).
    lrbase <- log(25.6); label("Baseline serum M-protein M0 at reference covariates (g/L)") # Table 3: M0 = 25.6 g/L (RSE 4%)
    cov_alb_rbase <- -1.8; label("Power exponent of ALB/35 on M0 (unitless)") # Table 3: beta_M0,ALBN = -1.8 (RSE 10%)
    cov_alpr_rbase <- -0.28; label("Power exponent of ALPR/1 on M0 (unitless)") # Table 3: beta_M0,ALKN = -0.28 (RSE 27%)
    cov_astr_rbase <- 0.16; label("Power exponent of ASTR/1 on M0 (unitless)") # Table 3: beta_M0,ASTN = 0.16 (RSE 41%)
    cov_bmpc_rbase <- 0.045; label("Power exponent of BONE_MARROW_PLASMA_CELL_PCT/30 on M0 (unitless)") # Table 3: beta_M0,BMPC = 0.045 (RSE 45%)
    cov_lines_rbase <- 0.21; label("Power exponent of N_PRIOR_LINES/4 on M0 (unitless)") # Table 3: beta_M0,LINE = 0.21 (RSE 33%)
    cov_nigg_rbase <- -0.26; label("Exponential coefficient of non-IgG MM on M0 (unitless)") # Table 3: beta_M0,IGGTYPE_nonIgG = -0.26 (RSE 25%)
    cov_study_ted10893_rbase <- -0.36; label("Exponential coefficient of study TED10893 on M0 (unitless)") # Table 3: beta_M0,STUD_TED10893 = -0.36 (RSE 25%)
    lp <- log(0.003); label("Serum M-protein net tumor growth rate kg for IgG MM (1/day)") # Table 3: kg = 0.003 day-1 (RSE 12%)
    cov_nigg_p <- 0.58; label("Exponential coefficient of non-IgG MM on kg (unitless)") # Table 3: beta_kg,IGGTYPE_nonIgG = 0.58 (RSE 33%)
    lkkill <- log(0.017); label("Serum M-protein drug-induced shrinkage rate ks for IgG MM (1/day)") # Table 3: ks = 0.017 (RSE 11%; unit is 1/day under Emax Exposure(t))
    cov_nigg_kkill <- 0.634; label("Exponential coefficient of non-IgG MM on ks (unitless)") # Table 3: beta_ks,IGGTYPE_nonIgG = 0.634 (RSE 29%)
    lk_resistance_on <- log(0.015); label("Rate constant of drug resistance appearance R for standard-risk cytogenetics (1/day)") # Table 3: R = 0.015 day-1 (RSE 12%)
    cov_cyto_high_risk_k_resistance_on <- 1.23; label("Exponential coefficient of high-risk cytogenetics on R (unitless)") # Table 3: beta_R,CYTO_HighRisk = 1.23 (RSE 24%)
    lec50 <- log(0.516); label("Isatuximab concentration giving half-maximal shrinkage stimulation EC50 (umol/L)") # Table 3: EC50 = 0.516 (RSE 41%; umol/L per Supplement IV mlxtran CiM)
    lslope_dexamethasone <- log(9.35); label("Linear effect coefficient kDex of dexamethasone K-PD concentration on shrinkage (L/umol)") # Table 3: kDex = 9.35 (RSE 14%)
    lslope_pomalidomide <- log(5.52); label("Linear effect coefficient kPom of pomalidomide K-PD concentration on shrinkage (L/umol)") # Table 3: kPom = 5.52 (RSE 23%)

    # Monolix omegas are standard deviations of the log-normal random effects
    # (Table 3 prints decimal omega values despite the column header; confirmed
    # by External validation text defining omega_M0 as SD of log M0); variance = omega^2.
    etalrbase ~ 0.4^2 # Table 3: omega_M0 = 0.4 (RSE 4%)
    etalp ~ 1.11^2 # Table 3: omega_kg = 1.11 (RSE 8%)
    etalkkill ~ 0.92^2 # Table 3: omega_ks = 0.92 (RSE 8%)
    etalk_resistance_on ~ 1.12^2 # Table 3: omega_R = 1.12 (RSE 8%)
    etalec50 ~ 2.77^2 # Table 3: omega_EC50 = 2.77 (RSE 37%)

    addSd <- 0.46; label("Additive residual error on serum M-protein (g/L)") # Table 3: sigma_additive = 0.46 g/L (RSE 5%)
    propSd <- 0.08; label("Proportional residual error on serum M-protein (fraction)") # Table 3: sigma_proportional = 0.08 (RSE 4%)

    # --- PFS submodel (Pitoy 2024 Table 3, log-logistic TTE part).
    lgamma_pfs <- log(1.86); label("Log-logistic shape parameter alpha of the baseline PFS hazard (unitless)") # Table 3: alpha = 1.86 (RSE 10%)
    llambda_pfs <- log(293.3); label("Log-logistic scale parameter lambda of the baseline PFS hazard (day)") # Table 3: lambda = 293.3 days (RSE 27%)
    cov_mprotein_slope_pfs <- 14; label("Log-hazard coefficient beta_M of the serum M-protein slope dM/dt on PFS (day*L/g)") # Table 3: beta_M = 14 (RSE 9%)
    cov_b2m_pfs <- 0.52; label("Log-hazard coefficient beta_B2MBL of log(B2M/4.38) on PFS (unitless)") # Table 3: beta_B2MBL = 0.52 (RSE 20%)
    cov_dexamethasone_pfs <- -0.59; label("Log-hazard coefficient beta_DEX of dexamethasone co-administration on PFS (unitless)") # Table 3: beta_DEX = -0.59 (RSE 20%)
  })

  model({
    # --- Isatuximab PK layer (Fau 2020), time in days.
    cl <- exp(lcl + etalcl) * (WT / 75.6)^cov_wt_cl * (B2M / 3.90)^cov_b2m_cl *
      exp(cov_nigg_cl * MM_NIGG)
    cl_t50 <- exp(lcl_t50 + etalcl_t50) * exp(cov_nigg_cl_t50 * MM_NIGG)
    cl_time_max_i <- cl_time_max + etacl_time_max
    cl_time_hill_i <- cl_time_hill * exp(etacl_time_hill)
    vc <- exp(lvc + etalvc) * (WT / 75.6)^cov_wt_vc * exp(cov_p2f2_vc * FORM_ISA_P2F2) *
      exp(cov_asian_vc * RACE_ASIAN) * exp(cov_sexf_vc * SEXF)
    vp <- exp(lvp + etalvp) * (WT / 75.6)^cov_wt_vp
    q <- exp(lq + etalq) * (WT / 75.6)^cov_wt_q
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm + etalkm)

    # Linear CL starts at cl * exp(CLm) and decays to cl; t is time since first dose.
    cllin <- cl * exp(cl_time_max_i * (1 - t^cl_time_hill_i / (cl_t50^cl_time_hill_i + t^cl_time_hill_i)))

    Cc <- central / vc
    d/dt(central) <- -(cllin / vc) * central - vc * vmax * Cc / (km + Cc) -
      (q / vc) * central + (q / vp) * peripheral1
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1

    # --- Dexamethasone K-PD (Supplement IV mlxtran): bolus doses (mg) into
    # depot_kpd_dexamethasone, virtual volume 76.3 L.
    kel_dexamethasone <- exp(lkel_dexamethasone)
    d/dt(depot_kpd_dexamethasone) <- -kel_dexamethasone * depot_kpd_dexamethasone
    cdex <- depot_kpd_dexamethasone / 76.3

    # --- Pomalidomide K-PD (Supplement IV mlxtran): bolus doses (mg) into
    # depot_kpd_pomalidomide, virtual volume 58.3 * 0.73 L = 42.559 L.
    kel_pomalidomide <- exp(lkel_pomalidomide)
    d/dt(depot_kpd_pomalidomide) <- -kel_pomalidomide * depot_kpd_pomalidomide
    cpom <- depot_kpd_pomalidomide / (58.3 * 0.73)

    # Molar concentrations in umol/L, as in Supplement IV mlxtran
    # (CiM = Cic / MW_ISA * 1000 with Cic in mg/L): molecular weights 150000 g/mol
    # (isatuximab), 392.46 g/mol (dexamethasone), and 273.24 g/mol (pomalidomide).
    cisa_um <- Cc / 150000 * 1000
    cdex_um <- cdex / 392.46 * 1000
    cpom_um <- cpom / 273.24 * 1000

    # --- Serum M-protein (Pitoy 2024 Methods; Supplement IV mlxtran; Table 3 covariates).
    rbase <- exp(lrbase + etalrbase) *
      (ALB / 35)^cov_alb_rbase *
      (ALPR / 1)^cov_alpr_rbase *
      (ASTR / 1)^cov_astr_rbase *
      (BONE_MARROW_PLASMA_CELL_PCT / 30.0)^cov_bmpc_rbase *
      (N_PRIOR_LINES / 4)^cov_lines_rbase *
      exp(cov_nigg_rbase * MM_NIGG) *
      exp(cov_study_ted10893_rbase * STUDY_TED10893)
    p <- exp(lp + etalp) * exp(cov_nigg_p * MM_NIGG)
    kkill <- exp(lkkill + etalkkill) * exp(cov_nigg_kkill * MM_NIGG)
    k_resistance_on <- exp(lk_resistance_on + etalk_resistance_on) * exp(cov_cyto_high_risk_k_resistance_on * TUM_CYTOGENETIC_HIGH_RISK)
    ec50 <- exp(lec50 + etalec50)
    slope_dexamethasone <- exp(lslope_dexamethasone)
    slope_pomalidomide <- exp(lslope_pomalidomide)

    mprotein(0) <- rbase
    # Upper cap M < 150 g/L from Supplement IV mlxtran prevents unbounded
    # exponential growth in extreme simulated subjects.
    if (mprotein < 150) {
      dmdt <- p * mprotein - kkill * exp(-k_resistance_on * t) *
        (cisa_um / (ec50 + cisa_um) +
          slope_dexamethasone * cdex_um +
          slope_pomalidomide * cpom_um) * mprotein
    } else {
      dmdt <- 0
    }
    d/dt(mprotein) <- dmdt

    # --- PFS: log-logistic baseline hazard * exp(baseline covariates + link
    # coefficient * dM/dt), with hazard starting at t = 0 (first dose).
    lambda_pfs <- exp(llambda_pfs)
    gamma_pfs <- exp(lgamma_pfs)
    tsc_pfs <- t / lambda_pfs
    hazard0_pfs <- (gamma_pfs / lambda_pfs) * tsc_pfs^(gamma_pfs - 1) / (1 + tsc_pfs^gamma_pfs)
    # Cap log-hazard multiplier at 50 to avoid floating-point overflow when
    # extreme IIV draws drive rapid regrowth; at the cap survival is already 0.
    linpred_pfs <- cov_dexamethasone_pfs * CONMED_DEXAMETHASONE +
      cov_b2m_pfs * log(B2M / 4.38) +
      cov_mprotein_slope_pfs * dmdt
    hazard_pfs <- hazard0_pfs * exp(min(linpred_pfs, 50))
    d/dt(cumhaz_pfs) <- hazard_pfs
    surv_pfs <- exp(-cumhaz_pfs)

    mprotein ~ add(addSd) + prop(propSd) + combined1()
  })
}
