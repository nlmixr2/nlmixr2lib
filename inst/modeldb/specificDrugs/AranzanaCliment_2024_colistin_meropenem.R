AranzanaCliment_2024_colistin_meropenem <- function() {
  description <- "Integrated PK/PD and outcome framework for colistimethate sodium (CMS) / colistin with or without meropenem in critically ill adults with carbapenem-resistant Acinetobacter baumannii infections (AIDA trial). Population PK models for CMS/colistin (CMS1 -> CMS2 -> colistin hydrolysis chain with creatinine-clearance-dependent renal CMS clearance) and meropenem (two-compartment, age / creatinine clearance on CL, weight on V1) drive an in vitro A. baumannii time-kill model (logistic growth to an isolate-specific maximal density, sigmoid Emax kill by unbound colistin with concentration- and time-dependent adaptive resistance, sigmoid Emax kill by unbound meropenem, and an isolate-specific interaction exponent INT). The kill model is run in parallel with the parameters of two meropenem-resistant reference strains (AB1845 and AB2092), each with EC50 values scaled by the isolate's MIC, and the two bacterial densities are averaged. Day-14 clinical failure is a logistic function of SOFA score, Charlson comorbidity index, age and whether the averaged bacterial count grew by at least 2 log10 CFU/mL over the first 24 h; day-14 death is a logistic function of SOFA score, Charlson comorbidity index and age."
  reference <- paste(
    "Aranzana-Climent V, van Os W, Nutman A, Lellouche J, Dishon-Benattar Y,",
    "Rakovitsky N, Daikos GL, Skiada A, Pavleas I, Durante-Mangoni E,",
    "Theuretzbacher U, Paul M, Carmeli Y, Friberg LE.",
    "Integration of individual preclinical and clinical anti-infective PKPD data",
    "to predict clinical study outcomes.",
    "Clin Transl Sci. 2024;17(7):e13870.",
    "doi:10.1111/cts.13870.",
    "Component models as run in the authors' Data S1 code: CMS/colistin PK from",
    "Kristoffersson AN et al. Clin Microbiol Infect. 2020;26:1644-1650",
    "(doi:10.1016/j.cmi.2020.03.016); meropenem PK from Li C et al.",
    "J Clin Pharmacol. 2006;46:1171-1178 (doi:10.1177/0091270006291035);",
    "A. baumannii time-kill model from Bian X et al. Antimicrob Agents Chemother",
    "(colistin combinations against carbapenem-resistant A. baumannii).",
    sep = " "
  )
  vignette <- "AranzanaCliment_2024_colistin_meropenem"
  # CMS doses (umol) enter CMS1 central; meropenem doses (mg) enter central_mero.
  dosing <- c("central", "central_mero")
  paper_specific_compartments <- c(
    "central_cms2",
    "peripheral1_cms2",
    "central_col",
    "central_mero",
    "peripheral1_mero",
    "cfu_1845",
    "cfu_2092"
  )
  paper_specific_parameters <- c(
    "crcl_slope_above130",
    "fada_1845",
    "fada_2092",
    "int_1845",
    "int_2092",
    "kada_1845",
    "kada_2092",
    "ofv_1845",
    "ofv_2092"
  )

  units <- list(
    time = "h",
    dosing = "umol (CMS, into central) and mg (meropenem, into central_mero)",
    concentration = "mg/L (colistin and meropenem); umol/L (CMS); CFU/mL and log10 CFU/mL (bacteria)"
  )

  compartmentData <- list(
    central = list(
      analyte = "colistimethate (CMS1, more fully sulfomethylated)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "colistimethate (CMS1, more fully sulfomethylated)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    central_cms2 = list(
      analyte = "colistimethate (CMS2, partially sulfomethylated)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_cms2 = list(
      analyte = "colistimethate (CMS2, partially sulfomethylated)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    central_col = list(analyte = "colistin", units = "umol", specimen = "plasma", verified = TRUE),
    central_mero = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_mero = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE),
    cfu_1845 = list(
      analyte = "Acinetobacter baumannii (AB1845 kill-model parameters)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    cfu_2092 = list(
      analyte = "Acinetobacter baumannii (AB2092 kill-model parameters)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. Drives the renal CMS clearance and the colistin clearance (CMS/colistin PK) and meropenem CL (power effect centred on 83 mL/min). In the CMS/colistin PK, values above 130 mL/min enter as 130 + 0.542839 * (CRCL - 130) (human_model_bian.cpp $MAIN); the meropenem model uses the uncapped value. The authors imputed CrCl between measurement occasions by next observation carried backward and after the last measurement by last observation carried forward (Methods, PK predictions). Source column CRCL.",
      source_name = "CRCL"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (exponent 0.99) on the meropenem central volume, reference 70 kg (Li 2006 model as coded in human_model_bian.cpp).",
      source_name = "WT"
    ),
    AGE = list(
      description = "Age at randomization",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect (exponent -0.34, reference 35 years) on meropenem CL, and linear term (0.0145 per year for clinical failure; 0.0302 per year for death) in the day-14 outcome logistic regressions (Table 2).",
      source_name = "age"
    ),
    MIC_COLISTIN = list(
      description = "Colistin MIC of the patient's A. baumannii isolate (broth microdilution)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Scales the colistin EC50 of each reference-strain kill model: EC50_i = EC50 * MIC_COLISTIN / MIC_ref, MIC_ref = 0.5 mg/L (AB1845) or 1 mg/L (AB2092) (Eq. 8). Table 1: median 0.75 mg/L, range 0.5-16. Source column MICC (mean of replicate MICs).",
      source_name = "MICC"
    ),
    MIC_MEROPENEM = list(
      description = "Meropenem MIC of the patient's A. baumannii isolate (broth microdilution)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Scales the meropenem EC50 of each reference-strain kill model: EC50_i = EC50 * MIC_MEROPENEM / MIC_ref, MIC_ref = 32 mg/L (AB1845) or 128 mg/L (AB2092) (Eq. 8). Table 1: median 80 mg/L, range 1-128. Source column MICM (mean of replicate MICs).",
      source_name = "MICM"
    ),
    SOFA = list(
      description = "Sequential Organ Failure Assessment score at study onset",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline (onset) value; linear term in both day-14 logistic regressions (Table 2). Table 1: median 6, range 0-16. Source column sofa_onset_total.",
      source_name = "sofa_onset_total"
    ),
    SCORE_CCI = list(
      description = "Charlson comorbidity index at study onset",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline (onset) value; linear term in both day-14 logistic regressions (Table 2). Table 1: median 2, range 0-12. Source column charlson_total.",
      source_name = "charlson_total"
    )
  )

  covariatesDataExcluded <- list(
    HEMODIALYSIS = list(
      description = "Hemodialysis at onset (1 = yes)",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Candidate predictor in the stepwise logistic regressions (Methods, Logistic regression model); not retained in either final model (Table 2).",
      source_name = "onset_hd_supp"
    ),
    CONSCIOUSNESS = list(
      description = "State of consciousness at onset (normal, new confusion, stupor/coma, background dementia)",
      units = "(categorical)",
      type = "categorical",
      reference_category = "Normal",
      notes = "Candidate predictor in the stepwise logistic regressions; not retained (Table 2).",
      source_name = "conscious_onset"
    ),
    INFECTION_SITE = list(
      description = "Site of infection (bloodstream, ventilator-associated / hospital-acquired pneumonia, urinary tract)",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = "Candidate predictor in the stepwise logistic regressions; not retained (Table 2).",
      source_name = "type_of_clinical_infection"
    ),
    RECENT_SURGERY = list(
      description = "Recent surgery (1 = yes, per the AIDA definition)",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = "Candidate predictor in the stepwise logistic regressions; not retained (Table 2).",
      source_name = "rf_recent_surgery"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 207L,
    n_studies = 1L,
    age_range = "17-94 years",
    age_median = "69 years (Table 1 prints '0.69'; the Figure 4 and 5 curves are consistent with about 68-69 years)",
    weight_range = NA_character_,
    weight_median = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "Critically ill adults in the AIDA randomized trial with hospital-acquired or ventilator-associated pneumonia (61.4%), bloodstream infection (34.3%) or urinary tract infection / urosepsis (4.3%) caused by carbapenem-non-susceptible, colistin-susceptible Acinetobacter baumannii. SOFA score median 6 (range 0-16); Charlson comorbidity index median 2 (0-12); 18.8% on hemodialysis. Clinical failure at day 14 in 78.7% and death by day 14 in 21.3%.",
    dose_range = "CMS 9 MU loading dose then 4.5 MU q12h as 30-min IV infusions (reduced when CrCl < 50 mL/min), alone (115 patients, 55.6%) or with meropenem 2 g q8h as 3-h IV infusions (92 patients, 44.4%; reduced in renal impairment).",
    regions = "Israel, Greece, Italy (AIDA trial centres)",
    isolates = "A. baumannii isolates: colistin MIC median 0.75 mg/L (0.5-16); meropenem MIC median 80 mg/L (1-128); in vivo fitness (untreated neutropenic mouse thigh burden at 24 h) median 8.76 log10 CFU/mL (5.23-10.1); FICI median 0.531.",
    notes = "Patients included in the colistin population PK dataset whose infecting pathogen was an A. baumannii strain with checkerboard data (Methods, Patient data; Table 1). The PK and kill-model parameters are those of the published component models as coded by the authors (Data S1); only the interaction exponents INT and the logistic-regression coefficients were estimated in this analysis."
  )

  ini({
    # ---- CMS / colistin PK (Kristoffersson 2020 AIDA model, as coded in Data S1
    # human_model_bian.cpp $PARAM). Typical values; the authors supplied each
    # patient's empirical Bayes estimates, whose variances are not reported.
    lcl_nonrenal <- fixed(log(5.49185)); label("CMS hydrolysis (nonrenal) clearance CLH, driving CMS1 -> CMS2 and CMS2 -> colistin (L/h)") # Data S1 human_model_bian.cpp: TVCLH = 5.49185
    cov_crcl_cl_renal <- fixed(0.338272); label("Renal CMS clearance per unit creatinine clearance, both in L/h (unitless)") # Data S1 human_model_bian.cpp: CRCLCL = 0.338272; CLR = CRCLCL * CLCR * 60/1000
    lvc <- fixed(log(1.52234)); label("CMS central volume V1, shared by CMS1 and CMS2 (L)") # Data S1 human_model_bian.cpp: TVV1 = 1.52234
    lvp <- fixed(log(12.9877)); label("CMS peripheral volume V2, shared by CMS1 and CMS2 (L)") # Data S1 human_model_bian.cpp: TVV2 = 12.9877
    lq <- fixed(log(603.98)); label("CMS1 inter-compartmental clearance Q (L/h)") # Data S1 human_model_bian.cpp: TVQ = 603.98
    lq_cms2 <- fixed(log(7.27948)); label("CMS2 inter-compartmental clearance Q2 (L/h)") # Data S1 human_model_bian.cpp: TVQ2 = 7.27948
    lcl_col <- fixed(log(3.03556)); label("Colistin apparent clearance CL/fm at a creatinine clearance of 80 mL/min (L/h)") # Data S1 human_model_bian.cpp: TVCLCO = 3.03556
    cov_crcl_cl_col <- fixed(0.181772); label("Fractional change in colistin CL/fm per L/h of creatinine clearance above 80 mL/min (1/(L/h))") # Data S1 human_model_bian.cpp: CRCLPOW = 0.181772; CLCO = TVCLCO * (1 + (CLCR - 80) * 60/1000 * CRCLPOW)
    lvc_col <- fixed(log(81.1823)); label("Colistin apparent volume V/fm (L)") # Data S1 human_model_bian.cpp: TVVCO = 81.1823
    crcl_slope_above130 <- fixed(0.542839); label("Slope applied to creatinine clearance above 130 mL/min in the CMS/colistin PK (unitless)") # Data S1 human_model_bian.cpp: CRCLLIN = 0.542839; if (CRCL > 130) CLCR = 130 + (CRCL - 130) * CRCLLIN

    # ---- Meropenem PK (Li 2006, as coded in Data S1 human_model_bian.cpp;
    # no random effects in the authors' code).
    lcl_mero <- fixed(log(14.6)); label("Meropenem CL at 35 years and creatinine clearance 83 mL/min (L/h)") # Data S1 human_model_bian.cpp: POP_CL = 14.6
    lvc_mero <- fixed(log(10.8)); label("Meropenem central volume V1 at 70 kg (L)") # Data S1 human_model_bian.cpp: POP_V1 = 10.8
    lq_mero <- fixed(log(18.6)); label("Meropenem inter-compartmental clearance Q (L/h)") # Data S1 human_model_bian.cpp: POP_Q = 18.6
    lvp_mero <- fixed(log(12.6)); label("Meropenem peripheral volume V2 (L)") # Data S1 human_model_bian.cpp: POP_V2 = 12.6
    cov_age_cl_mero <- fixed(-0.34); label("Power exponent of age / 35 years on meropenem CL (unitless)") # Data S1 human_model_bian.cpp: COV_CL_AGE = -0.34
    cov_crcl_cl_mero <- fixed(0.62); label("Power exponent of creatinine clearance / 83 mL/min on meropenem CL (unitless)") # Data S1 human_model_bian.cpp: COV_CL_CLCR = 0.62
    cov_wt_vc_mero <- fixed(0.99); label("Power exponent of weight / 70 kg on meropenem V1 (unitless)") # Data S1 human_model_bian.cpp: COV_V1_WT = 0.99

    # ---- Plasma protein binding (Methods, PD predictions)
    fu_col <- fixed(0.34); label("Unbound fraction of colistin in plasma (fraction)") # Methods, PD predictions: 0.34 (ref 17); Data S1 Ccol = (CST/VCO) * 1.163 * 0.34
    fu_mero <- fixed(0.98); label("Unbound fraction of meropenem in plasma (fraction)") # Methods, PD predictions: 0.98 (ref 18); Data S1 Cmer = (MEM_CENT/MV1) * 0.98

    # ---- A. baumannii time-kill model (Bian et al.), shared inputs
    inoculum <- fixed(1e6); label("Starting bacterial density at the first CMS dose (CFU/mL)") # Methods, PD predictions: 1 x 10^6 CFU/mL; Data S1 logistic_regression.R inoculum <- 10^6
    log10_cfumax <- fixed(8.76); label("Maximal bacterial density, set per isolate to its untreated mouse-thigh burden at 24 h; cohort median (log10 CFU/mL)") # Table 1: in vivo fitness at 24 h median 8.76 log10 CFU/mL (5.23-10.1); Methods: Bmax fixed per isolate to this value

    # ---- Strain AB1845 kill-model parameters (Data S1 run173.mod $PK and
    # logistic_regression.R create_input_data_per_strain('1845'))
    kgrow_1845 <- fixed(1.01); label("Bacterial growth rate constant, AB1845 (1/h)") # Data S1 run173.mod: TVKG = 1.01
    emax_col_1845 <- fixed(0.998); label("Maximal colistin kill rate, AB1845 (1/h)") # Data S1 run173.mod: TVEMAXCST = 0.998
    ec50_col_1845 <- fixed(0.374); label("Unbound colistin EC50 at the reference-strain MIC, AB1845 (mg/L)") # Data S1 run173.mod: TVEC50CST = MICC/0.5*0.374
    mic_ref_col_1845 <- fixed(0.5); label("Colistin MIC of reference strain AB1845 (mg/L)") # Methods Eq. 8: colistin MIC 0.5 mg/L for AB1845
    hill_col_1845 <- fixed(1.05); label("Colistin sigmoidicity factor, AB1845 (unitless)") # Data S1 run173.mod: TVGAMCST = 1.05
    fada_1845 <- fixed(3.60); label("Maximal adaptation factor on the colistin EC50, AB1845 (unitless)") # Data S1 run173.mod: TVFADA = 3.60
    kada_1845 <- fixed(0.156); label("Rate constant of colistin adaptation per unit unbound colistin concentration, AB1845 (L/mg/h)") # Data S1 run173.mod: TVKADA = 0.156
    emax_mero_1845 <- fixed(0.947); label("Maximal meropenem kill rate, AB1845 (1/h)") # Data S1 run173.mod: TVEMAXMEM = 0.947
    ec50_mero_1845 <- fixed(14.8); label("Unbound meropenem EC50 at the reference-strain MIC, AB1845 (mg/L)") # Data S1 run173.mod: TVEC50MEM = MICM/32*14.8
    mic_ref_mero_1845 <- fixed(32); label("Meropenem MIC of reference strain AB1845 (mg/L)") # Methods Eq. 8: meropenem MIC 32 mg/L for AB1845
    hill_mero_1845 <- fixed(0.773); label("Meropenem sigmoidicity factor, AB1845 (unitless)") # Data S1 run173.mod: TVGAMMEM = 0.773
    int_1845 <- 2.06; label("Colistin-meropenem interaction exponent INT with the AB1845 kill model; median of the isolate-specific estimates (unitless)") # Results, Drug interaction model: median INT 2.06 for AB1845 (Figure 2)

    # ---- Strain AB2092 kill-model parameters (Data S1 run174.mod $PK and
    # logistic_regression.R create_input_data_per_strain('2092'))
    kgrow_2092 <- fixed(0.640); label("Bacterial growth rate constant, AB2092 (1/h)") # Data S1 run174.mod: TVKG = 0.640
    emax_col_2092 <- fixed(4.66); label("Maximal colistin kill rate, AB2092 (1/h)") # Data S1 run174.mod: TVEMAXCST = 4.66
    ec50_col_2092 <- fixed(0.730); label("Unbound colistin EC50 at the reference-strain MIC, AB2092 (mg/L)") # Data S1 run174.mod: TVEC50CST = MICC/1*0.730
    mic_ref_col_2092 <- fixed(1); label("Colistin MIC of reference strain AB2092 (mg/L)") # Methods Eq. 8: colistin MIC 1 mg/L for AB2092
    hill_col_2092 <- fixed(1.55); label("Colistin sigmoidicity factor, AB2092 (unitless)") # Data S1 run174.mod: TVGAMCST = 1.55
    fada_2092 <- fixed(9.54); label("Maximal adaptation factor on the colistin EC50, AB2092 (unitless)") # Data S1 run174.mod: TVFADA = 9.54
    kada_2092 <- fixed(0.444); label("Rate constant of colistin adaptation per unit unbound colistin concentration, AB2092 (L/mg/h)") # Data S1 run174.mod: TVKADA = 0.444
    emax_mero_2092 <- fixed(0.095); label("Maximal meropenem kill rate, AB2092 (1/h)") # Data S1 run174.mod: TVEMAXMEM = 0.095
    ec50_mero_2092 <- fixed(13.5); label("Unbound meropenem EC50 at the reference-strain MIC, AB2092 (mg/L)") # Data S1 run174.mod: TVEC50MEM = MICM/128*13.5
    mic_ref_mero_2092 <- fixed(128); label("Meropenem MIC of reference strain AB2092 (mg/L)") # Methods Eq. 8: meropenem MIC 128 mg/L for AB2092
    hill_mero_2092 <- fixed(7.30); label("Meropenem sigmoidicity factor, AB2092 (unitless)") # Data S1 run174.mod: TVGAMMEM = 7.30
    int_2092 <- 3.44; label("Colistin-meropenem interaction exponent INT with the AB2092 kill model; median of the isolate-specific estimates (unitless)") # Results, Drug interaction model: median INT 3.44 for AB2092 (Figure 2)

    # ---- Model averaging of the two strain predictions (Data S1
    # logistic_regression.R: counts weighted by each INT fit's OFV share)
    ofv_1845 <- fixed(5324); label("Objective function value of the AB1845 INT fit, used as its averaging weight (unitless)") # Data S1 logistic_regression.R: ofv_1845 <- 5324
    ofv_2092 <- fixed(5670); label("Objective function value of the AB2092 INT fit, used as its averaging weight (unitless)") # Data S1 logistic_regression.R: ofv_2092 <- 5670

    # ---- Day-14 clinical failure logistic regression (Table 2)
    logit_ref_clinfail <- -1.62; label("Logit of day-14 clinical failure at SOFA 0, Charlson index 0, age 0 and growth below 2 log10 (unitless)") # Table 2, clinical failure 'Baseline' = -1.62 (SE 0.834)
    cov_sofa_clinfail <- 0.212; label("Log-odds of clinical failure per SOFA point (unitless)") # Table 2, clinical failure 'SOFA score' = 0.212 (SE 0.0702); aOR 1.24
    cov_cci_clinfail <- 0.178; label("Log-odds of clinical failure per Charlson comorbidity index point (unitless)") # Table 2, clinical failure 'Charlson comorbidity index' = 0.178 (SE 0.0936); aOR 1.19
    cov_age_clinfail <- 0.0145; label("Log-odds of clinical failure per year of age (1/year)") # Table 2, clinical failure 'Age' = 0.0145 (SE 0.00971); aOR 1.01
    cov_growth2_clinfail <- 0.697; label("Log-odds of clinical failure when predicted growth at 24 h is at least 2 log10 CFU/mL (unitless)") # Table 2, clinical failure '>=2-log10 bacterial growth predicted 24 h after first CMS dose' = 0.697 (SE 0.423); aOR 2.01

    # ---- Day-14 death logistic regression (Table 2)
    logit_ref_death <- -3.73; label("Logit of death by day 14 at SOFA 0, Charlson index 0 and age 0 (unitless)") # Table 2, death 'Baseline' = -3.73 (SE 0.845)
    cov_sofa_death <- 0.0964; label("Log-odds of death per SOFA point (unitless)") # Table 2, death 'SOFA score' = 0.0964 (SE 0.0527); aOR 1.10
    cov_cci_death <- 0.176; label("Log-odds of death per Charlson comorbidity index point (unitless)") # Table 2, death 'Charlson comorbidity index' = 0.176 (SE 0.0688); aOR 1.19
    cov_age_death <- 0.0302; label("Log-odds of death per year of age (1/year)") # Table 2, death 'Age' = 0.0302 (SE 0.0105); aOR 1.03
  })

  model({
    # ---- CMS / colistin PK. Creatinine clearance above 130 mL/min is damped
    # with slope crcl_slope_above130, then converted from mL/min to L/h.
    crcl_col <- CRCL
    if (CRCL > 130) crcl_col <- 130 + (CRCL - 130) * crcl_slope_above130
    crcl_lph <- crcl_col * 60 / 1000

    cl_nonrenal <- exp(lcl_nonrenal)
    cl_renal_cms <- cov_crcl_cl_renal * crcl_lph
    vc <- exp(lvc)
    vp <- exp(lvp)
    q1 <- exp(lq)
    q2 <- exp(lq_cms2)
    cl_col <- exp(lcl_col) * (1 + (crcl_col - 80) * 60 / 1000 * cov_crcl_cl_col)
    vc_col <- exp(lvc_col)

    # Hydrolysis rate constant CLH/V1 applies to CMS1 -> CMS2 in central and
    # peripheral compartments and to CMS2 central -> colistin (Data S1 $ODE).
    k_hyd <- cl_nonrenal / vc
    k_ren_cms <- cl_renal_cms / vc
    k12_cms1 <- q1 / vc
    k21_cms1 <- q1 / vp
    k12_cms2 <- q2 / vc
    k21_cms2 <- q2 / vp
    k_col <- cl_col / vc_col

    d/dt(central) <- -k_ren_cms * central - k_hyd * central - k12_cms1 * central + k21_cms1 * peripheral1
    d/dt(peripheral1) <- k12_cms1 * central - k21_cms1 * peripheral1 - k_hyd * peripheral1
    d/dt(central_cms2) <- k_hyd * central - k_hyd * central_cms2 - k_ren_cms * central_cms2 - k12_cms2 * central_cms2 + k21_cms2 * peripheral1_cms2
    d/dt(peripheral1_cms2) <- k_hyd * peripheral1 + k12_cms2 * central_cms2 - k21_cms2 * peripheral1_cms2
    d/dt(central_col) <- k_hyd * central_cms2 - k_col * central_col

    # ---- Meropenem PK
    cl_mero <- exp(lcl_mero) * (AGE / 35)^cov_age_cl_mero * (CRCL / 83)^cov_crcl_cl_mero
    vc_mero <- exp(lvc_mero) * (WT / 70)^cov_wt_vc_mero
    q_mero <- exp(lq_mero)
    vp_mero <- exp(lvp_mero)

    d/dt(central_mero) <- -(cl_mero / vc_mero) * central_mero - (q_mero / vc_mero) * central_mero + (q_mero / vp_mero) * peripheral1_mero
    d/dt(peripheral1_mero) <- (q_mero / vc_mero) * central_mero - (q_mero / vp_mero) * peripheral1_mero

    # ---- Concentrations. Colistin amounts are in umol; 1.163 mg/umol is the
    # colistin molar mass used in Data S1 (Ccol = CST/VCO * 1.163 * 0.34).
    Cc_cms <- (central + central_cms2) / vc
    Cc_col <- central_col / vc_col * 1.163
    Cc_mero <- central_mero / vc_mero
    Cc_col_unbound <- fu_col * Cc_col
    if (Cc_col_unbound < 0) Cc_col_unbound <- 0
    Cc_mero_unbound <- fu_mero * Cc_mero
    if (Cc_mero_unbound < 0) Cc_mero_unbound <- 0

    # ---- Kill model, run once with each reference strain's parameters.
    # EC50 scaled by the isolate MIC (Eq. 8); adaptive resistance on the
    # colistin EC50 (Eq. 4, t = time since the first CMS dose); combination
    # kill with interaction exponent INT (Eq. 5). A zero total effect is
    # replaced by 0.1 in the denominators as in Data S1 (the kill is 0 then).
    bmax <- 10^log10_cfumax

    ada_1845 <- 1 + fada_1845 * (1 - exp(-Cc_col_unbound * kada_1845 * t))
    ec50c_1845 <- ec50_col_1845 * MIC_COLISTIN / mic_ref_col_1845
    ec50m_1845 <- ec50_mero_1845 * MIC_MEROPENEM / mic_ref_mero_1845
    kcol_1845 <- emax_col_1845 * Cc_col_unbound^hill_col_1845 / ((ada_1845 * ec50c_1845)^hill_col_1845 + Cc_col_unbound^hill_col_1845)
    kmero_1845 <- emax_mero_1845 * Cc_mero_unbound^hill_mero_1845 / (ec50m_1845^hill_mero_1845 + Cc_mero_unbound^hill_mero_1845)
    ksum_1845 <- kcol_1845 + kmero_1845
    if (ksum_1845 == 0) ksum_1845 <- 0.1
    kcomb_1845 <- kmero_1845 * (1 + kcol_1845 / ksum_1845)^int_1845 + kcol_1845 * (1 + kmero_1845 / ksum_1845)^int_1845

    ada_2092 <- 1 + fada_2092 * (1 - exp(-Cc_col_unbound * kada_2092 * t))
    ec50c_2092 <- ec50_col_2092 * MIC_COLISTIN / mic_ref_col_2092
    ec50m_2092 <- ec50_mero_2092 * MIC_MEROPENEM / mic_ref_mero_2092
    kcol_2092 <- emax_col_2092 * Cc_col_unbound^hill_col_2092 / ((ada_2092 * ec50c_2092)^hill_col_2092 + Cc_col_unbound^hill_col_2092)
    kmero_2092 <- emax_mero_2092 * Cc_mero_unbound^hill_mero_2092 / (ec50m_2092^hill_mero_2092 + Cc_mero_unbound^hill_mero_2092)
    ksum_2092 <- kcol_2092 + kmero_2092
    if (ksum_2092 == 0) ksum_2092 <- 0.1
    kcomb_2092 <- kmero_2092 * (1 + kcol_2092 / ksum_2092)^int_2092 + kcol_2092 * (1 + kmero_2092 / ksum_2092)^int_2092

    d/dt(cfu_1845) <- (kgrow_1845 * (1 - cfu_1845 / bmax) - kcomb_1845) * cfu_1845
    d/dt(cfu_2092) <- (kgrow_2092 * (1 - cfu_2092 / bmax) - kcomb_2092) * cfu_2092
    cfu_1845(0) <- inoculum
    cfu_2092(0) <- inoculum

    # ---- Model-averaged bacterial density. Each strain's log10 count is
    # floored at -3 (Data S1 LOQ = log10(0.001)) and the counts are averaged
    # with weights proportional to each fit's OFV.
    log_cfu_1845 <- log10(max(cfu_1845, 1e-3))
    log_cfu_2092 <- log10(max(cfu_2092, 1e-3))
    w_1845 <- ofv_1845 / (ofv_1845 + ofv_2092)
    log_cfu <- log10(w_1845 * 10^log_cfu_1845 + (1 - w_1845) * 10^log_cfu_2092)
    dlog_cfu <- log_cfu - log10(inoculum)

    # ---- Day-14 outcome probabilities. The bacterial predictor is the
    # change from the inoculum read at t = 24 h after the first CMS dose;
    # the expression is evaluated at every time, so read it at t = 24.
    growth2 <- 0
    if (dlog_cfu >= 2) growth2 <- 1
    logit_clinfail <- logit_ref_clinfail + cov_sofa_clinfail * SOFA + cov_cci_clinfail * SCORE_CCI + cov_age_clinfail * AGE + cov_growth2_clinfail * growth2
    prob_clinical_success <- 1 - expit(logit_clinfail)
    logit_death <- logit_ref_death + cov_sofa_death * SOFA + cov_cci_death * SCORE_CCI + cov_age_death * AGE
    prob_death_d14 <- expit(logit_death)
  })
}
