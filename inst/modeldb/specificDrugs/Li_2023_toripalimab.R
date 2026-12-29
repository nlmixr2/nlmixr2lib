Li_2023_toripalimab <- function() {
  description <- paste0(
    "Two-compartment population PK model for toripalimab (humanized anti-PD-1 ",
    "IgG4 monoclonal antibody) with zero-order IV infusion and sigmoidal Emax ",
    "time-varying clearance in adults with advanced solid tumors or lymphoma ",
    "(Li 2023; 1,014 patients across 13 clinical studies, 10,430 serum PK ",
    "observations, monotherapy and platinum-based chemotherapy combination)."
  )
  reference <- paste(
    "Li L, Qu J, Song M, Zhao Q, Yang Y, Tan X, Hu Y, Li J, Lin Y, Feng H,",
    "Yao S, Keegan P, Chen M. Flat dose regimen of toripalimab based on",
    "model-informed drug development approach. Front Pharmacol. 2023 Jan",
    "13;13:1069818 (eCollection 2022). doi:10.3389/fphar.2022.1069818.",
    "PMID: 36712659. PMCID: PMC9880172.",
    "Final PopPK model parameters from Table 1 and Table 1 footnote equations;",
    "study overview from Supplementary Table S1.",
    sep = " "
  )
  vignette <- "Li_2023_toripalimab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "toripalimab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "toripalimab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power scaling (WT / 64)^0.097 on CL and (WT / 64)^0.488 on V1",
        "(Li 2023 Table 1 and Table 1 footnote equations). The Table 1",
        "equation denominator is 64 kg, whereas the forest-plot reference",
        "patient prose quotes 63.5 kg (mean 65 kg, range 31.6-164 kg;",
        "5th-95th percentiles 46.6-89.4 kg); the equation value 64 kg is used."
      ),
      source_name = "BWT"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power scaling (ALB / 43.7)^(-0.676) on CL (Li 2023 Table 1 and",
        "Table 1 footnote equations). The Table 1 equation denominator is",
        "43.7 g/L, whereas the forest-plot reference patient prose quotes",
        "43.6 g/L (5th-95th percentiles 34.0-49.6 g/L, Figure 1A); the",
        "equation value 43.7 g/L is used. Already in canonical SI g/L."
      ),
      source_name = "BALB"
    ),
    LDH = list(
      description = "Baseline serum lactate dehydrogenase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power scaling (LDH / 199)^0.161 on CL (Li 2023 Table 1 and Table 1",
        "footnote equations). The Table 1 equation denominator is 199 U/L,",
        "whereas the forest-plot reference patient prose quotes 198 U/L",
        "(5th-95th percentiles 135-621 U/L, Figure 1A); the equation value",
        "199 U/L is used."
      ),
      source_name = "BLDH"
    ),
    CRCL = list(
      description = "Baseline Cockcroft-Gault estimated creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Raw Cockcroft-Gault creatinine clearance in mL/min (not",
        "BSA-normalized; Li 2023 Methods: estimated using the",
        "Cockcroft-Gault formula from serum creatinine). Power scaling",
        "(CRCL / 94.31)^0.226 on CL (Li 2023 Table 1 and Table 1 footnote",
        "equations). Forest-plot reference patient prose quotes 94.3 mL/min",
        "(5th-95th percentiles 53.3-153.3 mL/min, Figure 1A); the equation",
        "value 94.31 mL/min is used."
      ),
      source_name = "CRCL"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male; 62% of the analysis set; females N = 389, 38%, Figure 1A)",
      notes = paste(
        "Proportional multiplicative effect (1 + cov_sexf_cl * SEXF) on CL",
        "per Li 2023 Methods categorical covariate equation and confirmed",
        "by Figure 1A (Female effect 0.81 [0.77-0.85] = 1 - 0.19)."
      ),
      source_name = "Sex (Female)"
    ),
    ADA_POS = list(
      description = "Anti-drug antibody positive status indicator (1 = positive, 0 = negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA-negative; ADA-positive N = 111, 11%, Figure 1A)",
      notes = paste(
        "Proportional multiplicative effect (1 + cov_ada_pos_cl * ADA_POS)",
        "on CL per Li 2023 Methods categorical covariate equation and",
        "confirmed by Figure 1A (ADA Positive effect 1.19 [1.10-1.28] =",
        "1 + 0.191)."
      ),
      source_name = "ADA"
    ),
    RACE_WHITE = list(
      description = "Indicator for White race (1 = White, 0 = non-White)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Asian reference when both RACE_WHITE = 0 and RACE_OTHER = 0; White N = 106, 11%, Figure 1C)",
      notes = paste(
        "Proportional multiplicative effect (1 + cov_race_white_vc * RACE_WHITE)",
        "on V1 per Li 2023 Methods categorical covariate equation and",
        "confirmed by Figure 1C (White effect 0.77 [0.71-0.83] = 1 - 0.23).",
        "Mutually exclusive with RACE_OTHER; reference race is Asian (~88%)."
      ),
      source_name = "White Race"
    ),
    RACE_OTHER = list(
      description = "Indicator for Other race category (1 = Other, 0 = Asian or White)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Asian reference when both RACE_WHITE = 0 and RACE_OTHER = 0; Others N = 17, 1%, Figure 1C)",
      notes = paste(
        "Proportional multiplicative effect (1 + cov_race_other_vc * RACE_OTHER)",
        "on V1 per Li 2023 Methods categorical covariate equation and",
        "confirmed by Figure 1C (Others effect 0.67 [0.61-0.74] = 1 - 0.327).",
        "Mutually exclusive with RACE_WHITE; reference race is Asian (~88%)."
      ),
      source_name = "Other Race"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      notes = "Screened in SCM forward addition / backward elimination and not retained in the final model (Li 2023 Methods and Results)."
    ),
    ALP = list(
      description = "Baseline alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      notes = "Screened in SCM and not retained in the final model (Li 2023 Methods)."
    ),
    AST = list(
      description = "Baseline aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened in SCM and not retained in the final model (Li 2023 Methods, source name BAST)."
    ),
    ALT = list(
      description = "Baseline alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened in SCM and not retained in the final model (Li 2023 Methods, source name BALT)."
    ),
    TBIL = list(
      description = "Baseline total bilirubin",
      units = "not stated",
      type = "continuous",
      notes = "Screened in SCM and not retained in the final model (Li 2023 Methods, source name BILI)."
    ),
    TUM_SLD = list(
      description = "Baseline tumor burden (sum of longest diameters of all target lesions)",
      units = "mm",
      type = "continuous",
      notes = "Screened in SCM and not retained in the final model (Li 2023 Methods, source name TUBURBL)."
    ),
    ECOG = list(
      description = "Eastern Cooperative Oncology Group performance status (0 vs not 0)",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened in SCM and not retained in the final PopPK model (Li 2023 Methods)."
    ),
    CONMED_CHEMO = list(
      description = "Combination platinum-based chemotherapy treatment indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in SCM (source name COMBOTRT) and not retained in the final PopPK model (Li 2023 Methods)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1014L,
    n_studies = 13L,
    n_observations = 10430L,
    weight_range = "31.6-164 kg (mean 65 kg; median 63.5-64 kg; 5th-95th percentiles 46.6-89.4 kg)",
    sex_female_pct = 38.4,
    race_ethnicity = c(Asian = 87.9, White = 10.5, Other = 1.7),
    ada_positive_pct = 10.9,
    albumin_summary = "median 43.6-43.7 g/L (5th-95th percentiles 34.0-49.6 g/L, Figure 1A)",
    ldh_summary = "median 198-199 U/L (5th-95th percentiles 135-621 U/L, Figure 1A)",
    crcl_summary = "median 94.3-94.31 mL/min (5th-95th percentiles 53.3-153.3 mL/min, Figure 1A)",
    disease_state = paste(
      "Advanced solid tumors and lymphoma across 13 clinical studies:",
      "advanced melanoma, urothelial carcinoma, gastric cancer, esophageal",
      "squamous cell carcinoma, nasopharyngeal carcinoma, non-small-cell",
      "lung cancer, head and neck squamous cell carcinoma, triple-negative",
      "breast cancer, neuroendocrine tumors, sarcoma, and lymphoma."
    ),
    dose_range = "0.3-10 mg/kg IV Q2W; 80-480 mg flat IV Q2W; 240 mg or 360 mg flat IV Q3W (monotherapy or with platinum-based chemotherapy)",
    regions = "Predominantly China (12 studies: CT1-CT9, CT12, CT14, CT15/JUPITER-02) plus United States (TAB001-01)",
    notes = paste(
      "Study-level enrollment and observation counts are listed in",
      "Supplementary Table S1 (13 clinical studies; 1,014 evaluable patients;",
      "10,430 measurable PK observations). Reference patient for covariate",
      "scaling: Asian male, BWT 64 kg, BALB 43.7 g/L, BLDH 199 U/L,",
      "CRCL 94.31 mL/min, ADA-negative (Table 1 footnote equations;",
      "Results prose quotes 63.5 kg, 43.6 g/L, 198 U/L, 94.3 mL/min).",
      "Subgroup counts from Figure 1A/1C: Female N = 389 (38%), ADA-positive",
      "N = 111 (11%), White N = 106 (11%), Others N = 17 (1%)."
    )
  )

  ini({
    # Structural PK parameters at the reference patient (Asian male, 64 kg,
    # ALB 43.7 g/L, LDH 199 U/L, CRCL 94.31 mL/min, ADA-negative) at t = 0.
    # Units kept directly in mL and mL/h matching Li 2023 Table 1; Cc scales
    # mg/mL by 1000 to report ug/mL.
    lcl <- log(14.9); label("Baseline clearance at t = 0 for reference patient (mL/h)") # Table 1 'CLTV (mL/h)' = 14.9 (%RSE 2)
    lvc <- log(3710); label("Central volume of distribution for reference patient (mL)") # Table 1 'V1 (mL)' = 3,710 (%RSE 3)
    lq  <- log(36.5); label("Intercompartmental clearance (mL/h)") # Table 1 'QTV (mL/h)' = 36.5 (%RSE 73)
    lvp <- log(796);  label("Peripheral volume of distribution (mL)") # Table 1 'V2TV (mL)' = 796 (%RSE 16)

    # Sigmoidal Emax time-varying clearance (Li 2023 Methods and Table 1):
    #   CL(t) = CL_base * exp(Emax_i * t^Gamma / (T50^Gamma + t^Gamma))
    #   Emax_i = Emax_TV + eta_Emax (additive normal IIV per Methods).
    cl_time_max  <- -0.444;    label("EmaxTV; maximal change in log-CL as t approaches infinity (unitless)") # Table 1 'EmaxTV' = -0.444 (%RSE 11)
    lcl_t50      <- log(1580); label("T50; time at 50% of maximal clearance change (h)") # Table 1 'T50 (h)' = 1,580 (%RSE 17)
    cl_time_hill <- 1.32;      label("Gamma; Hill sigmoidicity exponent for time-varying clearance (unitless)") # Table 1 'Gamma' = 1.32 (%RSE 14)

    # Covariate effects on CL (Table 1 and Table 1 footnote equations).
    # Continuous covariates enter as (cov / ref)^theta; categorical covariates
    # enter as (1 + theta * indicator), verified against Figure 1A.
    cov_ada_pos_cl <- 0.191;  label("ADA-positive fractional change on CL vs ADA-negative reference (fraction)") # Table 1 'CLADA' = 0.191 (%RSE 24)
    cov_ldh_cl     <- 0.161;  label("Baseline LDH power exponent on CL, LDH/199 scaling (unitless)") # Table 1 'CLLDH' = 0.161 (%RSE 13)
    cov_sexf_cl    <- -0.19;  label("Female fractional change on CL vs male reference (fraction)") # Table 1 'CLFemale' = -0.19 (%RSE 11)
    cov_alb_cl     <- -0.676; label("Baseline albumin power exponent on CL, ALB/43.7 scaling (unitless)") # Table 1 'CLAlbumin' = -0.676 (%RSE 15)
    cov_wt_cl      <- 0.097;  label("Baseline body weight power exponent on CL, WT/64 scaling (unitless)") # Table 1 'CLWeight' = 0.097 (%RSE 65)
    cov_crcl_cl    <- 0.226;  label("Baseline creatinine clearance power exponent on CL, CRCL/94.31 scaling (unitless)") # Table 1 'CLCRCL' = 0.226 (%RSE 17)

    # Covariate effects on V1 (Table 1 and Table 1 footnote equations).
    # Verified against Figure 1C (White 0.77, Others 0.67, Weight 0.86-1.18).
    cov_race_white_vc <- -0.23;  label("White race fractional change on V1 vs Asian reference (fraction)") # Table 1 'V1White Race' = -0.23 (%RSE 13)
    cov_race_other_vc <- -0.327; label("Other race fractional change on V1 vs Asian reference (fraction)") # Table 1 'V1Other Race' = -0.327 (%RSE 10)
    cov_wt_vc         <- 0.488;  label("Baseline body weight power exponent on V1, WT/64 scaling (unitless)") # Table 1 'V1Weight' = 0.488 (%RSE 18)

    # Inter-individual variability (Table 1 Random Effects).
    # Table 1 reports %CV for CL (31%), V1 (27%), Emax (39%) and correlation
    # between CL and V1 (39%), alongside variance-scale 95% CIs:
    #   CL: log(0.31^2 + 1) = 0.09176 (95% CI 0.075-0.111, midpoint 0.093)
    #   V1: log(0.27^2 + 1) = 0.07036 (95% CI 0.031-0.118, midpoint 0.0745)
    #   cov(CL, V1): 0.39 * sqrt(0.09176 * 0.07036) = 0.03134 (95% CI 0.018-0.047, midpoint 0.0325)
    #   Emax (additive normal): 0.39^2 = 0.1521 (95% CI 0.080-0.22, midpoint 0.150)
    etalcl + etalvc ~ c(0.09176,
                        0.03134, 0.07036) # Table 1 'IIV on CL' 31% CV, 'IIV on V1' 27% CV, 'Correlation CL and V1' 39%
    etacl_time_max ~ 0.1521 # Table 1 'IIV on Emax' 39% CV (additive normal variance 0.39^2; 95% CI 0.080-0.22)

    # Proportional residual error (Table 1: 19% CV; variance 95% CI 0.0308-0.0423).
    propSd <- 0.19; label("Proportional residual error SD (fraction)") # Table 1 'Proportional error' = 19% CV (%RSE 4)
  })

  model({
    # 1. Time-varying clearance multiplier (Li 2023 Methods and Table 1).
    # Additive IIV on Emax per Methods: Emax_i = Emax_TV + eta_Emax.
    cl_time_max_i <- cl_time_max + etacl_time_max
    cl_t50 <- exp(lcl_t50)
    td_cl <- exp(cl_time_max_i * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))

    # 2. Individual PK parameters (Table 1 footnote equations).
    cl <- exp(lcl + etalcl) * td_cl *
      (1 + cov_ada_pos_cl * ADA_POS) *
      (LDH / 199)^cov_ldh_cl *
      (1 + cov_sexf_cl * SEXF) *
      (ALB / 43.7)^cov_alb_cl *
      (WT / 64)^cov_wt_cl *
      (CRCL / 94.31)^cov_crcl_cl

    vc <- exp(lvc + etalvc) *
      (1 + cov_race_white_vc * RACE_WHITE) *
      (1 + cov_race_other_vc * RACE_OTHER) *
      (WT / 64)^cov_wt_vc

    q <- exp(lq)
    vp <- exp(lvp)

    # 3. Two-compartment micro-constants (1/h).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system (amounts in mg, time in h).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Serum concentration: central (mg) * 1000 (ug/mg) / vc (mL) = ug/mL.
    Cc <- central * 1000 / vc
    Cc ~ prop(propSd)
  })
}
