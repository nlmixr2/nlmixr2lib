Baverel_2018_durvalumab_empirical <- function() {
  description <- "Two-compartment population PK model with parallel linear and Michaelis-Menten elimination for durvalumab (anti-PD-L1 IgG1) in adults with advanced solid tumours (Baverel 2018); empirical time-varying clearance model in which linear clearance changes with time after first dose through a sigmoid function, with baseline covariates"
  reference <- "Baverel PG, Dubois VFS, Jin CY, Zheng Y, Song X, Jin X, Mukhopadhyay P, Gupta A, Dennis PA, Ben Y, Vicini P, Roskos L, Narwal R. Population Pharmacokinetics of Durvalumab in Cancer Patients and Association With Longitudinal Biomarkers of Disease Status. Clin Pharmacol Ther. 2018;103(4):631-642. doi:10.1002/cpt.982"
  vignette <- "Baverel_2018_durvalumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on CL and V1 (Table 2 covariates 2 and 10), normalised to the population median 69.8 kg (Results equation; Table 1 median).",
      source_name = "WT"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Fractional-change effects (1 + theta * SEXF) on CL, V1 and V2 (Table 2 covariates 7, 9 and 11). Table 2 footnote: 'SEX is 1 for female', so the source column matches SEXF directly.",
      source_name = "SEX"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Proportional linear effect (1 + theta * (ALB - 38)) on linear CL (Table 2 covariate 1, negative), centred on the 38 g/L median baseline value. Baseline value in this model (Table 2 footnote: 'For the other two models tumor size and albumin at baseline were used').",
      source_name = "ALB"
    ),
    TUM_SLD = list(
      description = "Baseline target-lesion tumour size (sum of the longest diameters of target lesions)",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Proportional linear effect (1 + theta * (TUM_SLD - 74.8)) on linear CL (Table 2 covariate 6), centred on the 74.8 mm median baseline value. Baseline value in this model (Table 2 footnote). Tumour size was missing for 43.4% of patients (Table 1); the paper does not state how missing values entered the fit. Supplying the 74.8 mm median for a patient without a measurement removes the effect.",
      source_name = "tumor size"
    ),
    CRCL = list(
      description = "Creatinine clearance, raw mL/min (not BSA-normalised); estimating equation not stated in the source",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Proportional linear effect (1 + theta * (CRCL - 85.65)) on linear CL (Table 2 covariate 4), centred on the population median 85.65 mL/min (printed 85.7 in Table 1). Baseline value.",
      source_name = "CRCL"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator (1 = ECOG >= 1, 0 = ECOG 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG 0)",
      notes = "The paper codes the effect on the less common category ECOG = 0 (Table 2 covariate 5 'ECOG (0 score) on CL', negative; Supplementary categorical form TV * (1 + theta * z)), so the model applies (1 + theta * (1 - ECOG_GE1)). The typical patient has ECOG >= 1 (65.4% ECOG 1, 0.2% ECOG 2).",
      source_name = "ECOG"
    ),
    ADA_POS = list(
      description = "Post-baseline anti-drug-antibody positive indicator (1 = positive, 0 = negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA negative)",
      notes = "Fractional-change effect (1 + theta * ADA_POS) on linear CL (Table 2 covariate 3). Post-baseline ADA status is a per-subject binary, not time-varying (Table 1 footnote a). ADA status was missing for 14.9% of patients; the paper does not state how they were coded.",
      source_name = "ADA"
    ),
    SPDL1 = list(
      description = "Baseline soluble PD-L1 (not bound to durvalumab)",
      units = "pg/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Proportional linear effect (1 + theta * (SPDL1 - 124.8)) on Vmax (Table 2 covariate 8), centred on the 124.8 pg/mL median, as printed in the Results covariate equation. Table 2 labels the row 'sPD-L1 on Vmax (power)'; the printed equation is used (see vignette). Assay limit of detection 67.1 pg/mL (Supplementary Methods).",
      source_name = "sPDL1"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in the stepwise covariate search; not retained ('Other covariates, such as age and race, were not identified as influencing durvalumab PK').",
      source_name = "AGE"
    ),
    LDH = list(
      description = "Lactate dehydrogenase, baseline and time-varying",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a baseline covariate and as a time-varying covariate in the semimechanistic model; 'Time-changing LDH and NLR did not improve the model further and were not incorporated in the final model'.",
      source_name = "LDH"
    ),
    NLR = list(
      description = "Neutrophil-to-lymphocyte ratio, baseline and time-varying",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a baseline and time-varying covariate; not retained (Results, time-varying CL post-hoc analysis).",
      source_name = "NLR"
    )
  )

  compartmentData <- list(
    central = list(analyte = "durvalumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "durvalumab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 1409L,
    n_studies = 2L,
    n_observations = 7407L,
    age_range = "19-96 years",
    age_median = "62 years",
    weight_range = "34.0-149.1 kg",
    weight_median = "69.8 kg",
    sex_female_pct = 43.3,
    race_ethnicity = c(
      White = 71.0,
      Asian = 19.2,
      Black = 3.1,
      `Native Hawaiian or Pacific Islander` = 0.4,
      Multiracial = 0.1,
      `Other or missing` = 6.2
    ),
    disease_state = "Advanced solid tumours (all-comers; lung cancer n = 776, urothelial carcinoma n = 162, plus melanoma, head and neck, gastroesophageal, hepatocellular, pancreatic, ovarian, triple-negative breast and other tumours)",
    dose_range = "Durvalumab IV 0.1-10 mg/kg every 2 weeks, 15 mg/kg every 3 weeks and 20 mg/kg every 4 weeks (Study 1108); 10 mg/kg every 2 weeks (ATLANTIC)",
    regions = "Multinational",
    ecog = "ECOG 0: 34.1%; ECOG 1: 65.4%; ECOG 2: 0.2%; missing 0.4%",
    albumin_median = "38.0 g/L (range 20.0-57.1)",
    tumor_size_median = "74.8 mm (n = 797; 43.4% missing)",
    crcl_median = "85.7 mL/min (range 26.6-270.5)",
    spdl1_median = "124.8 pg/mL (range 67.1-3471)",
    ada_positive_pct = 3.1,
    notes = "Pooled Study 1108 (NCT01693562; phase 1/2 dose escalation and expansion, 977 patients, 6,001 samples) and ATLANTIC (NCT02087423; phase 2 NSCLC, 432 patients, 1,406 samples). Demographics from Table 1 and Supplementary Table S1."
  )

  dosing <- "central"

  ini({
    # Empirical time-varying CL model, Baverel 2018 Table 2 (second
    # column) and the Results covariate equation. Table 2 header 'omega (CV%)'
    # with footnote 'omega, standard deviation of omega' makes the printed
    # percent 100 * omega (the SD of eta), so the variance is (CV/100)^2.
    lcl <- log(0.249); label("Linear clearance CL for the typical patient (L/day)") # Table 2: CL = 0.249 L/day
    lvc <- log(3.50); label("Central volume of distribution V1 for the typical patient (L)") # Table 2: V1 = 3.50 L
    lvp <- log(3.20); label("Peripheral volume of distribution V2 for a male patient (L)") # Table 2: V2 = 3.20 L
    lq <- log(0.511); label("Intercompartmental clearance Q (L/day)") # Table 2: Q = 0.511 L/day
    lkm <- log(0.452); label("Michaelis-Menten constant Km (mg/L)") # Table 2: Km = 0.452 mg/L
    lvmax <- log(0.744); label("Maximum Michaelis-Menten elimination rate Vmax at the median sPD-L1 (mg/day)") # Table 2: Vmax = 0.744 mg/day

    # Covariate effects (Table 2 covariates 1-11; functional forms from the
    # Results equation and the Supplementary Methods)
    cov_alb_cl <- -0.0241; label("Fractional change in CL per g/L of albumin from 38 g/L (1/(g/L))") # Table 2 covariate 1: ALB on CL = -0.0241
    cov_wt_cl <- 0.369; label("Power exponent of body weight on CL (unitless)") # Table 2 covariate 2: WT on CL = 0.369
    cov_ada_pos_cl <- 0.308; label("Fractional change in CL for ADA-positive patients (unitless)") # Table 2 covariate 3: ADA on CL = 0.308
    cov_crcl_cl <- 0.00135; label("Fractional change in CL per mL/min of CRCL from 85.65 mL/min (1/(mL/min))") # Table 2 covariate 4: CRCL on CL = 0.00135
    cov_ecog0_cl <- -0.0763; label("Fractional change in CL for ECOG 0 vs ECOG >= 1 (unitless)") # Table 2 covariate 5: ECOG (0 score) on CL = -0.0763
    cov_tumsld_cl <- 0.00168; label("Fractional change in CL per mm of tumour size from 74.8 mm (1/mm)") # Table 2 covariate 6: tumor size on CL = 0.00168
    cov_sexf_cl <- -0.127; label("Fractional change in CL for female patients (unitless)") # Table 2 covariate 7: SEX on CL = -0.127
    cov_spdl1_vmax <- 0.00500; label("Fractional change in Vmax per pg/mL of sPD-L1 from 124.8 pg/mL (1/(pg/mL))") # Table 2 covariate 8: sPD-L1 on Vmax = 0.00500
    cov_sexf_vc <- -0.166; label("Fractional change in V1 for female patients (unitless)") # Table 2 covariate 9: SEX on V1 = -0.166
    cov_wt_vc <- 0.405; label("Power exponent of body weight on V1 (unitless)") # Table 2 covariate 10: WT on V1 = 0.405
    cov_sexf_vp <- -0.240; label("Fractional change in V2 for female patients (unitless)") # Table 2 covariate 11: SEX on V2 = -0.240

    # Empirical sigmoid change in CL with time after first dose (Methods,
    # 'Post-hoc analysis of time-varying CL'): CL_i = TVCL_cov * exp(EMPIRICAL)
    # * exp(eta_CL), EMPIRICAL(t) = Tmax * t^Lambda / (TC50^Lambda + t^Lambda).
    # Tmax is the log of the maximal fractional change; 1 - exp(-0.185) = 16.9%
    # mean decrease (Results).
    cl_time_max <- -0.185; label("Maximal change in log CL over time, Tmax (unitless)") # Table 2: Tmax = -0.185
    lcl_t50 <- log(173.1); label("Time after first dose at half the maximal change in CL, TC50 (day)") # Table 2: TC50 = 173.1 days
    cl_time_hill <- 1.817; label("Sigmoidicity of the time course of CL, Lambda (unitless)") # Table 2: Lambda = 1.817

    # Banded IIV block: CL-V1 and V1-V2 correlated, CL-V2 covariance zero.
    # omega CL = 0.285, V1 = 0.213, V2 = 0.376; correlations CL.V1 = 0.271
    # and V1.V2 = 0.627, so cov(CL,V1) = 0.271 * 0.285 * 0.213 = 0.016451 and
    # cov(V1,V2) = 0.627 * 0.213 * 0.376 = 0.050215.
    etalcl + etalvc + etalvp ~ c(
      0.081225,
      0.016451, 0.045369,
      fixed(0), 0.050215, 0.141376
    ) # Table 2: BSV CL 28.50%, V1 21.30%, V2 37.60%; correlation CL.V1 0.271, V1.V2 0.627

    # Additive IIV on Tmax; Table 2 reports it as an SD (not a CV%), so the
    # variance is 0.234^2.
    etacl_time_max ~ 0.054756 # Table 2: BSV Tmax omega (SD) = 0.234

    propSd <- 0.214; label("Proportional residual error (fraction)") # Table 2: proportional sigma = 21.40%
    addSd <- 0.371; label("Additive residual error (ug/mL)") # Table 2: additive sigma = 0.371 ug/mL
  })
  model({
    # Covariate model with the functional forms of the Baverel 2018 Results
    # equation, applied to baseline covariates. Time t is time after the first
    # dose, so the first dose must be at t = 0. Categorical effects use
    # the Supplementary Methods form TV * (1 + theta * z), z being the less
    # common category (female, ECOG 0, ADA positive).
    ecog0 <- 1 - ECOG_GE1
    cl_t50 <- exp(lcl_t50)
    cl <- exp(lcl + etalcl) *
      (1 + cov_ada_pos_cl * ADA_POS) *
      (1 + cov_alb_cl * (ALB - 38)) *
      (1 + cov_crcl_cl * (CRCL - 85.65)) *
      (1 + cov_ecog0_cl * ecog0) *
      (1 + cov_sexf_cl * SEXF) *
      (1 + cov_tumsld_cl * (TUM_SLD - 74.8)) *
      (WT / 69.8)^cov_wt_cl *
      exp((cl_time_max + etacl_time_max) * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))
    vc <- exp(lvc + etalvc) * (1 + cov_sexf_vc * SEXF) * (WT / 69.8)^cov_wt_vc
    vp <- exp(lvp + etalvp) * (1 + cov_sexf_vp * SEXF)
    q <- exp(lq)
    km <- exp(lkm)
    vmax <- exp(lvmax) * (1 + cov_spdl1_vmax * (SPDL1 - 124.8))

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Dose in mg and volumes in L give mg/L = ug/mL; Km is in mg/L.
    Cc <- central / vc
    d/dt(central) <- -kel * central - vmax * Cc / (km + Cc) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc ~ prop(propSd) + add(addSd)
  })
}
