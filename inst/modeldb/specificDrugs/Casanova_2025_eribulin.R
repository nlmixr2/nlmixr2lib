Casanova_2025_eribulin <- function() {
  description <- paste(
    "Three-compartment IV population PK model for eribulin in pooled pediatric",
    "(n = 83, aged 2-17 years with relapsed/refractory solid tumors or sarcomas)",
    "and adult (n = 478, advanced solid tumors or soft tissue sarcoma) cancer",
    "patients across 12 clinical studies (Casanova 2025). Linear elimination",
    "from the central compartment with fixed allometric body weight scaling",
    "referenced to 67 kg (0.75 on CL, Q2, Q3; 1 on V1, V2, V3) and power",
    "effects of serum albumin (exponent 0.734, reference 4.1 g/dL) and total",
    "bilirubin (exponent -0.143, reference 0.43 mg/dL) on CL. Diagonal",
    "log-normal IIV on CL, V1, Q3, and V3; proportional residual error",
    "stratified between Phase 1 studies beyond 1.5 h post-dose (18.6% CV) and",
    "Phase 2/3 studies or early post-dose samples at or before 1.5 h (45.5%",
    "CV). Doses must be supplied in mg of eribulin free base (1.4 mg/m^2",
    "eribulin mesylate equals 1.24 mg/m^2 eribulin free base).",
    sep = " "
  )
  reference <- paste(
    "Casanova M, Albert CM, Bautista F, Borinstein SC, Bradfield S,",
    "Bukowinski A, Campbell-Hewson Q, Hawkins DS, Kim A, Milano GM,",
    "Marshall LV, Pinto N, Pratilas CA, Rubio-San-Simon A, Windsor R,",
    "Majid O, Scott R, Jia Y, Paoletti C, Kontny U. Efficacy, safety, and",
    "pharmacokinetics of eribulin as monotherapy or in combination with",
    "irinotecan for patients with pediatric rhabdomyosarcoma,",
    "non-rhabdomyosarcoma soft tissue sarcoma, or Ewing sarcoma.",
    "ESMO Open. 2025;10(2):104129. doi:10.1016/j.esmoop.2024.104129.",
    "PMID: 39908698; PMCID: PMC11847257.",
    "Population PK estimates from Supplementary Appendix Table S5; extends the",
    "adult three-compartment eribulin PK structure of Majid O et al. (2014)",
    "J Clin Pharmacol 54(10):1134-1143 (doi:10.1002/jcph.315).",
    sep = " "
  )
  vignette <- "Casanova_2025_eribulin"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  # Each ODE state holds eribulin free-base amount in mg. Dividing central (mg)
  # by vc (L) yields mg/L; multiplying by 1000 yields ng/mL (ug/L), matching
  # the AUC units (ng*h/mL) reported in Casanova 2025 and Supplementary Table 6.
  compartmentData <- list(
    central = list(
      analyte = "eribulin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "eribulin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "eribulin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric body weight scaling referenced to 67 kg (Supplementary",
        "Table 5): (WT/67)^0.75 on CL, Q2, and Q3; linear (WT/67) on V1, V2,",
        "and V3. Pediatric pooled PK cohort (n = 83, Supplementary Table 4):",
        "median 42 kg, mean 42.9 kg (SD 20.8), range 9.3-92.9 kg."
      ),
      source_name = "WGT"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Canonical register unit is g/L (SI). Supplementary Table 5 calibrates",
        "the CL power term in g/dL as (ALB/4.1)^0.734; model() converts inline",
        "via alb_gdl <- ALB * 0.1. Pediatric pooled PK cohort (n = 83,",
        "Supplementary Table 4): median 42 g/L, mean 40.9 g/L (SD 5.30),",
        "range 21-54 g/L."
      ),
      source_name = "ALB"
    ),
    TBILI = list(
      description = "Total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Canonical register unit is umol/L (SI; 1 mg/dL = 17.1 umol/L).",
        "Supplementary Table 5 calibrates the CL power term in mg/dL as",
        "(BILI/0.43)^(-0.143); model() converts inline via",
        "tbili_mgdl <- TBILI / 17.1. Pediatric pooled PK cohort (n = 83,",
        "Supplementary Table 4, where the table header misprints the unit as",
        "IU/L): median 0.351 mg/dL (6.00 umol/L), mean 0.432 mg/dL (SD 0.309),",
        "range 0.100-2.300 mg/dL (1.71-39.33 umol/L)."
      ),
      source_name = "BILI"
    ),
    STUDY_PHASE2 = list(
      description = "Pooled phase II study-stratum indicator (residual-error switch)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (with STUDY_PHASE3 = 0 selects the Phase 1 residual-error stratum for TAD > 1.5 h)",
      notes = paste(
        "Selects the proportional residual-error stratum only; touches no",
        "structural or covariate parameter. Set STUDY_PHASE2 = 1 for phase II",
        "studies (Studies 207, 217, 223, and Phase II of Study 213) to select",
        "the higher proportional error (sigma^2 = 0.207, 45.5% CV). Set both",
        "STUDY_PHASE2 = 0 and STUDY_PHASE3 = 0 for phase I studies (Studies",
        "101-110, 113, and Phase I of Study 213), where TAD > 1.5 h uses",
        "sigma^2 = 0.0347 (18.6% CV) and TAD <= 1.5 h uses sigma^2 = 0.207."
      ),
      source_name = "Phase 2/3 studies"
    ),
    STUDY_PHASE3 = list(
      description = "Pooled phase III study-stratum indicator (residual-error switch)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (with STUDY_PHASE2 = 0 selects the Phase 1 residual-error stratum for TAD > 1.5 h)",
      notes = paste(
        "Selects the proportional residual-error stratum only; touches no",
        "structural or covariate parameter. Set STUDY_PHASE3 = 1 for the phase",
        "III adult sarcoma trial (Study 309) to select the higher proportional",
        "error (sigma^2 = 0.207, 45.5% CV). See STUDY_PHASE2 for the full",
        "phase-and-TAD residual-error switch."
      ),
      source_name = "Phase 2/3 studies"
    )
  )

  # Covariates summarized in Supplementary Table 4 and/or screened in the
  # pooled popPK covariate analysis (main text Pharmacokinetics section) but
  # not retained in the final model.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Pediatric PK cohort (n = 83, Supplementary Table 4): median 13 years, mean 11.4 (SD 4.3), range 2-17 years. Screened and found not to affect eribulin PK after weight scaling (main text Pharmacokinetics).",
      source_name = "Age"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Pediatric PK cohort (n = 83, Supplementary Table 4): 36 female (43.4%), 47 male (56.6%). Screened and found not to affect eribulin PK (main text Pharmacokinetics).",
      source_name = "Gender"
    ),
    WHO_PS = list(
      description = "ECOG / WHO performance status score (0, 1, or 2)",
      units = "(count)",
      type = "categorical",
      reference_category = "0",
      notes = "Pediatric PK cohort (n = 83, derived from Lansky/Karnofsky score, Supplementary Table 4): ECOG 0 (n = 52), 1 (n = 25), 2 (n = 6). Screened and found not to affect eribulin PK.",
      source_name = "ECOG status"
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Pediatric PK cohort (n = 83, Supplementary Table 4): median 57.3 mL/min, mean 110.9 mL/min, range 38.5-382 mL/min. Renal function did not appear to affect eribulin PK.",
      source_name = "Creatinine clearance"
    ),
    ALP = list(
      description = "Serum alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Pediatric PK cohort (n = 61 with available data, Supplementary Table 4): median 169 IU/L, mean 185 (SD 97.4), range 70-661 IU/L. Not retained in the final model (unlike the adult-only Majid 2014 model).",
      source_name = "ALP"
    ),
    ALT = list(
      description = "Serum alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Pediatric PK cohort (n = 83, Supplementary Table 4): median 20 IU/L, mean 35.1 (SD 91.1), range 5-836 IU/L. Not retained in the final model.",
      source_name = "ALT"
    ),
    AST = list(
      description = "Serum aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Pediatric PK cohort (n = 83, Supplementary Table 4): median 26 IU/L, mean 32.6 (SD 34.5), range 7-318 IU/L. Not retained in the final model.",
      source_name = "AST"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 561L,
    n_studies = 12L,
    n_pediatric_subjects = 83L,
    n_adult_subjects = 478L,
    age_range = "Pediatric PK cohort (n = 83): 2-17 years (median 13, mean 11.4, SD 4.3; Supplementary Table 4); pooled with 478 adults from Phase I/II/III solid-tumor and STS trials",
    weight_range = "Pediatric PK cohort (n = 83): 9.3-92.9 kg (median 42, mean 42.9, SD 20.8; Supplementary Table 4); pooled reference weight 67 kg (Supplementary Table 5)",
    sex_female_pct = 43.4,
    disease_state = "Relapsed/refractory pediatric solid tumors and sarcomas (RMS, NRSTS, EWS; n = 83: 59 STS, 24 other) pooled with adult advanced/metastatic STS (n = 378) and adult advanced solid tumors (n = 100)",
    dose_range = "Pediatric: 1.1, 1.4, or 1.8 mg/m^2 IV eribulin mesylate on days 1 and 8 of 21-day cycles (RP2D 1.4 mg/m^2 eribulin mesylate = 1.24 mg/m^2 eribulin free base, monotherapy or plus irinotecan 20-40 mg/m^2 days 1-5 or 100-125 mg/m^2 days 1 and 8). Adult: Phase I solid tumor and Phase II/III STS dosing (1.4 mg/m^2 mesylate days 1 and 8 q21d).",
    regions = "United States (Study 223, COG; Study 113), Europe (Study 213: France, Germany, Italy, Poland, Spain, UK), and global/Japan adult trials (Studies 207, 217, 309, 101-110)",
    co_medication = "Concomitant irinotecan in Study 213 (n = 40); did not affect eribulin PK",
    hepatic_function = "Pediatric PK cohort (n = 83, Supplementary Table 4): albumin median 42 g/L (range 21-54), total bilirubin median 0.351 mg/dL (range 0.100-2.300)",
    renal_function = "Pediatric PK cohort (n = 83, Supplementary Table 4): creatinine clearance median 57.3 mL/min (range 38.5-382)",
    notes = paste(
      "Pooled population PK analysis in NONMEM 7.4.3 across 83 pediatric",
      "patients (Study 113 n = 22, Study 223 n = 21, Study 213 phases 1 and 2",
      "n = 40), 378 adult STS patients (Study 207 n = 125, Study 217 n = 42,",
      "Study 309 n = 211), and 100 adult phase I advanced solid tumor patients",
      "(Studies 101 n = 26, 102 n = 17, 105 n = 12, 108 n = 14, 109 n = 10,",
      "110 n = 21). Sex percentage reflects the tabulated pediatric PK cohort",
      "(36/83 female; Supplementary Table 4); adult pooled sex/age/weight",
      "demographics are not tabulated in Casanova 2025."
    )
  )

  ini({
    # =========================================================================
    # Structural PK parameters -- Casanova 2025 Supplementary Table 5
    # Reference subject: WT = 67 kg, ALB = 4.1 g/dL (41 g/L),
    # TBILI = 0.43 mg/dL (7.353 umol/L). Doses in mg eribulin free base.
    # =========================================================================
    lcl  <- log(2.89); label("Clearance CL at WT 67 kg, ALB 41 g/L, TBILI 7.353 umol/L (L/h)") # Supplementary Table 5: Theta_CL = 2.89 L/h (2.47% RSE, 95% CI 2.75-3.03)
    lvc  <- log(4.08); label("Central volume of distribution V1 at WT 67 kg (L)")               # Supplementary Table 5: Theta_V1 = 4.08 L (2.60% RSE, 95% CI 3.87-4.29)
    lq   <- log(2.08); label("Intercompartmental clearance Q2, central to peripheral1 (L/h)")   # Supplementary Table 5: Theta_Q2 = 2.08 L/h (8.89% RSE, 95% CI 1.72-2.44)
    lvp  <- log(2.03); label("First peripheral volume of distribution V2 at WT 67 kg (L)")      # Supplementary Table 5: Theta_V2 = 2.03 L (6.11% RSE, 95% CI 1.79-2.27)
    lq2  <- log(5.31); label("Intercompartmental clearance Q3, central to peripheral2 (L/h)")   # Supplementary Table 5: Theta_Q3 = 5.31 L/h (2.82% RSE, 95% CI 5.02-5.60)
    lvp2 <- log(106);  label("Second peripheral volume of distribution V3 at WT 67 kg (L)")     # Supplementary Table 5: Theta_V3 = 106 L (2.60% RSE, 95% CI 101-111)

    # =========================================================================
    # Allometric weight scaling exponents (fixed canonical 0.75 / 1 per
    # Supplementary Table 5 equations, reported without RSE/CI).
    # =========================================================================
    cov_wt_cl  <- fixed(0.75); label("Allometric exponent of WT on CL (unitless)")  # Supplementary Table 5: CL equation (WGT/67)^0.75
    cov_wt_q   <- fixed(0.75); label("Allometric exponent of WT on Q2 (unitless)")  # Supplementary Table 5: Q2 equation (WGT/67)^0.75
    cov_wt_q2  <- fixed(0.75); label("Allometric exponent of WT on Q3 (unitless)")  # Supplementary Table 5: Q3 equation (WGT/67)^0.75
    cov_wt_vc  <- fixed(1);    label("Allometric exponent of WT on V1 (unitless)")  # Supplementary Table 5: V1 equation (WGT/67)
    cov_wt_vp  <- fixed(1);    label("Allometric exponent of WT on V2 (unitless)")  # Supplementary Table 5: V2 equation (WGT/67)
    cov_wt_vp2 <- fixed(1);    label("Allometric exponent of WT on V3 (unitless)")  # Supplementary Table 5: V3 equation (WGT/67)

    # =========================================================================
    # Estimated covariate effects on CL -- Casanova 2025 Supplementary Table 5
    # =========================================================================
    cov_alb_cl   <-  0.734; label("Power exponent of ALB on CL (unitless)")    # Supplementary Table 5: Theta_ALB = 0.734 (16.1% RSE, 95% CI 0.503-0.965)
    cov_tbili_cl <- -0.143; label("Power exponent of TBILI on CL (unitless)")  # Supplementary Table 5: Theta_BILI = -0.143 (33.7% RSE, 95% CI -0.237 to -0.0485)

    # =========================================================================
    # Inter-individual variability -- Casanova 2025 Supplementary Table 5
    # Variances (omega^2) reported directly; CV% column equals 100*sqrt(omega^2).
    # No IIV estimated on Q2 or V2; no off-diagonal covariances reported.
    # =========================================================================
    etalcl  ~ 0.225  # Supplementary Table 5, row 'omega^2 CL' = 0.225 (8.84% RSE, 47.4% CV)
    etalvc  ~ 0.0580 # Supplementary Table 5, row 'omega^2 V1' = 0.0580 (25.3% RSE, 24.1% CV)
    etalq2  ~ 0.233  # Supplementary Table 5, row 'omega^2 Q3' = 0.233 (13.9% RSE, 48.3% CV)
    etalvp2 ~ 0.143  # Supplementary Table 5, row 'omega^2 V3' = 0.143 (23.4% RSE, 37.8% CV)

    # =========================================================================
    # Proportional residual variability -- Casanova 2025 Supplementary Table 5
    # Table reports variances (sigma^2); nlmixr2 prop() takes SD = sqrt(sigma^2),
    # matching the published CV% column (sqrt(0.0347) = 18.6%, sqrt(0.207) = 45.5%).
    # =========================================================================
    propSd_Cc_phase1  <- sqrt(0.0347); label("Proportional residual SD, Phase 1 studies at TAD > 1.5 h (fraction)")             # Supplementary Table 5: sigma^2 prop (Phase 1 studies) = 0.0347 (13.5% RSE, 18.6% CV)
    propSd_Cc_phase23 <- sqrt(0.207);  label("Proportional residual SD, Phase 2/3 studies or TAD <= 1.5 h (fraction)")          # Supplementary Table 5: sigma^2 prop (Phase 2/3 studies/TAD <= 1.5 h) = 0.207 (7.92% RSE, 45.5% CV)
  })

  model({
    # 1. Inline SI-to-US unit conversions to match Supplementary Table 5
    #    reference values (ALB 4.1 g/dL, BILI 0.43 mg/dL).
    alb_gdl    <- ALB * 0.1
    tbili_mgdl <- TBILI / 17.1

    # 2. Individual PK parameters (Supplementary Table 5).
    wt_ratio <- WT / 67
    cl  <- exp(lcl  + etalcl)  * wt_ratio^cov_wt_cl * (alb_gdl / 4.1)^cov_alb_cl * (tbili_mgdl / 0.43)^cov_tbili_cl
    vc  <- exp(lvc  + etalvc)  * wt_ratio^cov_wt_vc
    q   <- exp(lq)             * wt_ratio^cov_wt_q
    vp  <- exp(lvp)            * wt_ratio^cov_wt_vp
    q2  <- exp(lq2  + etalq2)  * wt_ratio^cov_wt_q2
    vp2 <- exp(lvp2 + etalvp2) * wt_ratio^cov_wt_vp2

    # 3. Micro-rate constants for the three-compartment mammillary system
    #    (NONMEM ADVAN11 TRANS4 structure extending Majid 2014; note that the
    #    Supplementary Table 5 footnote misprints Q3 as 'from V2 to V3' instead
    #    of 'from V1 to V3' -- see vignette Assumptions and deviations).
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 4. Three-compartment IV ODEs (amounts in mg of eribulin free base).
    d/dt(central)     <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(peripheral2) <-  k13 * central - k31 * peripheral2

    # 5. Plasma eribulin concentration in ng/mL (mg / L * 1000 = ng/mL) and
    #    stratified proportional residual error.
    Cc <- 1000 * central / vc

    early_tad   <- tad() <= 1.5
    phase1_late <- (1 - STUDY_PHASE2) * (1 - STUDY_PHASE3) * (1 - early_tad)
    propSd      <- propSd_Cc_phase1 * phase1_late + propSd_Cc_phase23 * (1 - phase1_late)

    Cc ~ prop(propSd)
  })
}
