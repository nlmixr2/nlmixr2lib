Briki_2026_fluorouracil <- function() {
  description <- "Two-compartment population PK model of intravenous 5-fluorouracil (5-FU) with parallel linear and Michaelis-Menten elimination from the central compartment, from an individual-patient-data model-based meta-analysis of three pooled adult cancer datasets (Briki 2026). Vmax decreases linearly with age (centred at 60 years) and is higher in men; linear CL scales with a power of BSA / 1.7 m^2; V2 scales with WT / 70 kg (exponent fixed to 1). IIV on Vmax, CL and V1; residual error stratified by dataset (proportional for the two pooled research studies, combined proportional + additive for the routine-care dataset)."
  reference <- "Briki M, Thoueille P, Joerger M, Chatelut E, Sterle M, Schmitt A, Wagner AD, Buclin T, Carrara S, Guidi M. Model-based meta-analysis of individual patient data for the characterization of intravenous 5-fluorouracil population pharmacokinetics. Cancer Chemother Pharmacol. 2026. doi:10.1007/s00280-026-04885-x"
  vignette <- "Briki_2026_fluorouracil"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect on Vmax, (1 + cov_age_vmax * (AGE - 60) / 60); 60 years is the reference (Table 3 final-model equation; supplement NONMEM code REF_AGE = 60).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female)",
      notes = "Source column SEX is coded 1 = male, 0 = female (Table 3 legend; supplement Table S1). Applied as (1 + cov_sex_vmax * (1 - SEXF)) so women (SEXF = 1) are the reference and the paper's positive male coefficient keeps its sign.",
      source_name = "SEX"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Mosteller formula, sqrt(HT[cm] * WT[kg] / 3600) (Methods 'Covariate analyses'; supplement Table S1). Power effect (BSA / 1.7)^cov_bsa_cl on linear CL (Table 3; NONMEM REF_BSA = 1.7).",
      source_name = "BSA"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric effect (WT / 70)^1 on V2, exponent fixed to 1 (Table 3 'thetaBW 1, fixed'; NONMEM REF_BW = 70).",
      source_name = "WT"
    ),
    STUDY_DIJON = list(
      description = "Dataset indicator: 1 = routine-care therapeutic-drug-monitoring dataset of the Dijon cancer centre (SID3), 0 = one of the two pooled research studies (SID1 Terret et al., SID2 Mueller et al.)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (SID1 or SID2)",
      notes = "Selects the residual-error model only: SID1 and SID2 share one proportional error, SID3 has its own combined proportional + additive error (Results 'conditional error model'; supplement NONMEM $ERROR). Derived from the source column SID as STUDY_DIJON = (SID == 3). Set to 0 or 1 for simulation of a new patient; it does not change any typical PK value.",
      source_name = "SID"
    )
  )

  compartmentData <- list(
    central = list(analyte = "5-fluorouracil", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "5-fluorouracil", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 726L,
    n_studies = 3L,
    n_observations = 2332L,
    age_range = "24-90 years (dataset medians 65, 63 and 69 years)",
    weight_range = "32-126 kg (dataset medians 68, 76 and 67 kg)",
    height_range = "144-194 cm",
    bsa_range = "1.2-2.5 m^2 (dataset medians 1.7, 1.9 and 1.8 m^2)",
    lbm_range = "27-79 kg, Janmahasatian formula (dataset medians 50, 56 and 49 kg)",
    sex_female_pct = 41.9,
    race_ethnicity = "Not reported",
    disease_state = "Adults with cancer receiving intravenous 5-FU, mostly colorectal-cancer regimens (LV5FU2, FOLFOX, FOLFIRI, 5-FU alone, some with bevacizumab); liver metastases in 16 of 21 SID1 and 11 of 30 SID2 patients; disease details not available for SID3.",
    dose_range = "5-FU continuous infusion alone or preceded by a bolus (typically 400 mg/m^2 bolus plus 2400 mg/m^2 over 46 h).",
    regions = "SID3 is the Dijon (France) cancer-centre routine-care dataset; SID1 (Terret et al.) and SID2 (Mueller et al.) are previously published studies.",
    notes = "Individual patient data pooled from three datasets: SID1 Terret et al. (21 patients, 159 samples, HPLC-UV, LLOQ 0.05 mg/L), SID2 Mueller et al. 2013 (30 patients after one outlier exclusion, 323 samples, LC-MS/MS, LLOQ 0.013 mg/L) and SID3 Dijon Clinical Cancer Center routine care (675 patients, 1850 samples, LC-UV, LLOQ 0.03 mg/L). Table 2. NONMEM 7.6.0 FOCE-I, ADVAN13."
  )

  ini({
    lvmax <- log(429); label("Maximum Michaelis-Menten elimination rate Vmax for a 60-year-old woman (mg/h)") # Table 3 'Vmax (mg/h)' 429 (RSE 22%); supplement NONMEM THETA(1) 429
    cov_sex_vmax <- 0.183; label("Fractional increase in Vmax for men versus women (unitless)") # Table 3 'thetaMale' 0.183 (RSE 18%); NONMEM THETA(13) (1 + SEX*THETA(13)), SEX 1 = male
    cov_age_vmax <- -0.289; label("Linear effect of (AGE - 60) / 60 on Vmax (unitless)") # Table 3 'thetaAGE' -0.289 (RSE 25%); NONMEM THETA(12) (1 + ADJ_AGE*THETA(12))
    lkm <- log(2.34); label("Michaelis-Menten constant Km (mg/L)") # Table 3 'Km (mg/L)' 2.34 (RSE 22%); NONMEM THETA(2)
    lcl <- log(52.6); label("Linear clearance CL at BSA 1.7 m^2 (L/h)") # Table 3 'CL (L/h)' 52.6 (RSE 13%); NONMEM THETA(3)
    cov_bsa_cl <- 2.61; label("Power exponent of (BSA / 1.7) on CL (unitless)") # Table 3 'thetaBSA' 2.61 (RSE 14%); NONMEM THETA(11)
    lvc <- log(9.21); label("Central volume of distribution V1 (L)") # Table 3 'V1 (L)' 9.21 (RSE 24%); NONMEM THETA(4)
    lq <- log(125); label("Intercompartmental clearance Q (L/h)") # Table 3 'Q (L/h)' 125 (RSE 19%); NONMEM THETA(5)
    lvp <- log(14.6); label("Peripheral volume of distribution V2 at 70 kg (L)") # Table 3 'V2 (L)' 14.6 (RSE 11%); NONMEM THETA(6)
    cov_wt_vp <- fixed(1); label("Power exponent of (WT / 70) on V2 (unitless)") # Table 3 'thetaBW 1, fixed'; NONMEM THETA(10) '(1) FIX'

    etalvmax ~ 0.061 # NONMEM $OMEGA 'IIV Vm' 0.061; Table 3 'IIV Vmax (%CV)' 25 = sqrt(exp(0.061) - 1)
    etalcl ~ 0.109 # NONMEM $OMEGA 'IIV CL' 0.109; Table 3 'IIV CL (%CV)' 34 = sqrt(exp(0.109) - 1)
    etalvc ~ 0.516 # NONMEM $OMEGA 'IIV V1' 0.516; Table 3 'IIV V1 (%CV)' 82 = sqrt(exp(0.516) - 1)

    # Supplement $ERROR: W = SQRT(THETA**2 * IPRED**2 [+ THETA**2]) with
    # $SIGMA 1 FIX, so the thetas are standard deviations (combined2 form).
    propSd_Cc_study12 <- 0.24; label("Proportional residual SD, datasets SID1 and SID2 (fraction)") # Table 3 'sigma prop SID1 and SID2 (%)' 24 (RSE 3%); NONMEM THETA(7)
    propSd_Cc_study3 <- 0.22; label("Proportional residual SD, dataset SID3 (fraction)") # Table 3 'sigma prop SID3 (%)' 22 (RSE 2%); NONMEM THETA(8)
    addSd_Cc_study3 <- 0.0407; label("Additive residual SD, dataset SID3 (mg/L)") # Table 3 'sigma add SID3 (mg/L)' 0.0407 (RSE 4%); NONMEM THETA(9)
  })
  model({
    vmax <- exp(lvmax + etalvmax) * (1 + cov_age_vmax * (AGE - 60) / 60) * (1 + cov_sex_vmax * (1 - SEXF))
    km <- exp(lkm)
    cl <- exp(lcl + etalcl) * (BSA / 1.7)^cov_bsa_cl
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp) * (WT / 70)^cov_wt_vp

    k12 <- q / vc
    k21 <- q / vp

    Cc <- central / vc

    d/dt(central) <- -vmax * Cc / (km + Cc) - k12 * central + k21 * peripheral1 - cl / vc * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dataset-stratified residual error (supplement $ERROR blocks for SID 1, 2, 3)
    propSd <- (1 - STUDY_DIJON) * propSd_Cc_study12 + STUDY_DIJON * propSd_Cc_study3
    addSd <- STUDY_DIJON * addSd_Cc_study3
    Cc ~ add(addSd) + prop(propSd)
  })
}
