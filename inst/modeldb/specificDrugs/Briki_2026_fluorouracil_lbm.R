Briki_2026_fluorouracil_lbm <- function() {
  description <- "Alternative final two-compartment population PK model of intravenous 5-fluorouracil (5-FU) with parallel linear and Michaelis-Menten elimination, in which the sex effect on Vmax of the main model is replaced by a power effect of lean body mass (Janmahasatian formula, LBM / 55 kg) (Briki 2026, supplement Table S3). Vmax also decreases linearly with age (centred at 60 years); linear CL scales with a power of BSA / 1.7 m^2; V2 scales with WT / 70 kg (exponent fixed to 1). IIV on Vmax, CL and V1; residual error stratified by dataset."
  reference <- "Briki M, Thoueille P, Joerger M, Chatelut E, Sterle M, Schmitt A, Wagner AD, Buclin T, Carrara S, Guidi M. Model-based meta-analysis of individual patient data for the characterization of intravenous 5-fluorouracil population pharmacokinetics. Cancer Chemother Pharmacol. 2026. doi:10.1007/s00280-026-04885-x (alternative LBM model: Supplementary Material Table S3)"
  vignette <- "Briki_2026_fluorouracil"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect on Vmax, (1 + cov_age_vmax * (AGE - 60) / 60); 60 years is the reference (supplement Table S3 equation; NONMEM REF_AGE = 60).",
      source_name = "AGE"
    ),
    LBM = list(
      description = "Lean body mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Janmahasatian formula with HT in metres: men 9270 * WT / (6680 + 216 * WT / HT^2), women 9270 * WT / (8780 + 244 * WT / HT^2) (Methods 'Covariate analyses'; supplement Table S1). Power effect (LBM / 55)^cov_lbm_vmax on Vmax (supplement Table S3; NONMEM REF_LBM = 55). Cohort medians 50, 56 and 49 kg in SID1-3 (Table 2).",
      source_name = "LBM"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Mosteller formula, sqrt(HT[cm] * WT[kg] / 3600). Power effect (BSA / 1.7)^cov_bsa_cl on linear CL (supplement Table S3; NONMEM REF_BSA = 1.7).",
      source_name = "BSA"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric effect (WT / 70)^1 on V2, exponent fixed to 1 (supplement Table S3 'thetaBW 1, fixed').",
      source_name = "WT"
    ),
    STUDY_DIJON = list(
      description = "Dataset indicator: 1 = routine-care therapeutic-drug-monitoring dataset of the Dijon cancer centre (SID3), 0 = one of the two pooled research studies (SID1 Terret et al., SID2 Mueller et al.)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (SID1 or SID2)",
      notes = "Selects the residual-error model only (supplement Table S3; NONMEM $ERROR). Derived from the source column SID as STUDY_DIJON = (SID == 3).",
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
    disease_state = "Adults with cancer receiving intravenous 5-FU, mostly colorectal-cancer regimens (LV5FU2, FOLFOX, FOLFIRI, 5-FU alone, some with bevacizumab).",
    dose_range = "5-FU continuous infusion alone or preceded by a bolus (typically 400 mg/m^2 bolus plus 2400 mg/m^2 over 46 h).",
    regions = "SID3 is the Dijon (France) cancer-centre routine-care dataset; SID1 (Terret et al.) and SID2 (Mueller et al.) are previously published studies.",
    notes = "Same pooled dataset as Briki_2026_fluorouracil (726 patients, 2332 concentrations, three datasets; Table 2). The authors favour the main sex-based model because it uses simpler body metrics (Discussion)."
  )

  ini({
    lvmax <- log(411); label("Maximum Michaelis-Menten elimination rate Vmax at age 60 and LBM 55 kg (mg/h)") # Table S3 'Vmax (mg/h)' 411 (RSE 23%)
    cov_lbm_vmax <- 0.484; label("Power exponent of (LBM / 55) on Vmax (unitless)") # Table S3 'thetaLBM' 0.484 (RSE 18%); supplement NONMEM alternative code THETA(13) '(0.48) ; Vm ~ LBM'
    cov_age_vmax <- -0.292; label("Linear effect of (AGE - 60) / 60 on Vmax (unitless)") # Table S3 'thetaAGE' -0.292 (RSE 25%)
    lkm <- log(1.89); label("Michaelis-Menten constant Km (mg/L)") # Table S3 'Km (mg/L)' 1.89 (RSE 24%)
    lcl <- log(59.2); label("Linear clearance CL at BSA 1.7 m^2 (L/h)") # Table S3 'CL (L/h)' 59.2 (RSE 11%)
    cov_bsa_cl <- 1.62; label("Power exponent of (BSA / 1.7) on CL (unitless)") # Table S3 'thetaBSA' 1.62 (RSE 25%)
    lvc <- log(9.58); label("Central volume of distribution V1 (L)") # Table S3 'V1 (L)' 9.58 (RSE 21%)
    lq <- log(112); label("Intercompartmental clearance Q (L/h)") # Table S3 'Q (L/h)' 112 (RSE 20%)
    lvp <- log(13.6); label("Peripheral volume of distribution V2 at 70 kg (L)") # Table S3 'V2 (L)' 13.6 (RSE 12%)
    cov_wt_vp <- fixed(1); label("Power exponent of (WT / 70) on V2 (unitless)") # Table S3 'thetaBW 1, fixed'

    etalvmax ~ 0.06540 # Table S3 'IIV Vmax (%CV)' 26; omega^2 = log(1 + 0.26^2)
    etalcl ~ 0.09176 # Table S3 'IIV CL (%CV)' 31; omega^2 = log(1 + 0.31^2)
    etalvc ~ 0.44629 # Table S3 'IIV V1 (%CV)' 75; omega^2 = log(1 + 0.75^2)

    propSd_Cc_study12 <- 0.238; label("Proportional residual SD, datasets SID1 and SID2 (fraction)") # Table S3 'sigma prop SID1 and SID2' 23.8 (RSE 3%), percent
    propSd_Cc_study3 <- 0.217; label("Proportional residual SD, dataset SID3 (fraction)") # Table S3 'sigma prop SID3' 21.7 (RSE 2%), percent
    addSd_Cc_study3 <- 0.0405; label("Additive residual SD, dataset SID3 (mg/L)") # Table S3 'sigma add SID3 (mg/L)' 0.0405 (RSE 4%)
  })
  model({
    vmax <- exp(lvmax + etalvmax) * (1 + cov_age_vmax * (AGE - 60) / 60) * (LBM / 55)^cov_lbm_vmax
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

    propSd <- (1 - STUDY_DIJON) * propSd_Cc_study12 + STUDY_DIJON * propSd_Cc_study3
    addSd <- STUDY_DIJON * addSd_Cc_study3
    Cc ~ add(addSd) + prop(propSd)
  })
}
