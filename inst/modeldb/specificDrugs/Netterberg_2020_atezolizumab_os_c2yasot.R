Netterberg_2020_atezolizumab_os_c2yasot <- function() {
  description <- paste(
    "Integrated PK / IL-18 / tumor-size / overall-survival (OS) model for",
    "atezolizumab in relapsed or refractory non-small cell lung cancer",
    "(Netterberg 2020, phase I study PCD4989g, C2YASOT censoring strategy:",
    "data censored no later than 2 years after start of treatment for each",
    "patient, n = 88, 54 deaths, follow-up to 2.0 years). Uses the fixed",
    "re-estimated PK-IL18-TS backbone from Table S2 and Supplement 8 with a",
    "parametric exponential OS hazard model. OS predictors: baseline",
    "neutrophil-to-lymphocyte ratio (NLR, centered at 3.7), baseline alkaline",
    "phosphatase (ALP, centered at 82 U/L), baseline high PD-L1 expression",
    "(IC >= 5% or TC >= 50%), and extrapolated relative change from baseline",
    "in tumor size (RCFB-TS(t) ext.). Time is in days; per-week TGI and OS",
    "hazard parameters keep the paper's per-week units in ini() and are",
    "converted in model(). Companion models from the same paper:",
    "Netterberg_2020_atezolizumab_os_aad,",
    "Netterberg_2020_atezolizumab_os_c2ye, and",
    "Netterberg_2020_atezolizumab_os_c5mald.",
    sep = " "
  )
  reference <- paste(
    "Netterberg I, Bruno R, Chen YC, Winter H, Li CC, Jin JY, Friberg LE.",
    "Tumor Time-Course Predicts Overall Survival in Non-Small Cell Lung",
    "Cancer Patients Treated with Atezolizumab: Dependency on Follow-Up Time.",
    "CPT Pharmacometrics Syst Pharmacol. 2020;9(2):115-123.",
    "doi:10.1002/psp4.12489. PMID: 31991070.",
    "PK, IL-18, and re-estimated TGI parameters are from Supporting",
    "Information Supinfo (NONMEM control stream) and Table S2; C2YASOT OS",
    "parameters are from Table 3.",
    "Extends the PK-IL18-TS framework of Netterberg et al. (2019) Clin",
    "Pharmacol Ther 105(2):486-495 (doi:10.1002/cpt.1198); see",
    "modellib('Netterberg_2019_atezolizumab_il18_tgi').",
    sep = " "
  )
  vignette <- "Netterberg_2020_atezolizumab_os"

  paper_specific_parameters <- c("lbl_il18_pool")
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ug/mL"
  )

  paper_specific_compartments <- c("il18_pool", "il18", "il18_d21")

  covariateData <- list(
    DOSE_ATEZOLIZUMAB_MG = list(
      description = "Atezolizumab dose administered in the current 3-week cycle (mg); 0 before the first dose.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying: carries the amount of the most recent dose, so it must agree with the dosing records' amt. Enters the cycle-specific exposure AUCcycle,n = Dose_n / CL_i (mg*day/L) that drives AUC-related tumor shrinkage.",
      source_name = "AMT / AUC"
    ),
    MET_GE3 = list(
      description = "Baseline number of metastatic sites >= 3 indicator (1 = more than two metastatic sites at baseline, 0 = two or fewer).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (two or fewer metastatic sites at baseline)",
      notes = "Time-fixed. Multiplies typical baseline SLD by (1 + 0.726411) (Table S2 and Supplement 8). Derived from METS as as.integer(METS > 2). 50% of patients had >2 metastatic sites (Table S1).",
      source_name = "METS"
    ),
    LMET = list(
      description = "Liver metastases at baseline (1 = present, 0 = absent).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no liver metastases at baseline)",
      notes = "Time-fixed. Multiplies the zero-order tumor growth rate RGrowth by (1 + 6.71028) (Table S2 and Supplement 8). In Supplement 8, BLMETS is coded 0 = liver metastases present and 1 = absent, so LMET = 1 - BLMETS.",
      source_name = "BLMETS"
    ),
    SMOKE_NEVER = list(
      description = "Never-smoker indicator (1 = never smoked, 0 = current or former smoker).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (current or former smoker)",
      notes = "Time-fixed. Sets the AUC-related tumor shrinkage rate constant KShr,Drug to 0 in never smokers (Table S2 and Supplement 8: IF(SMK.EQ.1) KDRUG = 0).",
      source_name = "SMK"
    ),
    NLR = list(
      description = "Baseline neutrophil-to-lymphocyte ratio.",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Enters linearly on the log OS hazard centered at the cohort median 3.7 (Table S1: median 3.7, range 1.4-18, 0% missing).",
      source_name = "NLR"
    ),
    ALP = list(
      description = "Baseline serum alkaline phosphatase.",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Enters linearly on the log OS hazard centered at the cohort median 82 U/L (Table S1: median 82, range 5.0-645, 0% missing).",
      source_name = "ALP"
    ),
    PDL1_TUM_POS = list(
      description = "Baseline high PD-L1 expression indicator (1 = PD-L1+ immune cells >= 5% or PD-L1+ tumor cells >= 50%; 0 = low expression).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (low PD-L1 expression: IC < 5% and TC < 50%)",
      notes = "Time-fixed baseline immunohistochemistry classification (Table S1 'PD-L1 - ICTC (categorical 3)': 40 low [45%], 40 high [45%], 8 unknown [9%]; missing imputed to mode/reference in the paper). High expression lowers the hazard by exp(-0.486) = 0.615 (Results).",
      source_name = "PD-L1 expression (ICTC categorical 3)"
    )
  )

  covariatesDataExcluded <- list(
    LYMPH_ABS = list(
      description = "Baseline lymphocyte count screened on OS hazard.",
      units = "10^9 cells/L",
      type = "continuous",
      notes = "Univariate dOFV 8.44 in C2YASOT step 1 (Table S3), excluded from subsequent steps because NLR (dOFV 13.90) entered first."
    ),
    LDH = list(
      description = "Baseline serum lactate dehydrogenase screened on OS hazard.",
      units = "U/L",
      type = "continuous",
      notes = "Univariate dOFV 5.17 in C2YASOT step 1 (Table S3), not retained in any final OS model."
    )
  )

  compartmentData <- list(
    central = list(analyte = "atezolizumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "atezolizumab", units = "mg", specimen = "not applicable", verified = TRUE),
    effect = list(
      analyte = "atezolizumab (effect-compartment concentration)",
      units = "ug/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    il18_pool = list(
      analyte = "interleukin-18 (precursor pool)",
      units = "pg/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    il18 = list(analyte = "interleukin-18", units = "pg/mL", specimen = "plasma", verified = TRUE),
    il18_d21 = list(
      analyte = "interleukin-18 (value held from day 21)",
      units = "pg/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor_size = list(
      analyte = "tumor size (sum of the longest diameters of RECIST 1.1 target lesions)",
      units = "cm",
      specimen = "not applicable",
      verified = TRUE
    ),
    cumhaz = list(
      analyte = "cumulative hazard of death from any cause",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 88L,
    n_studies = 1L,
    age_range = "24-84 years",
    age_median = "61 years",
    weight_range = "43-133 kg",
    weight_median = "79 kg",
    sex_female_pct = 43,
    race_ethnicity = c(White = 80, Asian = 16, Black = 3, Other = 1),
    disease_state = "relapsed/refractory non-small cell lung cancer (76% non-squamous, 24% squamous)",
    dose_range = "atezolizumab 10, 15 or 20 mg/kg (10, 27, 50 patients; 1 patient received 16 doses of 1 mg/kg) every 3 weeks; 7 patients later received 139 fixed doses of 1,200 mg",
    regions = "not reported (phase I study PCD4989g, NCT01375842)",
    notes = paste(
      "Same 88 NSCLC patients as AAD (Table S1), with OS data censored no",
      "later than 2 years after start of treatment for each patient",
      "(C2YASOT): 54 deaths, follow-up 16 days to 2.0 years (Results).",
      "Current smoking entered baseline SCM (step 3) but was removed in",
      "final backward deletion after RCFB-TS(t) (ext.) entered (Table 2).",
      sep = " "
    )
  )

  ini({
    # Two-compartment PK (Supplement 8 $THETA(1..4) FIX)
    lcl <- fixed(log(0.223356))
    label("Clearance CL (L/day)") # Supplement 8 $THETA(1) = 0.223356 FIX
    lvc <- fixed(log(3.348450))
    label("Central volume Vc (L)") # Supplement 8 $THETA(2) = 3.348450 FIX
    lq <- fixed(log(0.452137))
    label("Intercompartmental clearance Q (L/day)") # Supplement 8 $THETA(3) = 0.452137 FIX
    lvp <- fixed(log(3.360260))
    label("Peripheral volume Vp (L)") # Supplement 8 $THETA(4) = 3.360260 FIX

    # IL-18 pool indirect-response model (Supplement 8 $THETA(5..9) FIX)
    lkin_il18 <- fixed(log(23.0211))
    label("IL-18 zero-order input rate Rin (pg/mL/day)") # Supplement 8 $THETA(5) = 23.0211 FIX
    lkout_il18 <- fixed(log(0.105767))
    label("IL-18 first-order turnover rate constant kout (1/day)") # Supplement 8 $THETA(6) = 0.105767 FIX
    lslope_il18 <- fixed(log(0.167965))
    label("Linear effect of effect-compartment atezolizumab on IL-18 release (mL/ug)") # Supplement 8 $THETA(7) = 0.167965 FIX
    lbl_il18_pool <- fixed(log(498.899))
    label("Baseline IL-18 concentration in precursor pool Pool0 (pg/mL)") # Supplement 8 $THETA(8) = 498.899 FIX
    lke0 <- fixed(log(0.00435553))
    label("Effect-compartment rate constant ke0 (1/day)") # Supplement 8 $THETA(9) = 0.00435553 FIX

    # Re-estimated tumor growth inhibition model (Table S2; Supplement 8 $THETA(10..16) FIX)
    lrbase_tumor_size <- fixed(log(4.96506))
    label("Baseline tumor size SLD0, two or fewer metastatic sites (cm)") # Supplement 8 $THETA(10) = 4.96506 FIX; Table S2 = 4.97 cm (RSE 12%)
    lslope_grow <- fixed(log(0.0225443))
    label("Zero-order tumor growth rate RGrowth, no liver metastases (cm/week)") # Supplement 8 $THETA(11)/1000 FIX; Table S2 = 0.0225 cm/week (RSE 30%)
    lkshrink_drug <- fixed(log(3.00706e-6))
    label("Tumor shrinkage rate constant per unit cycle AUC, current/former smokers (L/mg/day/week)") # Supplement 8 $THETA(12)/1000 FIX; Table S2 = 3.01e-6 (RSE 28%)
    lk_effect_decay_drug <- fixed(log(0.0601567))
    label("Rate constant for waning AUC effect on tumor shrinkage lambdaDrug (1/week)") # Supplement 8 $THETA(13) FIX; Table S2 = 0.0602 1/week (RSE 12%)
    lkshrink_il18 <- fixed(log(0.00453838))
    label("Tumor shrinkage rate constant per unit IL-18 relative change at day 21 (1/week)") # Supplement 8 $THETA(14)/1e6 FIX; Table S2 = 0.00454 (RSE 56%)
    cov_lmet_slope_grow <- fixed(6.71028)
    label("Fractional change in RGrowth with liver metastases at baseline, as 1 + theta (unitless)") # Supplement 8 $THETA(15) FIX; Table S2 = 6.71 (RSE 44%)
    cov_met_ge3_rbase_tumor_size <- fixed(0.726411)
    label("Fractional change in SLD0 with more than two metastatic sites, as 1 + theta (unitless)") # Supplement 8 $THETA(16) FIX; Table S2 = 0.726 (RSE 37%)
    kshrink_drug_smoke_never <- fixed(0)
    label("AUC-related tumor shrinkage rate constant in never smokers (L/mg/day/week)") # Table S2 row 'theta KShr,Drug-Non-Smoking' = 0; Supplement 8 IF(SMK.EQ.1) KDRUG = 0

    # Overall survival model - C2YASOT censoring strategy (Table 3)
    lhaz_base <- log(7.95e-3)
    label("Exponential baseline hazard of death Scale_exp (1/week)") # Table 3 C2YASOT Scale_exp = 7.95e-3 week^-1 (RSE 48%)
    cov_nlr_haz <- 0.159
    label("Log-hazard slope for baseline neutrophil-to-lymphocyte ratio centered at 3.7 (unitless)") # Table 3 C2YASOT beta_NLR = 0.159 (RSE 29%)
    cov_alp_haz <- 4.67e-3
    label("Log-hazard slope for baseline alkaline phosphatase centered at 82 U/L (L/U)") # Table 3 C2YASOT beta_ALP = 4.67e-3 L/U (RSE 87%)
    cov_pdl1_tum_pos_haz <- -0.486
    label("Log-hazard shift for high PD-L1 expression vs low (unitless)") # Table 3 C2YASOT beta_PD-L1 = -0.486 (RSE 67%)
    cov_tumor_size_rcfb_haz <- 1.32
    label("Log-hazard slope for extrapolated relative change from baseline tumor size (unitless)") # Table 3 C2YASOT beta_RCFB-TS(t) (ext.) = 1.32 (RSE 17%)

    # IIV variances directly from Supplement 8 $OMEGA (all FIX during OS estimation)
    etalcl + etalvc ~ fixed(c(0.179966, 0.084710, 0.074022)) # Supplement 8 $OMEGA BLOCK(2) FIX: CL 0.179966, cov 0.084710, V1 0.074022
    etalkout_il18 ~ fixed(0.222102) # Supplement 8 $OMEGA(6) = 0.222102 FIX 'IIV-Kout IL-18'
    etalslope_il18 ~ fixed(0.646851) # Supplement 8 $OMEGA(7) = 0.646851 FIX 'IIV-Kdrug IL-18'
    etalbl_il18_pool ~ fixed(0.600057) # Supplement 8 $OMEGA(8) = 0.600057 FIX 'IIV-Pool base IL-18'
    etalrbase_tumor_size ~ fixed(0.409994) # Supplement 8 $OMEGA(10) = 0.409994 FIX 'IIV-TSBA'; Table S2 64%
    etalslope_grow ~ fixed(0.976965) # Supplement 8 $OMEGA(11) = 0.976965 FIX 'IIV-RG'; Table S2 99%
    etalkshrink_drug ~ fixed(1.30359) # Supplement 8 $OMEGA(12) = 1.30359 FIX 'IIV-KDRUG'; Table S2 114%
    etalkshrink_il18 ~ fixed(2.18795) # Supplement 8 $OMEGA(14) = 2.18795 FIX 'IIV-KIL18'; Table S2 148%

    # Residual error (Supplement 8 $ERROR: IPRED = LOG(prediction),
    # Y = IPRED + THETA*EPS; $THETA(17..19) FIX)
    expSd <- fixed(0.187379)
    label("Residual SD on the log scale, atezolizumab serum concentration (unitless)") # Supplement 8 $THETA(17) = 0.187379 FIX
    expSd_il18 <- fixed(0.223493)
    label("Residual SD on the log scale, plasma IL-18 (unitless)") # Supplement 8 $THETA(18) = 0.223493 FIX
    expSd_tumor_size <- fixed(0.132048)
    label("Residual SD on the log scale, tumor size SLD (unitless)") # Supplement 8 $THETA(19) = 0.132048 FIX; Table S2 = 13.2% (RSE 2.7%)
  })

  model({
    # Individual PK parameters
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Individual IL-18 parameters
    kin_il18 <- exp(lkin_il18)
    kout_il18 <- exp(lkout_il18 + etalkout_il18)
    bl_il18_pool <- exp(lbl_il18_pool + etalbl_il18_pool)
    slope_il18 <- exp(lslope_il18 + etalslope_il18)
    ke0 <- exp(lke0)
    bl_il18 <- kin_il18 / kout_il18
    krel_il18 <- kout_il18 * bl_il18 / bl_il18_pool

    # Individual tumor-model parameters (per week)
    rbase_tumor_size <- exp(lrbase_tumor_size + etalrbase_tumor_size) *
      (1 + cov_met_ge3_rbase_tumor_size * MET_GE3)
    slope_grow <- exp(lslope_grow + etalslope_grow) * (1 + cov_lmet_slope_grow * LMET)
    kshrink_drug <- (1 - SMOKE_NEVER) * exp(lkshrink_drug + etalkshrink_drug) +
      SMOKE_NEVER * kshrink_drug_smoke_never
    k_effect_decay_drug <- exp(lk_effect_decay_drug)
    kshrink_il18 <- exp(lkshrink_il18 + etalkshrink_il18)
    haz_base <- exp(lhaz_base)

    # PK and effect compartment
    Cc <- central / vc
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(effect) <- ke0 * Cc - ke0 * effect

    # IL-18 pool indirect-response model
    eff_il18 <- slope_il18 * effect
    rate_il18 <- krel_il18 * il18_pool * (1 + eff_il18) - kout_il18 * il18
    d/dt(il18_pool) <- kin_il18 - krel_il18 * il18_pool * (1 + eff_il18)
    d/dt(il18) <- rate_il18
    il18_pool(0) <- bl_il18_pool
    il18(0) <- bl_il18

    # Bookkeeping state holding IL-18 at day 21 for RCFB_IL-18,d21 (0 before day 21)
    d/dt(il18_d21) <- (t < 21) * rate_il18
    il18_d21(0) <- bl_il18
    rcfb_il18_d21 <- (t >= 21) * (il18_d21 - bl_il18) / bl_il18

    # Cycle-specific exposure AUCcycle,n = Dose_n / CL_i (mg*day/L)
    auc_cycle <- DOSE_ATEZOLIZUMAB_MG / cl

    # Tumor size ODE (per-week rates divided by 7 to per-day)
    d/dt(tumor_size) <- slope_grow / 7 -
      (kshrink_drug * auc_cycle * exp(-k_effect_decay_drug * t / 7) +
        kshrink_il18 * rcfb_il18_d21) / 7 * tumor_size
    tumor_size(0) <- rbase_tumor_size
    tumor_size_rcfb <- (tumor_size - rbase_tumor_size) / rbase_tumor_size

    # Overall survival hazard (Eq. 1, C2YASOT exponential model; per day)
    hazard <- haz_base / 7 * exp(
      cov_nlr_haz * (NLR - 3.7) +
        cov_alp_haz * (ALP - 82) +
        cov_pdl1_tum_pos_haz * PDL1_TUM_POS +
        cov_tumor_size_rcfb_haz * tumor_size_rcfb
    )
    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)

    Cc ~ lnorm(expSd)
    il18 ~ lnorm(expSd_il18)
    tumor_size ~ lnorm(expSd_tumor_size)
  })
}
