Netterberg_2020_atezolizumab_os_aad <- function() {
  description <- paste(
    "Integrated PK / IL-18 / tumor-size / overall-survival (OS) model for",
    "atezolizumab in relapsed or refractory non-small cell lung cancer",
    "(Netterberg 2020, phase I study PCD4989g, All Available Data [AAD]",
    "censoring strategy, n = 88, 69 deaths, follow-up to 5.2 years). Extends",
    "the two-compartment PK, depletable-pool IL-18 indirect-response, and",
    "Claret-type tumor growth inhibition (TGI) framework of Netterberg 2019",
    "(with re-estimated TGI parameters after updating baseline metastatic-site",
    "counts; all PK, IL-18, and TGI population parameters fixed during OS",
    "estimation per the PPP&D method) with a parametric exponential OS hazard",
    "model. OS predictors: baseline lymphocyte count (centered at 1.2 x 10^9",
    "cells/L), baseline alkaline phosphatase (centered at 82 U/L), and the",
    "predicted relative change from baseline in tumor size carried forward",
    "from 3 weeks (21 days) after the last dose (RCFB-TS(t) c-f., implemented",
    "via the bookkeeping state tumor_size_cf gated by T_TRT + 21). Time is in",
    "days; per-week TGI and OS hazard parameters keep the paper's per-week",
    "units in ini() and are converted in model(). Companion censoring-strategy",
    "models from the same paper: Netterberg_2020_atezolizumab_os_c2ye,",
    "Netterberg_2020_atezolizumab_os_c2yasot, and",
    "Netterberg_2020_atezolizumab_os_c5mald.",
    sep = " "
  )
  reference <- paste(
    "Netterberg I, Bruno R, Chen YC, Winter H, Li CC, Jin JY, Friberg LE.",
    "Tumor Time-Course Predicts Overall Survival in Non-Small Cell Lung",
    "Cancer Patients Treated with Atezolizumab: Dependency on Follow-Up Time.",
    "CPT Pharmacometrics Syst Pharmacol. 2020;9(2):115-123.",
    "doi:10.1002/psp4.12489. PMID: 31991070.",
    "PK, IL-18, re-estimated TGI, and AAD OS parameters are from Supporting",
    "Information Supinfo (NONMEM control stream), Table S2, and Table 3.",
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

  paper_specific_compartments <- c("il18_pool", "il18", "il18_d21", "tumor_size_cf")

  covariateData <- list(
    DOSE_ATEZOLIZUMAB_MG = list(
      description = "Atezolizumab dose administered in the current 3-week cycle (mg); 0 before the first dose.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying: carries the amount of the most recent dose, so it must agree with the dosing records' amt. Enters the cycle-specific exposure AUCcycle,n = Dose_n / CL_i (mg*day/L) that drives AUC-related tumor shrinkage. For mg/kg dosing it is the mg/kg dose times body weight.",
      source_name = "AMT / AUC"
    ),
    MET_GE3 = list(
      description = "Baseline number of metastatic sites >= 3 indicator (1 = more than two metastatic sites at baseline, 0 = two or fewer).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (two or fewer metastatic sites at baseline)",
      notes = "Time-fixed. Multiplies typical baseline SLD by (1 + 0.726411): 4.97 cm vs 8.57 cm (Table S2 and Supplement 8). Derived from Supplement 8 integer column METS as as.integer(METS > 2). 44 of 88 patients (50%) had >2 metastatic sites (Table S1).",
      source_name = "METS"
    ),
    LMET = list(
      description = "Liver metastases at baseline (1 = present, 0 = absent).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no liver metastases at baseline)",
      notes = "Time-fixed. Multiplies the zero-order tumor growth rate RGrowth by (1 + 6.71028) (Table S2 and Supplement 8). In Supplement 8, BLMETS is coded 0 = liver metastases present and 1 = no liver metastases, so LMET = 1 - BLMETS. 26 of 88 patients (30%) had liver metastases (Table S1).",
      source_name = "BLMETS"
    ),
    SMOKE_NEVER = list(
      description = "Never-smoker indicator (1 = never smoked, 0 = current or former smoker).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (current or former smoker)",
      notes = "Time-fixed. The AUC-related tumor shrinkage rate constant KShr,Drug applies to current/former smokers; in never smokers it is fixed to 0 (Table S2 and Supplement 8: IF(SMK.EQ.1) KDRUG = 0). Derived from Supplement 8 SMK (1 = Never, 2 = Former/Current) as as.integer(SMK == 1).",
      source_name = "SMK"
    ),
    LYMPH_ABS = list(
      description = "Baseline absolute peripheral-blood lymphocyte count.",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value reported in 10^9 cells/L (numerically equal to K/uL, not cells/uL; supply 1.2 for 1,200 cells/uL). Enters linearly on the log OS hazard centered at the cohort median 1.2 x 10^9 cells/L (Table S1: median 1.2, range 0.4-3.1, 0% missing; Supplement 8: COVLYM = THETA(21)*(LYM - 1.2)).",
      source_name = "LYM"
    ),
    ALP = list(
      description = "Baseline serum alkaline phosphatase.",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed baseline value. Enters linearly on the log OS hazard centered at the cohort median 82 U/L (Table S1: median 82, range 5.0-645, 0% missing; Supplement 8: COVALP = THETA(22)*(ALP - 82)).",
      source_name = "ALP"
    ),
    T_TRT = list(
      description = "Time of the patient's last atezolizumab dose relative to first dose at t = 0 (total treatment duration from first to last dose).",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject (in days). Implements the AAD carry-forward rule for RCFB-TS(t): tumor_size_cf tracks tumor_size while t < T_TRT + 21 and is held constant from 3 weeks (21 days) after the last dose onward (equivalent to Supplement 8's INTERSLD switch). Set to a large value (e.g. >= maximum simulation time) for patients remaining on continuous treatment.",
      source_name = "INTERSLD"
    )
  )

  covariatesDataExcluded <- list(
    NLR = list(
      description = "Baseline neutrophil-to-lymphocyte ratio (screened on OS hazard).",
      units = "(ratio)",
      type = "continuous",
      notes = "Second best univariate predictor in AAD step 1 (dOFV 14.16 vs 15.11 for LYM; Table S3), excluded from subsequent AAD forward steps because NLR is computed partly from LYM. Retained in companion C2YE, C2YASOT, and C5MALD models."
    ),
    PDL1_TUM_POS = list(
      description = "Baseline high PD-L1 expression indicator (IC >= 5% or TC >= 50%) screened on OS hazard.",
      units = "(binary)",
      type = "binary",
      notes = "Entered in AAD baseline SCM step 3 (dOFV 6.30, Table S3) but removed during the final backward deletion step after RCFB-TS(t) (c-f.) entered the AAD model (Table 2). Retained in companion C2YE and C2YASOT models."
    ),
    LDH = list(
      description = "Baseline serum lactate dehydrogenase screened on OS hazard.",
      units = "U/L",
      type = "continuous",
      notes = "Explored on normal and log scales; univariate dOFV 5.39 in AAD step 1 (Table S3) but not retained in any of the four final OS models (Results)."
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
    tumor_size_cf = list(
      analyte = "tumor size carried forward from 3 weeks after the last dose",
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
      "Baseline covariates from Table S1 (n = 88): ALP median 82 U/L (range",
      "5.0-645), LYM median 1.2 x 10^9/L (0.4-3.1), NLR median 3.7 (1.4-18),",
      "baseline tumor SLD median 6.7 cm (1.1-22), albumin median 39 g/L",
      "(27-48), LDH median 201 U/L (9.0-2996); ECOG 0/1 28%/72%; liver",
      "metastases 30%; >2 metastatic sites 50%; PD-L1 high (IC >= 5% or",
      "TC >= 50%) 45%, low 45%, unknown 9%. OS outcomes in AAD: 69 deaths,",
      "median time to death 1.4 years, follow-up 16 days to 5.2 years,",
      "median time between last dose and end of follow-up 32 weeks (Results).",
      sep = " "
    )
  )

  ini({
    # Two-compartment PK (Supplement 8 $THETA(1..4) FIX; carried from Netterberg 2019)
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

    # Re-estimated tumor growth inhibition model (Table S2; Supplement 8 $THETA(10..16) FIX).
    # Rates retain the paper's per-week units and are divided by 7 in model().
    lrbase_tumor_size <- fixed(log(4.96506))
    label("Baseline tumor size SLD0, two or fewer metastatic sites (cm)") # Supplement 8 $THETA(10) = 4.96506 FIX; Table S2 = 4.97 cm (RSE 12%)
    lslope_grow <- fixed(log(0.0225443))
    label("Zero-order tumor growth rate RGrowth, no liver metastases (cm/week)") # Supplement 8 $THETA(11)/1000 = 22.5443/1000 FIX; Table S2 = 0.0225 cm/week (RSE 30%)
    lkshrink_drug <- fixed(log(3.00706e-6))
    label("Tumor shrinkage rate constant per unit cycle AUC, current/former smokers (L/mg/day/week)") # Supplement 8 $THETA(12)/1000 = 0.00300706/1000 FIX; Table S2 = 3.01e-6 (RSE 28%)
    lk_effect_decay_drug <- fixed(log(0.0601567))
    label("Rate constant for waning AUC effect on tumor shrinkage lambdaDrug (1/week)") # Supplement 8 $THETA(13) = 0.0601567 FIX; Table S2 = 0.0602 1/week (RSE 12%)
    lkshrink_il18 <- fixed(log(0.00453838))
    label("Tumor shrinkage rate constant per unit IL-18 relative change at day 21 (1/week)") # Supplement 8 $THETA(14)/1e6 = 4538.38/1e6 FIX; Table S2 = 0.00454 (RSE 56%)
    cov_lmet_slope_grow <- fixed(6.71028)
    label("Fractional change in RGrowth with liver metastases at baseline, as 1 + theta (unitless)") # Supplement 8 $THETA(15) = 6.71028 FIX; Table S2 = 6.71 (RSE 44%)
    cov_met_ge3_rbase_tumor_size <- fixed(0.726411)
    label("Fractional change in SLD0 with more than two metastatic sites, as 1 + theta (unitless)") # Supplement 8 $THETA(16) = 0.726411 FIX; Table S2 = 0.726 (RSE 37%)
    kshrink_drug_smoke_never <- fixed(0)
    label("AUC-related tumor shrinkage rate constant in never smokers (L/mg/day/week)") # Table S2 row 'theta KShr,Drug-Non-Smoking' = 0; Supplement 8 IF(SMK.EQ.1) KDRUG = 0

    # Overall survival model - AAD censoring strategy (Table 3; Supplement 8 $THETA(20..23))
    lhaz_base <- log(0.00968876)
    label("Exponential baseline hazard of death Scale_exp (1/week)") # Supplement 8 $THETA(20) = 0.00968876; Table 3 AAD Scale_exp = 9.69e-3 week^-1 (RSE 12%)
    cov_lymph_abs_haz <- -0.779978
    label("Log-hazard slope for baseline lymphocyte count centered at 1.2 x 10^9 cells/L (L/(10^9 cells))") # Supplement 8 $THETA(21) = -0.779978; Table 3 AAD beta_LYM = -0.780 (RSE 37%)
    cov_alp_haz <- 0.0058953
    label("Log-hazard slope for baseline alkaline phosphatase centered at 82 U/L (L/U)") # Supplement 8 $THETA(22) = 0.0058953; Table 3 AAD beta_ALP = 5.90e-3 (RSE 22%)
    cov_tumor_size_rcfb_haz <- 1.44389
    label("Log-hazard slope for carried-forward relative change from baseline tumor size (unitless)") # Supplement 8 $THETA(23) = 1.44389; Table 3 AAD beta_RCFB-TS(t) (c-f.) = 1.44 (RSE 18%)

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

    # Individual IL-18 parameters (steady-state krel = kout * bl_il18 / bl_il18_pool = kin / bl_il18_pool)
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
    rate_tumor_size <- slope_grow / 7 -
      (kshrink_drug * auc_cycle * exp(-k_effect_decay_drug * t / 7) +
        kshrink_il18 * rcfb_il18_d21) / 7 * tumor_size
    d/dt(tumor_size) <- rate_tumor_size
    tumor_size(0) <- rbase_tumor_size

    # Bookkeeping state carrying tumor_size forward from 3 weeks after last dose
    d/dt(tumor_size_cf) <- (t < T_TRT + 21) * rate_tumor_size
    tumor_size_cf(0) <- rbase_tumor_size
    tumor_size_rcfb <- (tumor_size - rbase_tumor_size) / rbase_tumor_size
    tumor_size_rcfb_cf <- (tumor_size_cf - rbase_tumor_size) / rbase_tumor_size

    # Overall survival hazard (Eq. 1, AAD exponential model; per day)
    hazard <- haz_base / 7 * exp(
      cov_lymph_abs_haz * (LYMPH_ABS - 1.2) +
        cov_alp_haz * (ALP - 82) +
        cov_tumor_size_rcfb_haz * tumor_size_rcfb_cf
    )
    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)

    Cc ~ lnorm(expSd)
    il18 ~ lnorm(expSd_il18)
    tumor_size ~ lnorm(expSd_tumor_size)
  })
}
