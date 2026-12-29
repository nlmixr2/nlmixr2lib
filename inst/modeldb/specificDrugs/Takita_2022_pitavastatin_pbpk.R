Takita_2022_pitavastatin_pbpk <- function() {
  description <- "PBPK (semi-mechanistic liver, Monolix). Pitavastatin, a selective OATP1B clinical probe, in healthy adults and patients with chronic kidney disease (CKD) (Takita 2022). Final (main) model, Table 1: CKD reduces hepatic active uptake (OATP1B plus minor non-OATP1B) by 29% in mild and 39% in moderate-to-severe CKD. Oral dose is absorbed first-order into the liver blood compartment; the liver is resolved into vascular (is_liver) and tissue (int_liver) spaces with OATP1B-mediated active uptake (CLactive) and bidirectional passive diffusion (CLpassive) on unbound concentrations, and biliary clearance (CLB) from liver tissue. Distribution to two peripheral tissues is driven by extra-hepatic cardiac output and a single tissue partition coefficient; renal elimination is negligible and set to zero. Seven states: depot, central (systemic blood), two peripheral tissues, liver vascular, liver tissue and cumulative bile. CKD effect enters through the active-uptake categorical factor (by KDIGO stage) and a measured per-group plasma fraction unbound. The companion coproporphyrin I model from the same paper (modellib('Takita_2022_coproporphyrin_I_rifampicin_pbpk')) uses the same estimated CKD effect on active uptake. Output: plasma pitavastatin (nmol/L)."
  reference <- paste(
    "Takita H, Scotcher D, Chu X, Yee KL, Ogungbenro K, Galetin A.",
    "Coproporphyrin I as an Endogenous Biomarker to Detect Reduced OATP1B",
    "Activity and Shift in Elimination Route in Chronic Kidney Disease.",
    "Clin Pharmacol Ther. 2022;112(3):615-626.",
    "doi:10.1002/cpt.2672.",
    "Pitavastatin semi-mechanistic model, Appendix S1 and Table 1.",
    sep = " "
  )
  vignette <- "Takita_2022_coproporphyrin_I"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")

  paper_specific_parameters <- c(
    "logitfvol_peripheral1",
    "logitfq_peripheral1",
    "lps_act_invitro",
    "lkp_peripheral",
    "ps_dif_invitro",
    "fu_liver_cell",
    "cov_clact_g2",
    "cov_clact_g34",
    "fu_pita_healthy",
    "fu_pita_mild",
    "fu_pita_moderate",
    "fu_pita_severe",
    "v_blood",
    "v_liver_ref",
    "wt_ref",
    "co_coef",
    "co_exp",
    "fq_liver",
    "etalogitfq_peripheral1",
    "etalps_act_invitro",
    "etalkp_peripheral"
  )

  compartmentData <- list(
    depot = list(analyte = "pitavastatin", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pitavastatin", units = "nmol", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "pitavastatin", units = "nmol", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "pitavastatin", units = "nmol", specimen = "tissue", verified = TRUE),
    is_liver = list(analyte = "pitavastatin", units = "nmol", specimen = "whole blood", verified = TRUE),
    int_liver = list(analyte = "pitavastatin", units = "nmol", specimen = "tissue", verified = TRUE),
    a_bile = list(analyte = "pitavastatin", units = "nmol", specimen = "bile", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight, driving individual compartment volumes and cardiac output in the semi-mechanistic model.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Liver volume = WT * 1.8 / 70; combined peripheral-tissue volume = WT - (liver + blood); cardiac output = 187 * WT^0.81 mL/min (Eqs. S7-S9). Time-fixed.",
      source_name = "WT (WT_reg)"
    ),
    CHRONIC_KIDNEY_DISEASE_STAGE = list(
      description = "KDIGO chronic kidney disease stage from eGFR: 1 = healthy (>90), 2 = mild (60-89), 3 = moderate (30-59), 4 = severe (15-29 mL/min/1.73 m2).",
      units = "(categorical)",
      type = "categorical",
      reference_category = "1 (healthy)",
      notes = "Takita 2022 Eq. 3 reduces active hepatic uptake CLactive,PTV by COV_CLactive,G2 in mild CKD (stage 2) and by COV_CLactive,G34 in moderate-to-severe CKD (stages 3-4). The stage also selects the measured per-group plasma fraction unbound (Table S1). End-stage (stage 5) excluded. Time-fixed. Deposited Monolix CKD_2 regressor, coded 1-4.",
      source_name = "CKD_2"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 32L,
    n_studies = 1L,
    age_range = "Adults; no clear difference in age across CKD groups (Tatosian 2020 source study).",
    weight_range = "Reference 70 kg for the liver-volume scaling.",
    disease_state = "Normal renal function to severe (stage 4) chronic kidney disease; end-stage (eGFR < 15 mL/min/1.73 m2) excluded.",
    dose_range = "Oral microdose of pitavastatin given as part of a probe-drug cocktail on two occasions (Tatosian et al. 2020). Only occasion 1 (without rifampicin) was used to fit this model.",
    regions = "Single clinical study (Tatosian et al. 2020).",
    notes = "Pitavastatin plasma concentrations from 32 individuals (6-7 per CKD group) on occasion 1 of Tatosian et al. 2020 (Clin Pharmacol Ther 108(3):529-541). Fit in Monolix 2019R2; 3.7% of data below LOQ handled by censoring."
  )

  ini({
    # Structural parameters -- Takita 2022 Table 1, PTV population
    # (fixed-effect) estimates (RSE %), final (main) model.
    lka <- log(0.727); label("First-order absorption rate constant ka into liver blood (1/h)") # Table 1 'ka,PTV (/h)' = 0.727 (7)
    logitfvol_peripheral1 <- qlogis(0.985); label("Fraction of distributable tissue volume assigned to peripheral1 V1_frac (fraction)") # Table 1 'V1_frac' = 0.985 (1); Eqs. S8-S9
    logitfq_peripheral1 <- qlogis(0.0564); label("Fraction of extra-hepatic cardiac output perfusing peripheral1 fd1 (fraction)") # Table 1 'fd1' = 0.0564 (7)
    lps_act_invitro <- log(798); label("Intrinsic hepatic active uptake clearance CLactive in healthy subjects (uL/min/10^6 cells)") # deposited Monolix clact = 798 (scaled with individual liver tissue; Table 1 CLactive,PTV,HV 8136 L/h via 120e6 cells/g)
    lcl_bile <- log(240); label("Pitavastatin biliary clearance from unbound liver tissue CLB (L/h)") # Table 1 'CLB,PTV (L/h)' = 240 (34)
    lkp_peripheral <- log(3.46); label("Pitavastatin tissue-to-blood partition coefficient Kp (unitless)") # Table 1 'KpPTV' = 3.46 (6)

    # CKD covariate effects on active uptake -- Table 1 'Covariates' rows (Eq. 3)
    cov_clact_g2 <- 0.29; label("Fractional decrease in CLactive in mild CKD relative to healthy COV_CLactive,G2 (fraction)") # Table 1 'COV_CLactive,G2' = 0.29 (3)
    cov_clact_g34 <- 0.39; label("Fractional decrease in CLactive in moderate-to-severe CKD relative to healthy COV_CLactive,G34 (fraction)") # Table 1 'COV_CLactive,G34' = 0.39 (7)

    # Fixed system / physiological and pitavastatin-specific parameters --
    # deposited Monolix method file and Tables S1-S2.
    ps_dif_invitro <- fixed(13.2); label("In-vitro intrinsic passive hepatic clearance (uL/min/10^6 cells)") # Table S2 / method file clpass = 13.2 (scaled to 134 L/h, Table 1 CLpassive,PTV FIXED)
    fu_liver_cell <- fixed(0.053); label("Fraction unbound in liver tissue fuLT (fraction)") # Table S2 fuLT,PTV = 0.053
    bpr <- fixed(0.578); label("Pitavastatin blood-to-plasma ratio (unitless)") # Table S2 B:P = 0.578
    v_blood <- fixed(5.3); label("Total blood volume VB (L)") # method file V_blood = 5.3 (Table S2 reports 5.4)
    v_liver_ref <- fixed(1.8); label("Liver volume at the 70 kg reference (L)") # method file Vl_ave = 1.8
    wt_ref <- fixed(70); label("Reference body weight for liver-volume scaling (kg)") # method file WT_ave = 70
    hepatocellularity <- fixed(120); label("Hepatocellularity; per g liver (10^6 cells/g)") # method file nheps = vlt*1000*120
    fvasc_liver <- fixed(0.115); label("Fraction of liver volume that is liver vascular space (fraction)") # method file vlb = Vl*0.115
    co_coef <- fixed(187); label("Cardiac-output allometric coefficient (mL/min)") # method file CO_mLmin = 187 * WT^0.81
    co_exp <- fixed(0.81); label("Cardiac-output allometric body-weight exponent (unitless)") # method file CO_mLmin = 187 * WT^0.81
    fq_liver <- fixed(0.26); label("Hepatic blood flow as a fraction of cardiac output (fraction)") # method file Qh = Qco * 0.26

    # Pitavastatin fraction unbound in plasma per CKD group -- Table S1
    # (measured in vitro; selected by KDIGO stage in model()).
    fu_pita_healthy <- fixed(0.0030); label("Pitavastatin plasma fraction unbound, healthy (fraction)") # Table S1 healthy fu,p = 0.0030
    fu_pita_mild <- fixed(0.0034); label("Pitavastatin plasma fraction unbound, mild CKD (fraction)") # Table S1 mild fu,p = 0.0034
    fu_pita_moderate <- fixed(0.0031); label("Pitavastatin plasma fraction unbound, moderate CKD (fraction)") # Table S1 moderate fu,p = 0.0031
    fu_pita_severe <- fixed(0.0037); label("Pitavastatin plasma fraction unbound, severe CKD (fraction)") # Table S1 severe fu,p = 0.0037

    # Between-participant variability -- Table 1 BPV (%) with omega^2 = log(1 + CV^2)
    etalka ~ 0.011817 # Table 1 BPV ka 10.9% (RSE 73): log(1 + 0.109^2)
    etalogitfq_peripheral1 ~ 0.087616 # Table 1 BPV fd1 29.6% (RSE 26); SD on logit scale (Monolix logit-normal), omega = 0.296
    etalps_act_invitro ~ 0.099417 # Table 1 BPV CLactive 32.3% (RSE 20): log(1 + 0.323^2)
    etalcl_bile ~ 0.206025 # Table 1 BPV CLB 47.9% (RSE 28): log(1 + 0.479^2)
    etalkp_peripheral ~ 0.043022 # Table 1 BPV Kp 21.0% (RSE 28): log(1 + 0.210^2)

    # Residual error -- combined proportional + additive
    propSd <- 0.271; label("Proportional residual error, plasma pitavastatin (fraction)") # Table 1 'sigma prop (%) - PTV' = 27.1 (5)
    addSd <- fixed(0.00005); label("Additive residual error, plasma pitavastatin (nmol/L)") # Table 1 'sigma add (nM) - PTV' = 0.00005 FIXED
  })

  model({
    stage <- CHRONIC_KIDNEY_DISEASE_STAGE

    # Pitavastatin plasma fraction unbound by CKD group (Table S1)
    fu_pita <- fu_pita_healthy * (stage <= 1) +
      fu_pita_mild * (stage == 2) +
      fu_pita_moderate * (stage == 3) +
      fu_pita_severe * (stage >= 4)
    fu_blood <- fu_pita / bpr

    # CKD effect on active uptake: 0% (healthy), COV_G2 (mild), COV_G34 (mod/severe)
    ckd_active <- (stage <= 1) * 1 +
      (stage == 2) * (1 - cov_clact_g2) +
      (stage >= 3) * (1 - cov_clact_g34)

    # Individual parameters
    ka <- exp(lka + etalka)
    fvol_peripheral1 <- plogis(logitfvol_peripheral1)
    fq_peripheral1 <- plogis(logitfq_peripheral1 + etalogitfq_peripheral1)
    cl_bile <- exp(lcl_bile + etalcl_bile)
    kp <- exp(lkp_peripheral + etalkp_peripheral)

    # Individual volumes and blood flows (Eqs. S7-S9)
    v_liver <- WT * v_liver_ref / wt_ref
    v_int_liver <- v_liver * (1 - fvasc_liver)
    v_is_liver <- v_liver * fvasc_liver
    tissue_vol <- WT - (v_liver + v_blood)
    v1 <- fvol_peripheral1 * tissue_vol
    v2 <- (1 - fvol_peripheral1) * tissue_vol
    qco <- co_coef * WT^co_exp * 60 / 1000
    qh <- qco * fq_liver
    qtiss <- qco - qh

    # In-vitro-to-in-vivo scaling of hepatic clearances (per individual liver):
    # uL/min/10^6 cells x 10^6 cells/g x g liver tissue (1 g/mL) x 60e-6 -> L/h
    ps_dif <- ps_dif_invitro * hepatocellularity * v_int_liver * 1000 * 60 / 1e6
    ps_act <- exp(lps_act_invitro + etalps_act_invitro) * ckd_active *
      hepatocellularity * v_int_liver * 1000 * 60 / 1e6

    cb <- central / v_blood
    c1 <- peripheral1 / v1
    c2 <- peripheral2 / v2
    liver_b <- is_liver / v_is_liver
    liver_t <- int_liver / v_int_liver

    # ODEs (Eqs. S1-S6); oral dose absorbed first-order into liver blood
    d/dt(depot) <- -ka * depot
    d/dt(central) <- fq_peripheral1 * qtiss * (c1 / kp - cb) +
      (1 - fq_peripheral1) * qtiss * (c2 / kp - cb) +
      qh * (liver_b - cb)
    d/dt(peripheral1) <- fq_peripheral1 * qtiss * (cb - c1 / kp)
    d/dt(peripheral2) <- (1 - fq_peripheral1) * qtiss * (cb - c2 / kp)
    d/dt(is_liver) <- ka * depot + qh * (cb - liver_b) +
      ps_dif * (fu_liver_cell * liver_t - fu_blood * liver_b) -
      ps_act * fu_blood * liver_b
    d/dt(int_liver) <- ps_dif * (fu_blood * liver_b - fu_liver_cell * liver_t) +
      ps_act * fu_blood * liver_b -
      cl_bile * fu_liver_cell * liver_t
    d/dt(a_bile) <- cl_bile * fu_liver_cell * liver_t

    # Output: plasma pitavastatin (nmol/L)
    Cc <- cb / bpr
    Cc ~ add(addSd) + prop(propSd)
  })
}
