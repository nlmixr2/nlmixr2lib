Krzyzanski_2023_corticosteroids_mpbpk <- function() {
  description <- paste(
    "mPBPK (hybrid maternal-placental-fetal). Minimal physiologically based",
    "PK model of the antenatal corticosteroids dexamethasone (DEX) and",
    "betamethasone (BET) in parturient women and their fetuses (Krzyzanski",
    "2023): a two-tissue maternal mPBPK model (maternal blood, a well-perfused",
    "Tissue 1 and a remainder Tissue 2) connected through a placenta",
    "compartment to a one-tissue fetal mPBPK model (fetal blood and fetus),",
    "with maternal and fetal elimination from blood and a placental efflux",
    "clearance back to maternal blood. Inputs: IV bolus into maternal blood,",
    "oral (DEX) and IM first-order absorption, and for the 1:1 BET",
    "phosphate/acetate IM product a second, slow acetate depot. Physiology",
    "fixed at 39 weeks of gestation; drug-specific parameters jointly fitted",
    "to naive-pooled literature data of both drugs. Typical-value model with",
    "no between-subject variability; log-normal residual error per drug and",
    "matrix."
  )
  reference <- paste(
    "Krzyzanski W, Milad MA, Jobe AH, Jusko WJ. Minimal physiologically-based",
    "hybrid model of pharmacokinetics in pregnant women: Application to",
    "antenatal corticosteroids. CPT Pharmacometrics Syst Pharmacol.",
    "2023;12(5):668-680. doi:10.1002/psp4.12899"
  )
  vignette <- "Krzyzanski_2023_corticosteroids_mpbpk"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Doses are entered in mg of the labelled product (DEX-P, BET-P, BET-PA) as
  # the paper does; with the fitted bioavailabilities this reproduces the
  # paper's simulated exposures (vignette). A 1:1 BET-PA dose is split 50:50
  # between depot_im_betamethasone and depot_im_acetate_betamethasone
  # (Methods: Dose_IM = Dose_IMa = 0.5 * Dose).
  dosing <- c(
    "central_dexamethasone",
    "depot_oral_dexamethasone",
    "depot_im_dexamethasone",
    "central_betamethasone",
    "depot_im_betamethasone",
    "depot_im_acetate_betamethasone"
  )

  # Maternal blood is `central`, the two maternal tissues are `peripheral1`
  # (Tissue 1) and `peripheral2` (Tissue 2); the placenta, fetal blood and
  # fetus states and the BET acetate depot have no canonical name. Each drug
  # carries its own chain because the two were fitted jointly with shared
  # system parameters.
  paper_specific_compartments <- c(
    "placenta_dexamethasone",
    "fetal_blood_dexamethasone",
    "fetus_dexamethasone",
    "placenta_betamethasone",
    "fetal_blood_betamethasone",
    "fetus_betamethasone",
    "depot_im_acetate_betamethasone"
  )
  paper_specific_parameters <- c(
    "lvamniotic",
    "lvfetus",
    "bpr_fetal",
    "rho_tissue"
  )

  compartmentData <- list(
    depot_oral_dexamethasone = list(
      analyte = "dexamethasone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot_im_dexamethasone = list(
      analyte = "dexamethasone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_dexamethasone = list(analyte = "dexamethasone", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1_dexamethasone = list(analyte = "dexamethasone", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2_dexamethasone = list(analyte = "dexamethasone", units = "mg", specimen = "tissue", verified = TRUE),
    placenta_dexamethasone = list(analyte = "dexamethasone", units = "mg", specimen = "tissue", verified = TRUE),
    fetal_blood_dexamethasone = list(
      analyte = "dexamethasone",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    ),
    fetus_dexamethasone = list(analyte = "dexamethasone", units = "mg", specimen = "tissue", verified = TRUE),
    depot_im_betamethasone = list(
      analyte = "betamethasone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot_im_acetate_betamethasone = list(
      analyte = "betamethasone acetate",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central_betamethasone = list(analyte = "betamethasone", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1_betamethasone = list(analyte = "betamethasone", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2_betamethasone = list(analyte = "betamethasone", units = "mg", specimen = "tissue", verified = TRUE),
    placenta_betamethasone = list(analyte = "betamethasone", units = "mg", specimen = "tissue", verified = TRUE),
    fetal_blood_betamethasone = list(
      analyte = "betamethasone",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    ),
    fetus_betamethasone = list(analyte = "betamethasone", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 13L,
    disease_state = paste(
      "Parturient (pregnant) women receiving antenatal corticosteroids and",
      "their fetuses (umbilical-vein samples at birth)"
    ),
    ga_range = "Physiology fixed at a full-term gestational age of 39 weeks",
    weight_range = "Typical maternal body weight 76.27 kg at 39 weeks (Table S2)",
    sex_female_pct = 100,
    dose_range = paste(
      "DEX-P 5-8 mg IV, IM or oral (single, 2 x 24 h or 4 x 12 h);",
      "BET-P 8 mg IV or IM (single or 2 x 24 h); BET-PA 11.4-12.5 mg IM",
      "(2 x 24 h or 2 x 12 h) (Table S1)"
    ),
    regions = "Published studies 1975-2020 (Table S1)",
    notes = paste(
      "Model-based meta-analysis of digitised literature data, analysed by",
      "the naive pooled approach (no individual information): 71 maternal and",
      "14 fetal DEX concentrations and 333 maternal and 232 fetal BET",
      "concentrations from 13 published studies (Table S1). Fetal",
      "concentrations are single umbilical-vein samples at birth."
    )
  )

  ini({
    # Structure: Krzyzanski 2023 Eqs. 1-15 and Figure S1. Drug-specific
    # values: Table 1. Physiology and derived constants: Table S2.

    # ---- Physiology at 39 weeks of gestation (Table S2; fixed) ----
    lqc <- fixed(log(397.9)); label("Maternal cardiac output Q^m_CO (L/h)") # Table S2: 397.9 L/h (Abduljalil 2012)
    lqc_fetal <- fixed(log(82.62)); label("Fetal cardiac output Q^f_CO (L/h)") # Table S2: 82.62 L/h (Mielke 2001)
    lq_placenta <- fixed(log(39.0)); label("Maternal blood flow in the placenta Q^m_p (L/h)") # Table S2: 39.0 L/h (Wang 2010)
    lq_umbilical <- fixed(log(26.58)); label("Fetal (umbilical-cord) blood flow through the placenta Q^f_p (L/h)") # Table S2: 26.58 L/h (Wang 2010)
    lv_blood <- fixed(log(5.738)); label("Maternal blood volume V^m_B (L)") # Table S2: 5.738 L (Abduljalil 2012)
    lv_blood_fetal <- fixed(log(0.471)); label("Fetoplacental blood volume V^f_B (L)") # Table S2: 0.471 L (Mandelbrot 1988)
    lvfetus <- fixed(log(3.356)); label("Fetal volume V^f (L)") # Table S2: 3.356 L (Abduljalil 2012)
    lv_placenta <- fixed(log(0.640)); label("Placenta volume V^p (L)") # Table S2: 0.640 L (Abduljalil 2012)
    lvamniotic <- fixed(log(0.886)); label("Amniotic fluid volume V_a (L)") # Table S2: 0.886 L (Abduljalil 2012)
    bw_maternal <- fixed(76.27); label("Typical maternal body weight BW^m (kg)") # Table S2: 76.27 kg (Abduljalil 2012)
    rho_tissue <- fixed(1); label("Tissue density rho (kg/L)") # Table S2: 1.0 kg/L, assigned; Methods Eq. 13
    bpr <- fixed(1); label("Maternal blood-to-plasma ratio R^m_b (unitless)") # Table S2: 1.0, assigned; Methods 'were set to 1'
    bpr_fetal <- fixed(1); label("Fetal blood-to-plasma ratio R^f_b (unitless)") # Table S2: 1.0, assigned
    clrat_fetal <- fixed(33.8); label("Ratio of maternal to fetal elimination clearance CL^m / CL^f (unitless)") # Table S2 footnote and Methods: CL^f = CL^m / 33.8 (CYP3A4 vs CYP3A7, Stevens 2003)

    # ---- System parameters shared by DEX and BET (Table 1) ----
    lkp_tissue <- log(2.37); label("Maternal tissue-to-plasma partition coefficient K^m_p (unitless)") # Table 1: 2.37 (RSE 27.5%); fetal K^f_p = K^m_p (Table S2)
    frac_qco_tissue1 <- 0.953; label("Fraction of the maternal tissue blood flow to Tissue 1 f^m_d1 (fraction)") # Table 1: 0.953 (RSE 1.0%); f^m_d2 = 1 - f^m_d1 = 0.047 (Table S2)
    frac_vt_tissue1 <- 0.234; label("Fraction of the maternal tissue volume in Tissue 1 F^m_t1 (fraction)") # Table 1: 0.234 (RSE 41.2%); F^m_t2 = 1 - F^m_t1 = 0.766 (Table S2)
    lfdepot_im <- fixed(log(1)); label("IM bioavailability of DEX-P and BET-P F_IM (fraction)") # Table 1: F_IM = 1 (fixed, footnote b)

    # ---- Dexamethasone (Table 1) ----
    lcl_dexamethasone <- log(26.7); label("DEX maternal blood elimination clearance CL^m_DEX (L/h)") # Table 1: 26.7 (RSE 13.1%)
    lcl_placenta_dexamethasone <- log(36.1); label("DEX placental efflux clearance to maternal blood CL^p_DEX (L/h)") # Table 1: 36.1 (RSE 30.5%)
    lka_oral_dexamethasone <- log(0.446); label("DEX oral absorption rate constant k_aPO (1/h)") # Table 1: 0.446 (RSE 28.7%)
    lfdepot_oral_dexamethasone <- fixed(log(1)); label("DEX oral bioavailability F_PO (fraction)") # Table 1: F_PO = 1 (fixed, footnote b)
    lka_im_dexamethasone <- log(0.893); label("DEX IM absorption rate constant k_aIM,DEX (1/h)") # Table 1: 0.893 (RSE 29.5%)

    # ---- Betamethasone (Table 1) ----
    lcl_betamethasone <- log(8.93); label("BET maternal blood elimination clearance CL^m_BET (L/h)") # Table 1: 8.93 (RSE 7.6%)
    lcl_placenta_betamethasone <- log(42.0); label("BET placental efflux clearance to maternal blood CL^p_BET (L/h)") # Table 1: 42.0 (RSE 35.7%)
    lka_im_betamethasone <- log(0.335); label("BET phosphate IM absorption rate constant k_aIM,BET (1/h)") # Table 1: 0.335 (RSE 24.3%)
    lka_im_acetate_betamethasone <- log(0.00534); label("BET acetate IM absorption rate constant k_aIMa (1/h)") # Table 1: 0.00534 (RSE 13.5%)
    lfdepot_im_acetate_betamethasone <- log(0.575); label("BET acetate IM bioavailability F_IMa (fraction)") # Table 1: 0.575 (RSE 27.7%)

    # ---- Residual error (Table 1) ----
    # Additive error on log-transformed concentrations (Methods, Model
    # calibration) = lnorm(); Table 1 reports variances, so SD = sqrt(variance).
    expSd_dexamethasone <- sqrt(0.185); label("Maternal plasma DEX residual SD on the log scale (unitless)") # Table 1: sigma2 m,DEX = 0.185 (RSE 24.8%)
    expSd_Cfetal_dexamethasone <- sqrt(0.157); label("Fetal plasma DEX residual SD on the log scale (unitless)") # Table 1: sigma2 f,DEX = 0.157 (RSE 1.0%)
    expSd_betamethasone <- sqrt(0.510); label("Maternal plasma BET residual SD on the log scale (unitless)") # Table 1: sigma2 m,BET = 0.510 (RSE 8.4%)
    expSd_Cfetal_betamethasone <- sqrt(0.691); label("Fetal plasma BET residual SD on the log scale (unitless)") # Table 1: sigma2 f,BET = 0.691 (RSE 12.0%)
  })
  model({
    # ---- Physiology (Table S2; Eqs. 13-15) ----
    qc <- exp(lqc)
    qc_fetal <- exp(lqc_fetal)
    q_placenta <- exp(lq_placenta)
    q_umbilical <- exp(lq_umbilical)
    v_blood <- exp(lv_blood)
    v_blood_fetal <- exp(lv_blood_fetal)
    vfetus <- exp(lvfetus)
    v_placenta <- exp(lv_placenta)
    vamniotic <- exp(lvamniotic)

    # Eq. 13: maternal tissue volume = body volume less blood, fetus, placenta
    # and amniotic fluid (65.65 L; Table S2 prints 65.66)
    vtissue <- bw_maternal / rho_tissue - v_blood - vfetus - v_placenta - vamniotic
    # Eq. 14: split between Tissue 1 and Tissue 2
    vp <- frac_vt_tissue1 * vtissue
    vp2 <- (1 - frac_vt_tissue1) * vtissue
    # Eq. 15: fetal tissue volume = fetal volume less its share of the
    # fetoplacental blood (2.96 L). Eq. 6 prints V^f; the fetal tissue volume
    # is used because Table S2 derives it for this purpose and it reproduces
    # the paper's simulated fetal peaks (vignette).
    vfetus_tissue <- vfetus - v_blood_fetal * vfetus / (vfetus + v_placenta)

    kp_tissue <- exp(lkp_tissue)
    kp_fetal <- kp_tissue
    # Tissue blood flow = maternal cardiac output less the placental flow,
    # split f_d1 : f_d2 between Tissue 1 and Tissue 2 (Eqs. 1-3)
    q <- (qc - q_placenta) * frac_qco_tissue1
    q2 <- (qc - q_placenta) * (1 - frac_qco_tissue1)
    # Fetal blood flow through the fetus (Eqs. 5-6)
    q_fetus <- qc_fetal - q_umbilical

    cl_dexamethasone <- exp(lcl_dexamethasone)
    cl_fetal_dexamethasone <- cl_dexamethasone / clrat_fetal
    cl_placenta_dexamethasone <- exp(lcl_placenta_dexamethasone)
    ka_oral_dexamethasone <- exp(lka_oral_dexamethasone)
    ka_im_dexamethasone <- exp(lka_im_dexamethasone)

    cl_betamethasone <- exp(lcl_betamethasone)
    cl_fetal_betamethasone <- cl_betamethasone / clrat_fetal
    cl_placenta_betamethasone <- exp(lcl_placenta_betamethasone)
    ka_im_betamethasone <- exp(lka_im_betamethasone)
    ka_im_acetate_betamethasone <- exp(lka_im_acetate_betamethasone)

    # ---- Concentrations (mg/L) ----
    # States are amounts (mg). Blood states hold the amount in blood, so the
    # plasma concentration is amount / (R_b * V_B) (Eqs. 1 and 5 multiplied
    # by the blood volume).
    cp_dexamethasone <- central_dexamethasone / (bpr * v_blood)
    ct1_dexamethasone <- peripheral1_dexamethasone / vp
    ct2_dexamethasone <- peripheral2_dexamethasone / vp2
    cpl_dexamethasone <- placenta_dexamethasone / v_placenta
    cfp_dexamethasone <- fetal_blood_dexamethasone / (bpr_fetal * v_blood_fetal)
    cf_dexamethasone <- fetus_dexamethasone / vfetus_tissue

    cp_betamethasone <- central_betamethasone / (bpr * v_blood)
    ct1_betamethasone <- peripheral1_betamethasone / vp
    ct2_betamethasone <- peripheral2_betamethasone / vp2
    cpl_betamethasone <- placenta_betamethasone / v_placenta
    cfp_betamethasone <- fetal_blood_betamethasone / (bpr_fetal * v_blood_fetal)
    cf_betamethasone <- fetus_betamethasone / vfetus_tissue

    # ---- Dexamethasone (Eqs. 1-6, 8-10) ----
    d/dt(depot_oral_dexamethasone) <- -ka_oral_dexamethasone * depot_oral_dexamethasone
    d/dt(depot_im_dexamethasone) <- -ka_im_dexamethasone * depot_im_dexamethasone
    # Eq. 1 returns the placental efflux to maternal blood as CL^p * C^p * R^f_b
    # while Eq. 4 removes it from the placenta as CL^p * C^p * R^m_b; both
    # are encoded as printed (identical with R_b = 1).
    d/dt(central_dexamethasone) <- ka_oral_dexamethasone * depot_oral_dexamethasone +
      ka_im_dexamethasone * depot_im_dexamethasone +
      q * (ct1_dexamethasone * bpr / kp_tissue - cp_dexamethasone * bpr) +
      q2 * (ct2_dexamethasone * bpr / kp_tissue - cp_dexamethasone * bpr) +
      q_placenta * (cpl_dexamethasone * bpr / kp_tissue - cp_dexamethasone * bpr) +
      cl_placenta_dexamethasone * cpl_dexamethasone * bpr_fetal -
      cl_dexamethasone * cp_dexamethasone * bpr
    d/dt(peripheral1_dexamethasone) <- q * (cp_dexamethasone * bpr - ct1_dexamethasone * bpr / kp_tissue)
    d/dt(peripheral2_dexamethasone) <- q2 * (cp_dexamethasone * bpr - ct2_dexamethasone * bpr / kp_tissue)
    d/dt(placenta_dexamethasone) <- q_placenta * (cp_dexamethasone * bpr - cpl_dexamethasone * bpr / kp_tissue) +
      q_umbilical * (cfp_dexamethasone * bpr_fetal - cpl_dexamethasone * bpr_fetal / kp_fetal) -
      cl_placenta_dexamethasone * cpl_dexamethasone * bpr
    d/dt(fetal_blood_dexamethasone) <- q_fetus * (cf_dexamethasone * bpr_fetal / kp_fetal - cfp_dexamethasone * bpr_fetal) +
      q_umbilical * (cpl_dexamethasone * bpr_fetal / kp_fetal - cfp_dexamethasone * bpr_fetal) -
      cl_fetal_dexamethasone * cfp_dexamethasone * bpr_fetal
    d/dt(fetus_dexamethasone) <- q_fetus * (cfp_dexamethasone * bpr_fetal - cf_dexamethasone * bpr_fetal / kp_fetal)

    # ---- Betamethasone (Eqs. 1-6, 8, 10-11) ----
    d/dt(depot_im_betamethasone) <- -ka_im_betamethasone * depot_im_betamethasone
    d/dt(depot_im_acetate_betamethasone) <- -ka_im_acetate_betamethasone * depot_im_acetate_betamethasone
    d/dt(central_betamethasone) <- ka_im_betamethasone * depot_im_betamethasone +
      ka_im_acetate_betamethasone * depot_im_acetate_betamethasone +
      q * (ct1_betamethasone * bpr / kp_tissue - cp_betamethasone * bpr) +
      q2 * (ct2_betamethasone * bpr / kp_tissue - cp_betamethasone * bpr) +
      q_placenta * (cpl_betamethasone * bpr / kp_tissue - cp_betamethasone * bpr) +
      cl_placenta_betamethasone * cpl_betamethasone * bpr_fetal -
      cl_betamethasone * cp_betamethasone * bpr
    d/dt(peripheral1_betamethasone) <- q * (cp_betamethasone * bpr - ct1_betamethasone * bpr / kp_tissue)
    d/dt(peripheral2_betamethasone) <- q2 * (cp_betamethasone * bpr - ct2_betamethasone * bpr / kp_tissue)
    d/dt(placenta_betamethasone) <- q_placenta * (cp_betamethasone * bpr - cpl_betamethasone * bpr / kp_tissue) +
      q_umbilical * (cfp_betamethasone * bpr_fetal - cpl_betamethasone * bpr_fetal / kp_fetal) -
      cl_placenta_betamethasone * cpl_betamethasone * bpr
    d/dt(fetal_blood_betamethasone) <- q_fetus * (cf_betamethasone * bpr_fetal / kp_fetal - cfp_betamethasone * bpr_fetal) +
      q_umbilical * (cpl_betamethasone * bpr_fetal / kp_fetal - cfp_betamethasone * bpr_fetal) -
      cl_fetal_betamethasone * cfp_betamethasone * bpr_fetal
    d/dt(fetus_betamethasone) <- q_fetus * (cfp_betamethasone * bpr_fetal - cf_betamethasone * bpr_fetal / kp_fetal)

    # ---- Bioavailability (Eqs. 9-11) ----
    f(depot_oral_dexamethasone) <- exp(lfdepot_oral_dexamethasone)
    f(depot_im_dexamethasone) <- exp(lfdepot_im)
    f(depot_im_betamethasone) <- exp(lfdepot_im)
    f(depot_im_acetate_betamethasone) <- exp(lfdepot_im_acetate_betamethasone)

    # ---- Observations: plasma concentrations in ng/mL (mg/L x 1000) ----
    Cc_dexamethasone <- 1000 * cp_dexamethasone
    Cfetal_dexamethasone <- 1000 * cfp_dexamethasone
    Cc_betamethasone <- 1000 * cp_betamethasone
    Cfetal_betamethasone <- 1000 * cfp_betamethasone

    Cc_dexamethasone ~ lnorm(expSd_dexamethasone)
    Cfetal_dexamethasone ~ lnorm(expSd_Cfetal_dexamethasone)
    Cc_betamethasone ~ lnorm(expSd_betamethasone)
    Cfetal_betamethasone ~ lnorm(expSd_Cfetal_betamethasone)
  })
}
