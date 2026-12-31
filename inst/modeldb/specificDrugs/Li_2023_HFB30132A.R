Li_2023_HFB30132A <- function() {
  description <- "Three-compartment population PK model for the anti-SARS-CoV-2 IgG4-YTE monoclonal antibody HFB30132A after a single IV infusion in healthy Chinese adults (Li 2023). The printed estimates under-predict the paper's own observed exposure (AUC) 8- to 10-fold; see the vignette before use."
  reference <- paste(
    "Li S, Wu X, Li N, Cao G, Wang J, Chen Y, Li S, He J, Wu J, Yang H, Lin K, Qiu C, Liu A, Zhou H,",
    "Adrian F, Schweizer L, Zhang W, Gu J, Zhang J.",
    "Safety, tolerability, pharmacokinetics, and immunogenicity of an anti-SARS-CoV-2 monoclonal antibody",
    "HFB30132A after single dose intravenous administration in healthy Chinese subjects: a phase 1,",
    "randomized, double-blind, placebo-controlled study.",
    "Front Pharmacol. 2023;14:1117293. doi:10.3389/fphar.2023.1117293.",
    sep = " "
  )
  vignette <- "Li_2023_HFB30132A"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    TBILI = list(
      description = "Total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline value. Power effect on V1 and on Q2 (central <-> peripheral1), centred at 7.85 umol/L. The paper's Table 2 labels the bilirubin unit 'U/L'; the cohort medians (6.90 and 9.95) and the centring value are on the umol/L scale used by Chinese clinical laboratories.",
      source_name = "BILI"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline value (paper column 'WEIGHTBL'). Power effect on V2 with exponent 6.00, centred at 64.58 kg.",
      source_name = "WT"
    ),
    MONO_ABS = list(
      description = "Absolute peripheral-blood monocyte count",
      units = "cells/mm^3",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline value. The paper's covariate equation centres the count at 0.34 (10^9 cells/L); the model divides MONO_ABS (cells/mm^3 = 10^6 cells/L) by 340, which is the same reference value on the register's scale.",
      source_name = "MONO"
    ),
    RBC = list(
      description = "Red blood cell count",
      units = "10^12 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline value. Power effect on Q3 (central <-> peripheral2), centred at 4.73 x 10^12/L.",
      source_name = "RBC"
    ),
    HGB = list(
      description = "Blood hemoglobin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline value. Power effect on Q3 (central <-> peripheral2), centred at 147.5 g/L (unit inferred from the centring value; the paper does not state it).",
      source_name = "HGB"
    )
  )

  compartmentData <- list(
    central = list(analyte = "HFB30132A", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "HFB30132A", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "HFB30132A", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 16,
    n_studies = 1,
    age_range = "22-43 years (active arms)",
    age_median = "32.5 years (1000 mg) and 27.0 years (2000 mg)",
    weight_range = "not reported (IQR 57.70-68.43 kg at 1000 mg, 59.30-70.30 kg at 2000 mg)",
    weight_median = "64.28 kg (1000 mg) and 63.03 kg (2000 mg); model centring value 64.58 kg",
    sex_female_pct = 37.5,
    race_ethnicity = c(`Han Chinese` = 100),
    disease_state = "Healthy adult volunteers",
    dose_range = "1000 mg or 2000 mg single IV infusion over 90 min (8 subjects per dose; 4 placebo subjects not in the PK analysis)",
    regions = "China (Huashan Hospital, Shanghai)",
    notes = "Phase 1 randomised, double-blind, placebo-controlled single ascending dose study NCT05275660; serum sampled to day 270 (Methods 2.7; Table 2)."
  )

  ini({
    lcl <- log(0.0151); label("Clearance (L/h)") # Table 5 'CL' = 0.0151 (SE 7.24, RSE 47,947%); equation 'CL = 0.015 (L/h)'
    lvc <- log(2.33); label("Central volume of distribution V1 at TBILI 7.85 umol/L (L)") # Table 5 'V1' = 2.33; equation 'V1 = 2.3 x (BILI/7.85)^0.3 x exp(eta) (L)'
    lq <- log(0.005); label("Intercompartmental clearance Q2, central <-> peripheral1, at TBILI 7.85 umol/L (L/h)") # Results 3.4 equation 'Q2 = 0.005 x (BILI/7.85)^-1.2 (L/h)'; Table 5 prints '0.00' (two decimals), and its SE 0.36 / RSE 7,228.92% back-solves to 0.00498
    lvp <- log(1.47); label("Peripheral volume V2 at WT 64.58 kg and monocytes 0.34 x 10^9/L (L)") # Table 5 'V2' = 1.47; equation 'V2 = 1.5 x (WT/64.58)^6 x (MONO/0.34)^-2.2 x exp(eta) (L)'
    lq2 <- log(0.0022); label("Intercompartmental clearance Q3, central <-> peripheral2, at RBC 4.73 x 10^12/L and HGB 147.5 g/L (L/h)") # Table 5 'Q3' = 0.0022; equation 'Q3 = 0.0022 x (RBC/4.73)^-4.2 x (HGB/147.5)^4.3 (L/h)'
    lvp2 <- log(33.1); label("Peripheral volume V3 (L)") # Table 5 'V3' = 33.10; equation 'V3 = 33 x exp(eta)'

    cov_tbili_vc <- 0.30; label("Power exponent of TBILI/7.85 on V1 (unitless)") # Table 5 'V1BILI1' = 0.30
    cov_tbili_q <- -1.18; label("Power exponent of TBILI/7.85 on Q2 (unitless)") # Table 5 'Q2BILI1' = -1.18
    cov_wt_vp <- 6.00; label("Power exponent of WT/64.58 on V2 (unitless)") # Table 5 'V2WEIGHTBL1' = 6.00 (SE 0.00029, RSE 0.0049%)
    cov_mono_vp <- -2.20; label("Power exponent of monocyte count/0.34 on V2 (unitless)") # Table 5 'V2MONO1' = -2.20
    cov_rbc_q2 <- -4.16; label("Power exponent of RBC/4.73 on Q3 (unitless)") # Table 5 'Q3RBC1' = -4.16
    cov_hgb_q2 <- 4.30; label("Power exponent of HGB/147.5 on Q3 (unitless)") # Table 5 'Q3HGB1' = 4.30

    etalvc ~ 0.0102 # Table 5 'etaV1_IIV' = 0.0102 (CV 10.10%, shrinkage 14.50%)
    etalvp ~ 0.0529 # Table 5 'etaV2_IIV' = 0.0529 (CV 23.00%, shrinkage 51.80%)
    etalvp2 ~ 1.10 # Table 5 'etaV3_IIV' = 1.10 (CV 104.88%, shrinkage 51.20%)

    propSd <- 0.2032; label("Proportional residual error (fraction)") # Table 5 'sigmaProp' = 0.0413 read as a NONMEM SIGMA variance, SD = sqrt(0.0413) = 0.2032
  })
  model({
    vc <- exp(lvc + etalvc) * (TBILI / 7.85)^cov_tbili_vc
    vp <- exp(lvp + etalvp) * (WT / 64.58)^cov_wt_vp * (MONO_ABS / 340)^cov_mono_vp
    vp2 <- exp(lvp2 + etalvp2)
    cl <- exp(lcl)
    q <- exp(lq) * (TBILI / 7.85)^cov_tbili_q
    q2 <- exp(lq2) * (RBC / 4.73)^cov_rbc_q2 * (HGB / 147.5)^cov_hgb_q2

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
