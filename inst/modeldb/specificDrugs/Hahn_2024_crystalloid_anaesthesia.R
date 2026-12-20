Hahn_2024_crystalloid_anaesthesia <- function() {
  description <- "Three-compartment catenary population volume kinetic model for intravenous crystalloid fluid during general anaesthesia in adult surgical patients"
  reference   <- "Hahn RG (2024) Front Physiol 15:1439035. doi:10.3389/fphys.2024.1439035"
  vignette    <- "Hahn_2024_crystalloid"
  units       <- list(time = "min", dosing = "mL", concentration = "mL/mL")

  covariateData <- list(
    HGB_ALB_DILUTION_DIFFERENCE = list(
      description        = "Blood haemoglobin minus plasma albumin fractional plasma dilution difference",
      units              = "(unitless)",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Time-varying covariate (typical range -0.15 to +0.20) correcting for interstitial albumin washdown. Linear covariate form tv * (1 + e * (HGB_ALB_DILUTION_DIFFERENCE - 0.024)) centred on the anaesthetised cohort mean of 0.024 (Hahn 2024 BMC Anesthesiol 24:119, PMC10967119).",
      source_name        = "HbAlbdiff"
    ),
    TINF = list(
      description        = "Duration of the intravenous crystalloid infusion",
      units              = "h",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Converted to minutes (TINF * 60) inside model() to evaluate the during-infusion windows on k12 (0 to TINF) and k_peripheral1_peripheral2 (0-15 min and 15 min to TINF) against tad(central); 0.5 h (30 min) in this subgroup.",
      source_name        = "Cov31 / Cov32 / Underefte"
    )
  )

  compartmentData <- list(
    central     = list(analyte = "crystalloid fluid", units = "mL", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "crystalloid fluid", units = "mL", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "crystalloid fluid", units = "mL", specimen = "tissue", verified = TRUE),
    urine       = list(analyte = "crystalloid fluid", units = "mL", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species             = "human",
    n_subjects          = 54L,
    age_mean_sd         = "50 (12) years",
    weight_mean_sd      = "71 (12) kg",
    sex_female_pct      = 92,
    baseline_hb_mean_sd = "120 (13) g/L",
    disease_state       = "open hysterectomy or thyroid resection under general anaesthesia (minimal bleeding)",
    dose_range          = "Mean 1,779 +/- 316 mL IV over 30 min (rate 59 +/- 11 mL/min)",
    regions             = "Sweden, Latvia",
    notes               = "Table 1 and Supplementary Material Section 13: 54 infusions, 930 plasma dilution observations, 210 urine outputs (final sum used; median total urine 73 mL, IQR 50-181 mL). Table 1 prints Hb SD as 3 g/L while Supplement Section 13 prints 13 g/L."
  )

  ini({
    # Structural volume-kinetic parameters (Supplementary Material Section 13 Phoenix output)
    lvc                        <- log(2106.5753);    label("Operational central plasma volume at cohort mean Hb-Alb dilution difference (mL)")        # Supplement Section 13, tvV = 2106.5753 (SE 120.43673)
    lkel                       <- log(0.0020064151); label("Urinary elimination rate constant (1/min)")                                                # Supplement Section 13, tvKe = 0.0020064151 (SE 0.00017463346)
    lk12                       <- log(0.052044396);  label("Central to fast-exchange interstitial rate constant post-infusion (1/min)")                 # Supplement Section 13, tvK12 = 0.052044396 (SE 0.0041129291)
    lk21                       <- log(0.019111444);  label("Fast-exchange interstitial to central rate constant (1/min)")                               # Supplement Section 13, tvK21 = 0.019111444 (SE 0.001814565)
    lk_peripheral1_peripheral2 <- log(0.020522503);  label("Fast- to slow-exchange interstitial catenary rate constant post-infusion (1/min)")          # Supplement Section 13, tvk23 = 0.020522503 (SE 0.0026590664)
    lk_peripheral2_peripheral1 <- log(0.012311561);  label("Slow- to fast-exchange interstitial catenary rate constant (1/min)")                        # Supplement Section 13, tvk32 = 0.012311561 (SE 0.0011429046)

    # Covariate effects (Supplementary Material Section 13 Phoenix output)
    e_hgb_alb_dilution_difference_k21            <-  3.6479026;  label("Linear slope of Hb-albumin dilution difference on k21 (unitless)")                                  # Supplement Section 13, dK21dHbAlbdiff = 3.6479026 (SE 0.49063147)
    e_hgb_alb_dilution_difference_vc             <- -1.248926;   label("Linear slope of Hb-albumin dilution difference on vc (unitless)")                                   # Supplement Section 13, dVdHbAlbdiff = -1.248926 (SE 0.25890497)
    e_hgb_alb_dilution_difference_k12            <-  2.6548397;  label("Linear slope of Hb-albumin dilution difference on k12 (unitless)")                                  # Supplement Section 13, dK12dHbAlbdiff = 2.6548397 (SE 0.37901052)
    e_infusion_0to15_k_peripheral1_peripheral2   <- -5.6273695;  label("Exponential inhibition of k_peripheral1_peripheral2 during 0-15 min of infusion (unitless)")         # Supplement Section 13, dk23dCov31 = -5.6273695 (SE 0.79303759)
    e_infusion_15toend_k_peripheral1_peripheral2 <- -2.4979691;  label("Exponential inhibition of k_peripheral1_peripheral2 from 15 min to end of infusion (unitless)")      # Supplement Section 13, dk23dCov32 = -2.4979691 (SE 0.15754551)
    e_infusion_k12                               <-  0.47504245; label("Exponential increase in k12 during ongoing infusion (unitless)")                                    # Supplement Section 13, dK12dUnderefte = 0.47504245 (SE 0.051066358)

    # Residual error (Supplementary Material Section 13; IIV variances not reported for this subgroup)
    addSd       <- 0.029544139; label("Additive residual SD on fractional plasma dilution (unitless)")                  # Supplement Section 13, stdev0 = 0.029544139 (SE 0.0020933512)
    addSd_urine <- 0.77741201;  label("Additive residual SD on cumulative urine volume; error form unprinted (mL)")     # Supplement Section 13, stdev1 = 0.77741201 (SE 0.074651324); transcribed literally as additive mL (see vignette Errata)
  })

  model({
    # 1. Infusion-window indicators and centred Hb-albumin dilution difference
    tinf_min <- TINF * 60
    t_since  <- tad(central)
    in_inf   <- (t_since >= 0) * (t_since < tinf_min)
    dhb_alb  <- HGB_ALB_DILUTION_DIFFERENCE - 0.024

    if (t_since >= 0 && t_since < 15) {
      k23_win <- e_infusion_0to15_k_peripheral1_peripheral2
    } else if (t_since >= 15 && t_since < tinf_min) {
      k23_win <- e_infusion_15toend_k_peripheral1_peripheral2
    } else {
      k23_win <- 0
    }

    # 2. Individual volume-kinetic parameters
    vc                        <- exp(lvc) * (1 + e_hgb_alb_dilution_difference_vc * dhb_alb)
    kel                       <- exp(lkel)
    k12                       <- exp(lk12) * (1 + e_hgb_alb_dilution_difference_k12 * dhb_alb) * exp(e_infusion_k12 * in_inf)
    k21                       <- exp(lk21) * (1 + e_hgb_alb_dilution_difference_k21 * dhb_alb)
    k_peripheral1_peripheral2 <- exp(lk_peripheral1_peripheral2) * exp(k23_win)
    k_peripheral2_peripheral1 <- exp(lk_peripheral2_peripheral1)

    # 3. Catenary 3-volume ODE system (states are excess fluid volumes in mL)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1 - k_peripheral1_peripheral2 * peripheral1 + k_peripheral2_peripheral1 * peripheral2
    d/dt(peripheral2) <-  k_peripheral1_peripheral2 * peripheral1 - k_peripheral2_peripheral1 * peripheral2
    d/dt(urine)       <-  kel * central

    # 4. Observations and residual error
    Cc <- central / vc
    Cc ~ add(addSd)
    urine ~ add(addSd_urine)
  })
}
