Hahn_2026_crystalloid_sheep <- function() {
  description <- "Preclinical (sheep). Three-compartment catenary population volume kinetic model for intravenous crystalloid fluid distribution in non-septic and acutely septic sheep, with adrenergic-receptor and sepsis covariates on the rate constants"
  reference <- "Hahn RG, Li Y, Dull RO (2026) J Intensive Med. doi:10.1016/j.jointm.2025.08.008"
  vignette <- "Hahn_2026_crystalloid"
  units <- list(time = "min", dosing = "mL", concentration = "mL/mL")

  covariateData <- list(
    SCORE_ADRENERGIC_BETA1 = list(
      description = "Strength of beta1-adrenergic receptor stimulation of the vasoactive drug given during the experiment",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 activity code (0 = none, +3 = strong, -1 = inhibition, e.g. esmolol); linear covariate centred on the all-experiment mean of 0.62 (Table 3). Enters k12, k21 and the urinary-elimination rate constant kel.",
      source_name = "Beta1"
    ),
    SCORE_ADRENERGIC_ALPHA1 = list(
      description = "Strength of alpha1-adrenergic receptor stimulation of the vasoactive drug given during the experiment",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Table 1 activity code (0 = none, +3 = strong); linear covariate centred on the all-experiment mean of 0.94 (Table 3). Enters the urinary-elimination rate constant kel only.",
      source_name = "Alpha1"
    ),
    DIS_SEPSIS = list(
      description = "Acute sepsis (cecal ligation and puncture plus lipopolysaccharide) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-septic)",
      notes = "Time-fixed per experiment (1 = septic anaesthetised sheep, 0 = non-septic awake sheep). Exponential covariate on the third-space entry rate constant k_peripheral1_peripheral2 (+7.43) and on the urinary-elimination rate constant kel (-2.94).",
      source_name = "Sepsis"
    ),
    TINF = list(
      description = "Duration of the intravenous crystalloid infusion",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = "Converted to minutes (TINF * 60) inside model() to reconstruct the during-infusion window (the paper's binary 'Underefter' = during/after flag) against tad(central); 0.333 h (20 min) in non-septic sheep and 0.5 h (30 min) in septic sheep. Drives the exponential during-infusion inhibition of k_peripheral1_peripheral2 (-6.40).",
      source_name = "Underefter"
    )
  )

  covariatesDataExcluded <- list(
    SCORE_ADRENERGIC_DOPAMINE = list(
      description = "Strength of dopamine-receptor stimulation of the vasoactive drug (Table 1 activity code)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Carried as a candidate covariate (PML 'Dopamin') but not retained in the final model; the Discussion states dopamine receptors did not affect fluid distribution.",
      source_name = "Dopamin"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Carried as a candidate covariate (PML 'BW') but not retained in the final model.",
      source_name = "BW"
    ),
    MEAN_ARTERIAL_PRESSURE = list(
      description = "Mean arterial pressure",
      units = "mmHg",
      type = "continuous",
      reference_category = NULL,
      notes = "Carried as a candidate covariate (PML 'MAP') for the separate exploratory hemodynamic analysis (Supplementary Figure S1) but not retained in the final kinetic model.",
      source_name = "MAP"
    ),
    CO = list(
      description = "Cardiac output",
      units = "L/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Carried as a candidate covariate (PML 'CO'); related to the kinetics in the exploratory hemodynamic analysis (Supplementary Figure S1) but not retained in the final kinetic model.",
      source_name = "CO"
    ),
    CVP = list(
      description = "Central venous pressure",
      units = "mmHg",
      type = "continuous",
      reference_category = NULL,
      notes = "Carried as a candidate covariate (PML 'CVP') but not retained in the final model.",
      source_name = "CVP"
    )
  )

  compartmentData <- list(
    central = list(analyte = "crystalloid fluid", units = "mL", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "crystalloid fluid", units = "mL", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "crystalloid fluid", units = "mL", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "crystalloid fluid", units = "mL", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "sheep",
    n_subjects = 31L,
    n_experiments = 49L,
    weight_range = "14-35 kg (non-septic mean 32 kg, septic mean 20 kg)",
    disease_state = "non-septic awake sheep and acutely septic anaesthetised sheep (cecal ligation and puncture plus lipopolysaccharide)",
    dose_range = "20-25 mL/kg crystalloid: 0.9% saline 24 mL/kg over 20 min (non-septic) or Ringer's lactate 20 mL/kg over 30 min (septic)",
    notes = "Secondary volume-kinetic analysis of two experiment series: 6 non-septic awake sheep (4 experiments each = 24 experiments) and 25 septic anaesthetised sheep (1 experiment each). Adrenergic drugs (phenylephrine, norepinephrine, isoprenaline, dopamine, esmolol) given as constant-rate infusions. Analysis based on 1134 plasma-dilution measurements (23 per experiment) and 193 urine outputs over 180 min. The Abstract's 'forty-nine sheep' counts the 49 experiments; 31 animals were used."
  )

  ini({
    # Structural volume-kinetic typical values (main paper Table 3, final estimates;
    # confirmed by the Supplementary File 1 'Complete parameter equations')
    lvc                        <- log(1220);    label("Operational central plasma volume Vc (mL)")                                    # Table 3 tvVc = 1.22 L; Supplement 'Vc = 1220 mL'
    lkel                       <- log(0.0474);  label("Urinary elimination rate constant k10 (1/min)")                                # Table 3 tvk10 = 47.4e-3 /min
    lk12                       <- log(0.0567);  label("Central to fast-exchange interstitial rate constant k12 (1/min)")             # Table 3 tvk12 = 56.7e-3 /min
    lk21                       <- log(0.0635);  label("Fast-exchange interstitial to central rate constant k21 (1/min)")             # Table 3 tvk21 = 63.5e-3 /min
    lk_peripheral1_peripheral2 <- log(4.47e-5); label("Fast- to slow-exchange interstitial catenary rate constant k23 (1/min)")      # Table 3 tvk23 = 4.47e-5 /min
    lk_peripheral2_peripheral1 <- log(8.69e-4); label("Slow- to fast-exchange interstitial catenary rate constant k32 (1/min)")      # Table 3 tvk32 = 86.9e-5 /min

    # Covariate effects (main paper Table 3 and Supplementary File 1 'Complete parameter equations')
    cov_score_adrenergic_beta1_k12                 <-  0.0628; label("Linear slope of beta1-adrenergic score on k12 (unitless)")                                         # Supplement eq: k12 = 0.0567 * (1 + 0.0628 * (beta1 - 0.62))
    cov_score_adrenergic_beta1_k21                 <- -0.16;   label("Linear slope of beta1-adrenergic score on k21 (unitless)")                                         # Table 3 / Supplement eq: k21 = 0.0635 * (1 - 0.16 * (beta1 - 0.62))
    cov_dis_sepsis_k_peripheral1_peripheral2       <-  7.43;   label("Exponential effect of sepsis on k_peripheral1_peripheral2 (unitless)")                             # Table 3 / Supplement eq: k23 = 4.47e-5 * exp(7.43 * sepsis) * ...
    cov_infusion_k_peripheral1_peripheral2         <- -6.40;   label("Exponential inhibition of k_peripheral1_peripheral2 during the ongoing infusion (unitless)")       # Table 3 / Supplement eq: k23 = ... * exp(-6.40 * during_infusion)
    cov_dis_sepsis_kel                             <- -2.94;   label("Exponential effect of sepsis on the urinary-elimination rate constant kel (unitless)")             # Table 3 / Supplement eq: k10 = 0.0474 * exp(-2.94 * sepsis) * ...
    cov_score_adrenergic_beta1_kel                 <- -0.40;   label("Linear slope of beta1-adrenergic score on kel (unitless)")                                         # Table 3 / Supplement eq: k10 = ... * (1 - 0.40 * (beta1 - 0.62)) * ...
    cov_score_adrenergic_alpha1_kel                <-  0.45;   label("Linear slope of alpha1-adrenergic score on kel (unitless)")                                        # Table 3 / Supplement eq: k10 = ... * (1 + 0.45 * (alpha1 - 0.94))

    # Residual error (Supplementary File 1 Phoenix program code; final residual SDs not
    # separately tabulated, so the PML-embedded error() values are transcribed literally)
    addSd       <- 0.0399603129388893; label("Additive residual SD on fractional plasma dilution (unitless)")                    # Supplement PML error(CEps = 0.0399603129388893)
    addSd_urine <- 283.10271487088;    label("Additive residual SD on cumulative urine volume (mL)")                             # Supplement PML error(A0Eps = 283.10271487088)
  })

  model({
    # 1. During-infusion window indicator (TINF in h; model time in min) and centred scores
    tinf_min <- TINF * 60
    t_since  <- tad(central)
    in_inf   <- (t_since >= 0) * (t_since < tinf_min)
    dbeta1   <- SCORE_ADRENERGIC_BETA1 - 0.62
    dalpha1  <- SCORE_ADRENERGIC_ALPHA1 - 0.94

    # 2. Individual volume-kinetic rate constants and central scaling volume
    vc                        <- exp(lvc)
    kel                       <- exp(lkel) *
      exp(cov_dis_sepsis_kel * DIS_SEPSIS) *
      (1 + cov_score_adrenergic_beta1_kel * dbeta1) *
      (1 + cov_score_adrenergic_alpha1_kel * dalpha1)
    k12                       <- exp(lk12) * (1 + cov_score_adrenergic_beta1_k12 * dbeta1)
    k21                       <- exp(lk21) * (1 + cov_score_adrenergic_beta1_k21 * dbeta1)
    k_peripheral1_peripheral2 <- exp(lk_peripheral1_peripheral2) *
      exp(cov_dis_sepsis_k_peripheral1_peripheral2 * DIS_SEPSIS) *
      exp(cov_infusion_k_peripheral1_peripheral2 * in_inf)
    k_peripheral2_peripheral1 <- exp(lk_peripheral2_peripheral1)

    # 3. Catenary 3-volume ODE system (states are excess fluid volumes in mL above baseline)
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
