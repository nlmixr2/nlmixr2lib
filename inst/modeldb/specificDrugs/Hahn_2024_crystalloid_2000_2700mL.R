Hahn_2024_crystalloid_2000_2700mL <- function() {
  description <- "Three-compartment catenary population volume kinetic model for intravenous crystalloid fluid (2,000-2,700 mL over 30 min) in awake healthy human volunteers"
  reference   <- "Hahn RG (2024) Front Physiol 15:1439035. doi:10.3389/fphys.2024.1439035"
  vignette    <- "Hahn_2024_crystalloid"
  units       <- list(time = "min", dosing = "mL", concentration = "mL/mL")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Power covariate on central plasma volume vc centred on the subgroup mean body weight of 88 kg (Table 1 and Supplement Sections 4 and 9).",
      source_name        = "Bodyweight"
    ),
    TINF = list(
      description        = "Duration of the intravenous crystalloid infusion",
      units              = "h",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Converted to minutes (TINF * 60) inside model() to evaluate the during-infusion and post-infusion rate-constant windows against tad(central); 0.5 h (30 min) in this subgroup.",
      source_name        = "Timecov1 / TimeCov3"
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
    n_subjects          = 38L,
    age_mean_sd         = "30 (7) years",
    weight_mean_sd      = "88 (6) kg",
    sex_female_pct      = 0,
    baseline_hb_mean_sd = "139 (8) g/L",
    disease_state       = "healthy volunteers (awake)",
    dose_range          = "2,000-2,700 mL IV over 30 min (mean 2,170 +/- 143 mL; rate 72 +/- 5 mL/min)",
    regions             = "Sweden",
    notes               = "Table 1 and Supplementary Material Section 9: 38 infusions (30-min infusions only, 100% male), 1,153 plasma dilution observations, 81 urine collections (mean total urine volume 1,013 +/- 428 mL)."
  )

  ini({
    # Structural volume-kinetic parameters (Supplementary Material Section 9 Phoenix output)
    lvc                        <- log(4665.6914);     label("Operational central plasma volume at 88 kg (mL)")                                   # Supplement Section 9, tvV = 4665.6914 (SE 237.7168)
    lkel                       <- log(0.012356566);   label("Urinary elimination rate constant (1/min)")                                         # Supplement Section 9, tvKe = 0.012356566 (SE 0.0012637519)
    lk12                       <- log(0.050496161);   label("Central to fast-exchange interstitial rate constant (1/min)")                        # Supplement Section 9, tvK12 = 0.050496161 (SE 0.0042722604)
    lk21                       <- log(0.030877705);   label("Fast-exchange interstitial to central rate constant post-infusion (1/min)")          # Supplement Section 9, tvK21 = 0.030877705 (SE 0.0033134675)
    lk_peripheral1_peripheral2 <- log(0.011426584);   label("Fast- to slow-exchange interstitial catenary rate constant baseline (1/min)")        # Supplement Section 9, tvk23 = 0.011426584 (SE 0.0015403743)
    lk_peripheral2_peripheral1 <- log(0.0029625413);  label("Slow- to fast-exchange interstitial catenary rate constant (1/min)")                 # Supplement Section 9, tvk32 = 0.0029625413 (SE 0.00042720541)

    # Covariate effects (Supplementary Material Section 9 Phoenix output)
    e_wt_vc                                          <-  1.4362996;   label("Power exponent of body weight on central plasma volume (unitless)")                       # Supplement Section 9, dVdBodyweight = 1.4362996 (SE 0.1760722)
    e_infusion_k21                                   <- -0.5191764;   label("Exponential inhibition of k21 during infusion (unitless)")                                # Supplement Section 9, dK21dTimecov1 = -0.5191764 (SE 0.060968844)
    e_infusion_0to15_k_peripheral1_peripheral2       <- -5.4999749;   label("Exponential inhibition of k_peripheral1_peripheral2 during 0-15 min of infusion (unitless)") # Supplement Section 9, dk23dTimeCov3 row 1 = -5.4999749 (SE 0.95207485)
    e_infusion_15to20_k_peripheral1_peripheral2      <- -0.13218636;  label("Exponential inhibition of k_peripheral1_peripheral2 during 15-20 min of infusion (unitless)") # Supplement Section 9, dk23dTimeCov3 row 2 = -0.13218636 (SE 0.0036437668)
    e_infusion_20toend_k_peripheral1_peripheral2     <- -0.27697919;  label("Exponential inhibition of k_peripheral1_peripheral2 from 20 min to end of infusion (unitless)") # Supplement Section 9, dk23dTimeCov3 row 3 = -0.27697919 (SE 0.011764568)
    e_postinfusion_0to20_k_peripheral1_peripheral2   <- -0.099982019; label("Exponential inhibition of k_peripheral1_peripheral2 during 0-20 min post-infusion (unitless)") # Supplement Section 9, dk23dTimeCov3 row 4 = -0.099982019 (SE 0.0032562957)

    # Residual error (Supplementary Material Section 9; IIV variances not reported for this subgroup)
    addSd       <- 0.023319783; label("Additive residual SD on fractional plasma dilution (unitless)")  # Supplement Section 9, stdev0 = 0.023319783 (SE 0.0011935441)
    addSd_urine <- 443.84964;   label("Additive residual SD on cumulative urine volume (mL)")           # Supplement Section 9, stdev1 = 443.84964 (SE 76.434176)
  })

  model({
    # 1. Infusion-window time indicators (time in min; TINF in h)
    tinf_min <- TINF * 60
    t_since  <- tad(central)
    in_inf   <- (t_since >= 0) * (t_since < tinf_min)

    if (t_since >= 0 && t_since < 15) {
      k23_win <- e_infusion_0to15_k_peripheral1_peripheral2
    } else if (t_since >= 15 && t_since < 20) {
      k23_win <- e_infusion_15to20_k_peripheral1_peripheral2
    } else if (t_since >= 20 && t_since < tinf_min) {
      k23_win <- e_infusion_20toend_k_peripheral1_peripheral2
    } else if (t_since >= tinf_min && t_since < tinf_min + 20) {
      k23_win <- e_postinfusion_0to20_k_peripheral1_peripheral2
    } else {
      k23_win <- 0
    }

    # 2. Individual volume-kinetic parameters
    vc                        <- exp(lvc) * (WT / 88)^e_wt_vc
    kel                       <- exp(lkel)
    k12                       <- exp(lk12)
    k21                       <- exp(lk21) * exp(e_infusion_k21 * in_inf)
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
