Hahn_2024_crystalloid_1000_2000mL <- function() {
  description <- "Three-compartment catenary population volume kinetic model for intravenous crystalloid fluid (1,000-2,000 mL over 30 min) in awake healthy human volunteers"
  reference   <- "Hahn RG (2024) Front Physiol 15:1439035. doi:10.3389/fphys.2024.1439035"
  vignette    <- "Hahn_2024_crystalloid"
  units       <- list(time = "min", dosing = "mL", concentration = "mL/mL")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Power covariate on central plasma volume vc centred on the subgroup mean body weight of 73 kg (Supplement Section 4 worked example and Section 7).",
      source_name        = "Bodyweight"
    ),
    FORM_CRYSTALLOID_SALINE = list(
      description        = "0.9% isotonic saline versus buffered Ringer's crystalloid solution indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = 0,
      notes              = "1 = 0.9% isotonic saline (NaCl); 0 = Ringer's acetate or Ringer's lactate (reference). Exponential covariate on urinary elimination rate constant kel.",
      source_name        = "NacL11"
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
    n_subjects          = 67L,
    age_mean_sd         = "30 (7) years",
    weight_mean_sd      = "73 (9) kg",
    sex_female_pct      = 25,
    baseline_hb_mean_sd = "133 (13) g/L",
    disease_state       = "healthy volunteers (awake)",
    dose_range          = "1,000-2,000 mL IV over 30 min (mean 1,762 +/- 248 mL; rate 59 +/- 8 mL/min)",
    regions             = "Sweden",
    notes               = "Table 1 and Supplementary Material Section 7: 67 infusions (30-min infusions only), 1,952 plasma dilution observations, 81 urine collections (mean total urine volume 922 +/- 370 mL). Includes Ringer's acetate/lactate and 0.9% saline (adjusted via FORM_CRYSTALLOID_SALINE)."
  )

  ini({
    # Structural volume-kinetic parameters (Supplementary Material Section 7 Phoenix output)
    lvc                        <- log(4155.5105);     label("Operational central plasma volume at 73 kg (mL)")                                   # Supplement Section 7, tvV = 4155.5105 (SE 151.95369)
    lkel                       <- log(0.016758149);   label("Urinary elimination rate constant for Ringer's solution (1/min)")                    # Supplement Section 7, tvKe = 0.016758149 (SE 0.0013003895)
    lk12                       <- log(0.046292962);   label("Central to fast-exchange interstitial rate constant (1/min)")                        # Supplement Section 7, tvK12 = 0.046292962 (SE 0.0028294068)
    lk21                       <- log(0.030072561);   label("Fast-exchange interstitial to central rate constant post-infusion (1/min)")          # Supplement Section 7, tvK21 = 0.030072561 (SE 0.0020136838)
    lk_peripheral1_peripheral2 <- log(0.017047876);   label("Fast- to slow-exchange interstitial catenary rate constant baseline (1/min)")        # Supplement Section 7, tvk23 = 0.017047876 (SE 0.0014670459)
    lk_peripheral2_peripheral1 <- log(0.0072560295);  label("Slow- to fast-exchange interstitial catenary rate constant (1/min)")                 # Supplement Section 7, tvk32 = 0.0072560295 (SE 0.00064336281)

    # Covariate effects (Supplementary Material Section 7 Phoenix output)
    e_wt_vc                                          <-  0.75159155;  label("Power exponent of body weight on central plasma volume (unitless)")                       # Supplement Section 7, dVdBodyweight = 0.75159155 (SE 0.05969336)
    e_form_crystalloid_saline_kel                    <- -1.2740473;   label("Exponential effect of 0.9% saline on urinary elimination rate constant (unitless)")       # Supplement Section 7, dKedNacL11 = -1.2740473 (SE 0.19572225)
    e_infusion_k21                                   <- -1.0062981;   label("Exponential inhibition of k21 during infusion (unitless)")                                # Supplement Section 7, dK21dTimecov1 = -1.0062981 (SE 0.040597121)
    e_infusion_0to15_k_peripheral1_peripheral2       <- -3.4995385;   label("Exponential inhibition of k_peripheral1_peripheral2 during 0-15 min of infusion (unitless)") # Supplement Section 7, dk23dTimeCov3 row 1 = -3.4995385 (SE 0.2616565)
    e_infusion_15to20_k_peripheral1_peripheral2      <- -3.499795;    label("Exponential inhibition of k_peripheral1_peripheral2 during 15-20 min of infusion (unitless)") # Supplement Section 7, dk23dTimeCov3 row 2 = -3.499795 (SE 0.26818458)
    e_infusion_20toend_k_peripheral1_peripheral2     <- -2.268694;    label("Exponential inhibition of k_peripheral1_peripheral2 from 20 min to end of infusion (unitless)") # Supplement Section 7, dk23dTimeCov3 row 3 = -2.268694 (SE 0.072670403)
    e_postinfusion_0to20_k_peripheral1_peripheral2   <- -0.10508258;  label("Exponential inhibition of k_peripheral1_peripheral2 during 0-20 min post-infusion (unitless)") # Supplement Section 7, dk23dTimeCov3 row 4 = -0.10508258 (SE 0.0032822341)

    # Inter-individual variability (Supplementary Material Section 18 Phoenix ranef line; remaining terms truncated in source)
    etalvc  ~ 0.30355015  # Supplement Section 18 Phoenix code ranef 'nV' = 0.30355015
    etalkel ~ 1.4954665   # Supplement Section 18 Phoenix code ranef 'nKe' = 1.4954665
    etalk21 ~ 0.173917    # Supplement Section 18 Phoenix code ranef 'nK21' = 0.173917
    etalk12 ~ 0.2311694   # Supplement Section 18 Phoenix code ranef 'nK12' = 0.2311694

    # Residual error (Supplementary Material Section 7 final table estimates)
    addSd       <- 0.022467234; label("Additive residual SD on fractional plasma dilution (unitless)")  # Supplement Section 7, stdev0 = 0.022467234 (SE 0.0009644728)
    addSd_urine <- 317.22854;   label("Additive residual SD on cumulative urine volume (mL)")           # Supplement Section 7, stdev1 = 317.22854 (SE 49.190524)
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
    vc                        <- exp(lvc + etalvc) * (WT / 73)^e_wt_vc
    kel                       <- exp(lkel + etalkel) * exp(e_form_crystalloid_saline_kel * FORM_CRYSTALLOID_SALINE)
    k12                       <- exp(lk12 + etalk12)
    k21                       <- exp(lk21 + etalk21) * exp(e_infusion_k21 * in_inf)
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
