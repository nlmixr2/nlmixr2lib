Hahn_2024_crystalloid_fast <- function() {
  description <- "Three-compartment catenary population volume kinetic model for fast 15-min intravenous crystalloid infusions (>1 L) in awake healthy human volunteers"
  reference   <- "Hahn RG (2024) Front Physiol 15:1439035. doi:10.3389/fphys.2024.1439035"
  vignette    <- "Hahn_2024_crystalloid"
  units       <- list(time = "min", dosing = "mL", concentration = "mL/mL")

  covariateData <- list(
    TINF = list(
      description        = "Duration of the intravenous crystalloid infusion",
      units              = "h",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Converted to minutes (TINF * 60) inside model() to evaluate the during-infusion inhibition of k_peripheral1_peripheral2 against tad(central); 0.25 h (15 min) in this subgroup.",
      source_name        = "Cov11"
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
    n_subjects          = 29L,
    age_mean_sd         = "32 (6) years",
    weight_mean_sd      = "79 (14) kg",
    sex_female_pct      = 34,
    baseline_hb_mean_sd = "139 (13) g/L",
    disease_state       = "healthy volunteers (awake)",
    dose_range          = ">1 L IV over 15 min (mean 1,941 +/- 342 mL over 15 +/- 2 min; rate 125 +/- 22 mL/min)",
    regions             = "Sweden",
    notes               = "Table 1 and Supplementary Material Section 10: 29 fast infusions, 516 plasma dilution observations, 41 urine collections (mean total urine volume 923 +/- 358 mL)."
  )

  ini({
    # Structural volume-kinetic parameters (Supplementary Material Section 10 Phoenix output)
    lvc                        <- log(4588.6053);     label("Operational central plasma volume (mL)")                                       # Supplement Section 10, tvV = 4588.6053 (SE 300.95192)
    lkel                       <- log(0.018155095);   label("Urinary elimination rate constant (1/min)")                                    # Supplement Section 10, tvKe = 0.018155095 (SE 0.0020446085)
    lk12                       <- log(0.044337935);   label("Central to fast-exchange interstitial rate constant (1/min)")                   # Supplement Section 10, tvK12 = 0.044337935 (SE 0.0066895309)
    lk21                       <- log(0.026909191);   label("Fast-exchange interstitial to central rate constant (1/min)")                   # Supplement Section 10, tvK21 = 0.026909191 (SE 0.0059849608)
    lk_peripheral1_peripheral2 <- log(0.0052452187);  label("Fast- to slow-exchange interstitial catenary rate constant post-infusion (1/min)") # Supplement Section 10, tvk23 = 0.0052452187 (SE 0.0016752003)
    lk_peripheral2_peripheral1 <- log(0.0002450228);  label("Slow- to fast-exchange interstitial catenary rate constant (1/min)")            # Supplement Section 10, tvk32 = 0.0002450228 (SE 3.0248425e-5)

    # Covariate effects (Supplementary Material Section 10 Phoenix output)
    e_infusion_k_peripheral1_peripheral2 <- -5.4432927; label("Exponential inhibition of k_peripheral1_peripheral2 during infusion (unitless)") # Supplement Section 10, dk23dCov11 = -5.4432927 (SE 1.1778092)

    # Residual error (Supplementary Material Section 10; IIV variances not reported for this subgroup)
    addSd       <- 0.024247841; label("Additive residual SD on fractional plasma dilution (unitless)")  # Supplement Section 10, stdev0 = 0.024247841 (SE 0.0026957317)
    addSd_urine <- 148.08466;   label("Additive residual SD on cumulative urine volume (mL)")           # Supplement Section 10, stdev1 = 148.08466 (SE 55.690497)
  })

  model({
    # 1. Infusion-window indicator (time in min; TINF in h)
    tinf_min <- TINF * 60
    t_since  <- tad(central)
    in_inf   <- (t_since >= 0) * (t_since < tinf_min)

    # 2. Individual volume-kinetic parameters
    vc                        <- exp(lvc)
    kel                       <- exp(lkel)
    k12                       <- exp(lk12)
    k21                       <- exp(lk21)
    k_peripheral1_peripheral2 <- exp(lk_peripheral1_peripheral2) * exp(e_infusion_k_peripheral1_peripheral2 * in_inf)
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
