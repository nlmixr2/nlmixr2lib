Hahn_2024_crystalloid_inflammation <- function() {
  description <- "Three-compartment catenary population volume kinetic model for intravenous crystalloid fluid in patients with acute inflammation (appendicitis or cholecystitis)"
  reference   <- "Hahn RG (2024) Front Physiol 15:1439035. doi:10.3389/fphys.2024.1439035"
  vignette    <- "Hahn_2024_crystalloid"
  units       <- list(time = "min", dosing = "mL", concentration = "mL/mL")

  covariateData <- list(
    TINF = list(
      description        = "Duration of the intravenous crystalloid infusion",
      units              = "h",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Converted to minutes (TINF * 60) inside model() to evaluate the during-infusion inhibition of k_peripheral1_peripheral2 against tad(central); 35 min (0.5833 h) in this subgroup.",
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
    species        = "human",
    n_subjects     = 40L,
    age_mean_sd    = "44 (12) years",
    weight_mean_sd = "58 (11) kg",
    sex_female_pct = 60,
    disease_state  = "acute appendicitis or cholecystitis (awake and anaesthetised states)",
    dose_range     = "Mean 869 +/- 168 mL IV over 35 min (rate 25 +/- 5 mL/min)",
    regions        = "China",
    notes          = "Table 1 (41 infusions listed) and Supplementary Material Section 15 (40 infusions listed, matching Results text N = 40): 753 plasma dilution observations, 40 urine collections (mean total urine volume 118 +/- 105 mL). Source study: Li et al. (2018) Br J Anaesth 121:574-580."
  )

  ini({
    # Structural volume-kinetic parameters (Supplementary Material Section 15 Phoenix output)
    lvc                        <- log(1395.3324);     label("Operational central plasma volume (mL)")                                          # Supplement Section 15, tvV = 1395.3324
    lkel                       <- log(0.0026409545);  label("Urinary elimination rate constant (1/min)")                                       # Supplement Section 15, tvKe = 0.0026409545
    lk12                       <- log(0.023122848);   label("Central to fast-exchange interstitial rate constant (1/min)")                      # Supplement Section 15, tvK12 = 0.023122848
    lk21                       <- log(0.020765931);   label("Fast-exchange interstitial to central rate constant (1/min)")                      # Supplement Section 15, tvK21 = 0.020765931
    lk_peripheral1_peripheral2 <- log(0.0044530558);  label("Fast- to slow-exchange interstitial catenary rate constant post-infusion (1/min)") # Supplement Section 15, tvk23 = 0.0044530558
    lk_peripheral2_peripheral1 <- log(1.8336834e-05); label("Slow- to fast-exchange interstitial catenary rate constant (1/min)")               # Supplement Section 15, tvk32 = 1.8336834e-05

    # Covariate effects (Supplementary Material Section 15 Phoenix output)
    e_infusion_k_peripheral1_peripheral2 <- -1.0627334; label("Exponential inhibition of k_peripheral1_peripheral2 during infusion (unitless)") # Supplement Section 15, dk23dCov11 = -1.0627334

    # Residual error (Supplementary Material Section 15; IIV variances not reported for this subgroup)
    addSd       <- 0.066731553; label("Additive residual SD on fractional plasma dilution (unitless)")                  # Supplement Section 15, stdev0 = 0.066731553
    addSd_urine <- 0.046769702; label("Additive residual SD on cumulative urine volume; error form unprinted (mL)")     # Supplement Section 15, stdev1 = 0.046769702; transcribed literally as additive mL (see vignette Errata)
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
