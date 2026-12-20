Hahn_2024_crystalloid_haemorrhage <- function() {
  description <- "Three-compartment catenary population volume kinetic model for intravenous crystalloid fluid after experimental blood withdrawal (haemorrhage) in healthy human volunteers"
  reference   <- "Hahn RG (2024) Front Physiol 15:1439035. doi:10.3389/fphys.2024.1439035"
  vignette    <- "Hahn_2024_crystalloid"
  units       <- list(time = "min", dosing = "mL", concentration = "mL/mL")

  covariateData <- list(
    TINF = list(
      description        = "Duration of the intravenous crystalloid infusion",
      units              = "h",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Converted to minutes (TINF * 60) inside model() to evaluate the during-infusion inhibition of k_peripheral1_peripheral2 against tad(central); 0.5 h (30 min) in this subgroup.",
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
    n_subjects     = 10L,
    age_mean_sd    = "28 (12) years",
    weight_mean_sd = "75 (7) kg",
    sex_female_pct = 0,
    disease_state  = "healthy male volunteers after 450 mL or 900 mL blood withdrawal (mean 650 mL)",
    dose_range     = "Mean 1,841 +/- 136 mL IV over 30 min (rate 61 +/- 5 mL/min)",
    regions        = "Sweden",
    notes          = "Table 1 and Supplementary Material Section 14: 20 infusions in 10 healthy male volunteers (10 after 450 mL and 10 after 900 mL blood withdrawal), 463 plasma dilution observations, 20 urine collections (mean total urine volume 737 +/- 428 mL)."
  )

  ini({
    # Structural volume-kinetic parameters (Supplementary Material Section 14 Phoenix output)
    lvc                        <- log(3429.8162);     label("Operational central plasma volume (mL)")                                          # Supplement Section 14, tvV = 3429.8162 (SE 236.31961)
    lkel                       <- log(0.0092924953);  label("Urinary elimination rate constant (1/min)")                                       # Supplement Section 14, tvKe = 0.0092924953 (SE 0.001198048)
    lk12                       <- log(0.053431536);   label("Central to fast-exchange interstitial rate constant (1/min)")                      # Supplement Section 14, tvK12 = 0.053431536 (SE 0.0052523008)
    lk21                       <- log(0.022104445);   label("Fast-exchange interstitial to central rate constant (1/min)")                      # Supplement Section 14, tvK21 = 0.022104445 (SE 0.0023217839)
    lk_peripheral1_peripheral2 <- log(0.0067497908);  label("Fast- to slow-exchange interstitial catenary rate constant post-infusion (1/min)") # Supplement Section 14, tvk23 = 0.0067497908 (SE 0.0011242876)
    lk_peripheral2_peripheral1 <- log(0.037194609);   label("Slow- to fast-exchange interstitial catenary rate constant (1/min)")               # Supplement Section 14, tvk32 = 0.037194609 (SE 0.0044980427)

    # Covariate effects (Supplementary Material Section 14 Phoenix output)
    e_infusion_k_peripheral1_peripheral2 <- -5.3061308; label("Exponential inhibition of k_peripheral1_peripheral2 during infusion (unitless)") # Supplement Section 14, dk23dCov11 = -5.3061308 (SE 0.3401294)

    # Residual error (Supplementary Material Section 14; IIV variances not reported for this subgroup)
    addSd       <- 0.022267944; label("Additive residual SD on fractional plasma dilution (unitless)")  # Supplement Section 14, stdev0 = 0.022267944 (SE 0.001174206)
    addSd_urine <- 209.02705;   label("Additive residual SD on cumulative urine volume (mL)")           # Supplement Section 14, stdev1 = 209.02705 (SE 23.702114)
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
