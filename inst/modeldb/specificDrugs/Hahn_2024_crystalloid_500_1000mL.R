Hahn_2024_crystalloid_500_1000mL <- function() {
  description <- "Two-compartment population volume kinetic model for intravenous crystalloid fluid (500-1,000 mL) in awake healthy human volunteers"
  reference   <- "Hahn RG (2024) Front Physiol 15:1439035. doi:10.3389/fphys.2024.1439035"
  vignette    <- "Hahn_2024_crystalloid"
  units       <- list(time = "min", dosing = "mL", concentration = "mL/mL")

  covariateData <- list()

  compartmentData <- list(
    central     = list(analyte = "crystalloid fluid", units = "mL", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "crystalloid fluid", units = "mL", specimen = "tissue", verified = TRUE),
    urine       = list(analyte = "crystalloid fluid", units = "mL", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species             = "human",
    n_subjects          = 24L,
    age_mean_sd         = "28 (7) years",
    weight_mean_sd      = "74 (12) kg",
    sex_female_pct      = 30,
    baseline_hb_mean_sd = "132 (9) g/L",
    disease_state       = "healthy volunteers (awake)",
    dose_range          = "500-1,000 mL IV (mean 856 +/- 127 mL over 31 +/- 14 min; rate 33 +/- 15 mL/min)",
    regions             = "Sweden",
    notes               = "Table 1 (24 infusions) and Supplementary Material Section 6 (23 infusions listed in header): 507 plasma dilution observations, 56 urine collections (mean total urine volume 548 +/- 237 mL)."
  )

  ini({
    # Structural volume-kinetic parameters (Supplementary Material Section 6 Phoenix output)
    lvc  <- log(3457.4344);   label("Operational central plasma volume (mL)")                           # Supplement Section 6, tvV = 3457.4344 (SE 311.14898)
    lkel <- log(0.0248848);   label("Urinary elimination rate constant (1/min)")                        # Supplement Section 6, tvKe = 0.0248848 (SE 0.0046465895)
    lk12 <- log(0.035886909); label("Central to fast-exchange interstitial rate constant (1/min)")      # Supplement Section 6, tvK12 = 0.035886909 (SE 0.0056926898)
    lk21 <- log(0.016933909); label("Fast-exchange interstitial to central rate constant (1/min)")      # Supplement Section 6, tvK21 = 0.016933909 (SE 0.0025315467)

    # Residual error (Supplementary Material Section 6; IIV variances not reported for this subgroup)
    addSd       <- 0.018379859; label("Additive residual SD on fractional plasma dilution (unitless)")  # Supplement Section 6, stdev0 = 0.018379859 (SE 0.0014812957)
    addSd_urine <- 144.1064;    label("Additive residual SD on cumulative urine volume (mL)")           # Supplement Section 6, stdev1 = 144.1064 (SE 69.934306)
  })

  model({
    # Individual parameters
    vc  <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # ODE system (states are excess fluid volumes in mL; tvk23 = tvk32 = 0 in this fit)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(urine)       <-  kel * central

    # Observations and residual error
    Cc <- central / vc
    Cc ~ add(addSd)
    urine ~ add(addSd_urine)
  })
}
