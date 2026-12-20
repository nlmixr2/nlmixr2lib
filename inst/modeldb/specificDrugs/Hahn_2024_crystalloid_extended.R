Hahn_2024_crystalloid_extended <- function() {
  description <- "Two-compartment population volume kinetic model for extended 45-80 min intravenous crystalloid infusions in awake healthy human volunteers"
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
    n_subjects          = 17L,
    age_mean_sd         = "33 (7) years",
    weight_mean_sd      = "70 (12) kg",
    sex_female_pct      = 53,
    baseline_hb_mean_sd = "131 (9) g/L",
    disease_state       = "healthy volunteers (awake)",
    dose_range          = "Mean 1,321 +/- 355 mL IV over 45-80 min (mean 51 +/- 14 min; rate 26 +/- 7 mL/min)",
    regions             = "Sweden",
    notes               = "Table 1 and Supplementary Material Section 11: 17 extended infusions, 384 plasma dilution observations, 17 urine collections (mean total urine volume 764 +/- 424 mL). Three-volume model did not converge."
  )

  ini({
    # Structural volume-kinetic parameters (Supplementary Material Section 11 Phoenix output)
    lvc  <- log(2244.0784);   label("Operational central plasma volume (mL)")                           # Supplement Section 11, tvV = 2244.0784 (SE 216.39689)
    lkel <- log(0.031872616); label("Urinary elimination rate constant (1/min)")                        # Supplement Section 11, tvKe = 0.031872616 (SE 0.0083514069)
    lk12 <- log(0.054387681); label("Central to fast-exchange interstitial rate constant (1/min)")      # Supplement Section 11, tvK12 = 0.054387681 (SE 0.008434733)
    lk21 <- log(0.01344575);  label("Fast-exchange interstitial to central rate constant (1/min)")      # Supplement Section 11, tvK21 = 0.01344575 (SE 0.002533981)

    # Residual error (Supplementary Material Section 11; IIV variances not reported for this subgroup)
    addSd       <- 0.022727158; label("Additive residual SD on fractional plasma dilution (unitless)")  # Supplement Section 11, stdev0 = 0.022727158 (SE 0.002516669)
    addSd_urine <- 105.11621;   label("Additive residual SD on cumulative urine volume (mL)")           # Supplement Section 11, stdev1 = 105.11621 (SE 44.484745)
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
