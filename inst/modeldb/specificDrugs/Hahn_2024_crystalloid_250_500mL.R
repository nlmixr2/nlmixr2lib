Hahn_2024_crystalloid_250_500mL <- function() {
  description <- "Population volume kinetic model for intravenous crystalloid fluid (250-500 mL over 15 min) in awake healthy human volunteers"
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
    n_subjects          = 37L,
    age_mean_sd         = "44 (21) years",
    weight_mean_sd      = "79 (12) kg",
    sex_female_pct      = 22,
    baseline_hb_mean_sd = "131 (13) g/L",
    disease_state       = "healthy volunteers (awake)",
    dose_range          = "250-500 mL IV over 15 min (mean 397 +/- 242 mL; rate 26 +/- 4 mL/min)",
    regions             = "Sweden",
    notes               = "Table 1 and Supplementary Material Section 5: 37 infusions, 388 plasma dilution observations, 37 urine collections (mean total urine volume 332 +/- 244 mL). Unique subject count not separated from infusion count in Table 1."
  )

  ini({
    # Structural volume-kinetic parameters (Supplementary Material Section 5 Phoenix output)
    lvc  <- log(3107.8511);     label("Operational central plasma volume (mL)")                           # Supplement Section 5, tvV = 3107.8511 (SE 41.670234)
    lkel <- log(0.032822543);   label("Urinary elimination rate constant (1/min)")                        # Supplement Section 5, tvKe = 0.032822543 (SE 0.00045190434)
    lk12 <- log(0.00025105195); label("Central to fast-exchange interstitial rate constant (1/min)")      # Supplement Section 5, tvK12 = 0.00025105195 (SE 1.6683019e-6); tvK21, tvk23, tvk32 fixed to 0

    # Residual error (Supplementary Material Section 5; IIV variances not reported for this subgroup)
    addSd       <- 0.024722421; label("Additive residual SD on fractional plasma dilution (unitless)")    # Supplement Section 5, stdev0 = 0.024722421 (SE 0.00609597)
    addSd_urine <- 189.7452;    label("Additive residual SD on cumulative urine volume (mL)")             # Supplement Section 5, stdev1 = 189.7452 (SE 1.5851158)
  })

  model({
    # Individual parameters
    vc  <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)

    # ODE system (states are excess fluid volumes in mL; k21 = k23 = k32 = 0 in this fit)
    d/dt(central)     <- -kel * central - k12 * central
    d/dt(peripheral1) <-  k12 * central
    d/dt(urine)       <-  kel * central

    # Observations and residual error
    Cc <- central / vc
    Cc ~ add(addSd)
    urine ~ add(addSd_urine)
  })
}
