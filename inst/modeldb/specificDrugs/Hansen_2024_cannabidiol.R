Hansen_2024_cannabidiol <- function() {
  description <- paste(
    "One-compartment population PK model for oral cannabidiol (CBD)",
    "capsules in adults with multiple sclerosis at steady state (Hansen",
    "2024), with zero-order absorption of duration Tk0 directly into the",
    "central compartment, first-order linear elimination (rate constant k),",
    "apparent volume V/F, log-normal inter-individual variability on Tk0, V",
    "and k, and a combined additive + proportional residual error on",
    "whole-blood CBD. No covariate was retained (a BMI effect on Tk0 was",
    "dropped as over-parameterising), and the zero-order form was kept over",
    "a first-order-absorption model with a 0.11-unit better CBIC because",
    "the latter was over-parameterised. Population values are the",
    "means of 200 parametric-bootstrap fits, which the authors adopted as the",
    "final estimates."
  )
  reference <- paste(
    "Hansen JS, Boix F, Hasselstrom JB, Sorensen LK, Kjolby M, Gustavsen S,",
    "Hansen RM, Petersen T, Sellebjerg F, Kasch H, Rasmussen PV,",
    "Finnerup NB, Saedder EA, Svendsen KB. (2024). Pharmacokinetics and",
    "pharmacodynamics of cannabis-based medicine in a patient population",
    "included in a randomized, placebo-controlled, clinical trial.",
    "Clin Transl Sci 17(1):e13685. doi:10.1111/cts.13685"
  )
  vignette <- "Hansen_2024_cannabinoids"
  # Doses in mg of CBD per administration, V in L, concentrations reported in
  # ng/mL of whole blood: mg/L is converted with a factor of 1000 in model().
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "cannabidiol", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "SAMBA found a significant BMI effect on Tk0 in the original fit, but it improved BIC only from -1034.6 to -1048.6 and its coefficient correlated about -0.97 with Tk0, so it was judged over-parameterising and dropped before the bootstrap (Results, Pharmacokinetics). Not retained; no coefficient is printed.",
      source_name = "BMI"
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "male (0)",
      notes = "Screened with SAMBA; 'No effect of co-administration of THC, nor gender, BMI, or age, was found on CBD absorption, distribution, or elimination' (Results). Not retained.",
      source_name = "gender"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened with SAMBA; no effect (Results). Not retained.",
      source_name = "age"
    ),
    CONMED_DRONABINOL = list(
      description = "Simultaneous co-administration of delta-9-tetrahydrocannabinol (INN dronabinol; 1 = CBD given together with THC in the THC&CBD arm, 0 = CBD alone)",
      units = "(binary)",
      type = "binary",
      reference_category = "CBD alone (0)",
      notes = "Screened with SAMBA; no effect of THC co-administration on CBD PK (Results). Not retained; CBD concentrations from the CBD and THC&CBD arms were pooled.",
      source_name = "co-administration of THC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "21-67 years (all 23 substudy patients, mean 52)",
    bmi_range = "18.3-34.2 kg/m^2 (Table 1, the 10 CBD-containing-arm patients)",
    sex_female_pct = 73.9,
    race_ethnicity = c(White = 100),
    disease_state = "Multiple sclerosis with neuropathic pain and/or spasticity (MedicalCannabisMSSCI2018 PK substudy), at steady state after 29-42 days of treatment.",
    dose_range = "Oral synthetic CBD capsules, 5 mg per capsule; 1-3 capsules (5-15 mg) per administration up to three times daily (maximum 45 mg/day), taken with a meal.",
    regions = "Denmark",
    notes = paste(
      "The CBD model pooled the 6 CBD-arm and 4 THC&CBD-arm patients",
      "(Results, Pharmacokinetics). Age range and percent female are for all",
      "23 substudy patients (Results, Patients; per-arm values were not",
      "printed). Whole-blood samples at 0, 1, 2, 4, 6, 8, 10, 12, 15, 18, 21",
      "and 24 h after the first dose of the admission day; CBD LLOQ",
      "0.03 ng/mL (Methods, Study assessments)."
    )
  )

  ini({
    # Hansen 2024 Table 2: means of the population parameters over 200
    # parametric-bootstrap datasets, adopted as the final estimates (Methods,
    # PK modelling paragraph). Monolix parameterisation Tk0 / V / k of the
    # one-compartment, zero-order-absorption, linear-elimination model. The
    # Tk0pop bootstrap distribution is extremely skewed (mean 0.07 h, median
    # 2.64e-06 h, %CV 401.2); the paper adopts the mean.
    ld1 <- log(0.07)
    label("Zero-order absorption duration Tk0 (h)") # Table 2 'CBD Tk0pop' mean = 0.07
    lvc <- log(4559.78)
    label("Apparent volume of distribution V/F (L)") # Table 2 'CBD Vpop' mean = 4559.78
    lkel <- log(0.14)
    label("First-order elimination rate constant k (1/h)") # Table 2 'CBD kpop' mean = 0.14; footnote prints 'min-1' but ln2/0.14 = 4.95 h is the reported half-life, so k is per hour

    # Table 2 omega values are standard deviations of the log-normal random
    # effects (footnote: 'omega: standard deviation of the random effects');
    # variances are omega^2. No correlations were reported.
    etald1 ~ 16.0801 # Table 2 'CBD omegaTk0' = 4.01 -> 4.01^2
    etalvc ~ 0.0225 # Table 2 'CBD omegaV' = 0.15 -> 0.15^2
    etalkel ~ 0.009025 # Table 2 'CBD omegak' = 0.095 -> 0.095^2

    # Error-model parameters a and b (Table 2); Monolix combined1 form
    # y = f + (a + b * f) * e, the Monolix default.
    addSd <- 0.00054
    label("Additive residual error a (ng/mL)") # Table 2 'CBD a' mean = 0.00054
    propSd <- 0.43
    label("Proportional residual error b (fraction)") # Table 2 'CBD b' mean = 0.43
  })

  model({
    d1 <- exp(ld1 + etald1)
    vc <- exp(lvc + etalvc)
    kel <- exp(lkel + etalkel)

    # Oral dose enters the central compartment at a constant rate over d1;
    # dose records need rate = -2 so that dur() is applied.
    d / dt(central) <- -kel * central
    dur(central) <- d1

    # mg / L -> ng/mL
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
