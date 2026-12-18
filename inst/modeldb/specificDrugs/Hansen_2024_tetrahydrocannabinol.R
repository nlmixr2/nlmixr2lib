Hansen_2024_tetrahydrocannabinol <- function() {
  description <- paste(
    "One-compartment population PK model for oral delta-9-tetrahydrocannabinol",
    "(THC) capsules in adults with multiple sclerosis at steady state (Hansen",
    "2024), with zero-order absorption of duration Tk0 directly into the",
    "central compartment, first-order linear elimination (rate constant k),",
    "apparent volume V/F, log-normal inter-individual variability on Tk0, V",
    "and k, and a combined additive + proportional residual error on",
    "whole-blood THC. No covariate was retained. Population values are the",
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
  # Doses in mg of THC per administration, V in L, concentrations reported in
  # ng/mL of whole blood: mg/L is converted with a factor of 1000 in model().
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "tetrahydrocannabinol", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened with the Monolix SAMBA covariate search (Methods, PK modelling paragraph); no significant effect on THC PK parameters (Results, Pharmacokinetics). Not retained.",
      source_name = "BMI"
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "male (0)",
      notes = "Screened with SAMBA; 'Neither ... nor gender, BMI, or age, had a significant effect on THCs' PK parameters' (Results). Not retained.",
      source_name = "gender"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened with SAMBA; no significant effect (Results). Not retained.",
      source_name = "age"
    ),
    CONMED_CANNABIDIOL = list(
      description = "Simultaneous co-administration of cannabidiol (1 = THC given together with CBD in the THC&CBD arm, 0 = THC alone)",
      units = "(binary)",
      type = "binary",
      reference_category = "THC alone (0)",
      notes = "Screened with SAMBA; 'Neither the simultaneous co-administered CBD doses ... had a significant effect on THCs' PK parameters' (Results). Not retained; THC concentrations from the THC and THC&CBD arms were pooled.",
      source_name = "co-administration of CBD"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "21-67 years (all 23 substudy patients, mean 52)",
    bmi_range = "18.3-27.6 kg/m^2 (Table 1, the 8 THC-containing-arm patients)",
    sex_female_pct = 73.9,
    race_ethnicity = c(White = 100),
    disease_state = "Multiple sclerosis with neuropathic pain and/or spasticity (MedicalCannabisMSSCI2018 PK substudy), at steady state after 29-42 days of treatment.",
    dose_range = "Oral THC capsules, 2.5 mg per capsule; 1-3 capsules (2.5-7.5 mg) per administration up to three times daily (maximum 22.5 mg/day), taken with a meal.",
    regions = "Denmark",
    notes = paste(
      "The THC model pooled the 4 THC-arm and 4 THC&CBD-arm patients",
      "(Results, Pharmacokinetics). Age range and percent female are for all",
      "23 substudy patients (Results, Patients; per-arm values were not",
      "printed). Whole-blood samples at 0, 1, 2, 4, 6, 8, 10, 12, 15, 18, 21",
      "and 24 h after the first dose of the admission day; THC LLOQ",
      "0.025 ng/mL (Methods, Study assessments)."
    )
  )

  ini({
    # Hansen 2024 Table 2: means of the population parameters over 200
    # parametric-bootstrap datasets, adopted as the final estimates (Methods,
    # PK modelling paragraph). Monolix parameterisation Tk0 / V / k of the
    # one-compartment, zero-order-absorption, linear-elimination model.
    ld1 <- log(2.67)
    label("Zero-order absorption duration Tk0 (h)") # Table 2 'THC Tk0pop' mean = 2.67
    lvc <- log(3545.10)
    label("Apparent volume of distribution V/F (L)") # Table 2 'THC Vpop' mean = 3545.10
    lkel <- log(0.252)
    label("First-order elimination rate constant k (1/h)") # Table 2 'THC kpop' mean = 0.252; footnote prints 'min-1' but ln2/0.252 = 2.75 h is the reported half-life, so k is per hour

    # Table 2 omega values are standard deviations of the log-normal random
    # effects (footnote: 'omega: standard deviation of the random effects');
    # variances are omega^2. No correlations were reported.
    etald1 ~ 2.9241 # Table 2 'THC omegaTk0' = 1.71 -> 1.71^2
    etalvc ~ 0.1764 # Table 2 'THC omegaV' = 0.42 -> 0.42^2
    etalkel ~ 0.1521 # Table 2 'THC omegak' = 0.39 -> 0.39^2

    # Error-model parameters a and b (Table 2); Monolix combined1 form
    # y = f + (a + b * f) * e, the Monolix default.
    addSd <- 0.0002
    label("Additive residual error a (ng/mL)") # Table 2 'THC a' mean = 0.0002
    propSd <- 0.41
    label("Proportional residual error b (fraction)") # Table 2 'THC b' mean = 0.41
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
