Schouwenburg_2023_clavulanicAcid <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "estimated oral bioavailability for clavulanic acid in preterm and term",
    "neonates, pooled from two datasets (Rotterdam amoxicillin/clavulanic acid",
    "4:1 and Durham ticarcillin/clavulanic acid 30:1) covering intravenous and",
    "oral administration. Clearance is parameterized per kg body weight",
    "(0.2 L/h/kg), central volume is 0.3 L/kg (printed as 0.3 L without /kg in",
    "the conference abstract; treated as L/kg for dimensional consistency with",
    "per-kg clearance and dosing), oral bioavailability is 14%, and the",
    "absorption rate constant is 0.4 1/h. No covariates were retained after",
    "testing postnatal age, gestational age, sex, and weight (including",
    "allometric and morphometric relationships). Interindividual variability",
    "is on clearance only (65.4% CV; shrinkage 15%); the additive residual",
    "error magnitude was not reported in the abstract and is encoded as",
    "fixed(0). Earlier two-dataset conference-abstract precursor to",
    "Schouwenburg_2025_clavulanicAcid (Schouwenburg 2023, PAGE 31 Abstr 10502)."
  )
  reference <- paste(
    "Schouwenburg S, Keij F, Preijers T, Allegaert K, Tramper-Stranders G,",
    "Koch B. A pooled population pharmacokinetic study of oral and intravenous",
    "clavulanic acid in neonates. PAGE 31 (2023) Abstr 10502",
    "[www.page-meeting.org/?abstract=10502]."
  )
  vignette <- "Schouwenburg_2023_clavulanicAcid"
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/L")
  dosing <- c("depot", "central")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Confirmed against Schouwenburg 2023 PAGE 31 Abstr 10502
  # Methods ("158 clavulanic acid blood concentrations (76 intravenous and 82
  # oral)") and Results (one-compartment model with oral absorption). State
  # amounts are in mg/kg to match the per-kg clearance parameterization.
  compartmentData <- list(
    depot = list(analyte = "clavulanic acid", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "clavulanic acid", units = "mg/kg", specimen = "whole blood", verified = TRUE)
  )

  # No covariates were retained in the final model (Results: 'Allometric
  # scaling as well as other morphometric relationships were tested, but were
  # not able to improve model fit. Incorporation of the covariates on
  # clavulanic acid clearance did not further explain any variability.').
  covariateData <- list()

  # Covariates screened in the abstract Methods ('Postnatal age, gestational
  # age, sex, and weight were tested in the model as covariates to explain the
  # observed variability in pharmacokinetic parameters between patients') and
  # not retained in the final model. Documentation only; none enter model().
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight of the neonate.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested as a covariate including allometric scaling and other",
        "morphometric relationships, which did not improve model fit",
        "(Schouwenburg 2023 PAGE 31 Abstr 10502 Methods and Results).",
        "Cohort median 3.4 kg (range 0.6-4.5 kg). Because clearance is",
        "reported per kg body weight (0.2 L/h/kg), the packaged model uses",
        "per-kg dosing (mg/kg) rather than an explicit WT covariate in model()."
      ),
      source_name = "bodyweight"
    ),
    PNA = list(
      description = "Postnatal age since birth.",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested on clavulanic acid clearance and not retained (Schouwenburg",
        "2023 PAGE 31 Abstr 10502 Methods and Results). The abstract reports",
        "postnatal age in days: median 40 days (range 6-44 days). Canonical",
        "nlmixr2lib PNA carries months; no effect is encoded here."
      ),
      source_name = "postnatal age"
    ),
    GA = list(
      description = "Gestational age at birth. Time-fixed per subject.",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested as a covariate and not retained (Schouwenburg 2023 PAGE 31",
        "Abstr 10502 Methods and Results). Cohort median 39.4 weeks",
        "(range 23-41.7 weeks)."
      ),
      source_name = "gestational age"
    ),
    SEXF = list(
      description = "Female sex indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Tested as a covariate and not retained (Schouwenburg 2023 PAGE 31",
        "Abstr 10502 Methods and Results). Sex distribution was not reported",
        "in the conference abstract."
      ),
      source_name = "sex"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 60L,
    n_studies = 2L,
    n_observations = 158L,
    age_range = "postnatal age 6-44 days (median 40 days)",
    ga_range = "gestational age 23-41.7 weeks (median 39.4 weeks)",
    weight_range = "0.6-4.5 kg",
    weight_median = "3.4 kg",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract",
    disease_state = paste(
      "(pre-)term neonates treated with amoxicillin/clavulanic acid (4:1) or",
      "ticarcillin/clavulanic acid (30:1) for bacterial infection"
    ),
    dose_range = paste(
      "not reported in abstract (Rotterdam amoxicillin/clavulanic acid 4:1;",
      "Durham ticarcillin/clavulanic acid 30:1)"
    ),
    routes = paste(
      "intravenous (15 subjects, 76 concentrations) and oral (45 subjects,",
      "82 concentrations)"
    ),
    regions = "Rotterdam, The Netherlands; Durham, United States",
    notes = paste(
      "Conference abstract source (PAGE 31, 2023, Abstr 10502). Pooled two",
      "neonatal datasets: Rotterdam, the Netherlands (amoxicillin/clavulanic",
      "acid 4:1; Keij et al. 2022 RAIN trial) and Durham, United States",
      "(ticarcillin/clavulanic acid 30:1; Watt et al. 2019). Analysis was",
      "performed in NONMEM v7.5 with MCMC simulations. Postnatal age,",
      "gestational age, sex, and weight (including allometric and morphometric",
      "relationships) were tested and none were retained. This earlier",
      "two-dataset analysis differs from the later four-dataset journal",
      "publication packaged as modellib('Schouwenburg_2025_clavulanicAcid'),",
      "which includes weight allometry and a postnatal-age power effect on",
      "clearance."
    )
  )

  ini({
    # --- Structural parameters (Schouwenburg 2023 PAGE 31 Abstr 10502 Results) ---
    lka <- log(0.4)
    label("Absorption rate constant (1/h)")
    # PAGE 31 (2023) Abstr 10502 Results: 'absorbed with an estimated
    # population absorption coefficient of 0.4 h^-1'.

    lcl <- log(0.2)
    label("Typical clearance per kg body weight (L/h/kg)")
    # PAGE 31 (2023) Abstr 10502 Results: '0.2 L/h/kg for clearance'.

    lvc <- log(0.3)
    label("Typical central volume of distribution; abstract prints L without per-kg (L/kg)")
    # PAGE 31 (2023) Abstr 10502 Results: '0.3 L for the volume of
    # distribution'. Printed without '/kg' whereas clearance is in L/h/kg;
    # treated as 0.3 L/kg for dimensional consistency with per-kg CL and mg/kg
    # dosing (0.3 L total in a 3.4 kg neonate would be 0.09 L/kg and imply a
    # 0.31 h half-life). Flagged in vignette Errata.

    lfdepot <- log(0.14)
    label("Oral bioavailability (fraction)")
    # PAGE 31 (2023) Abstr 10502 Results: '14% for bioavailability'.

    # --- Interindividual variability (clearance only) ---
    etalcl ~ 0.356076
    # PAGE 31 (2023) Abstr 10502 Results: 'Inter-individual variability for
    # clearance was estimated and resulted in an unexplained variability of
    # 65.4% and shrinkage of 15%.' Converted via log-normal formula
    # omega^2 = log(0.654^2 + 1) = 0.356076. No IIV reported on V, ka, or F.

    # --- Residual unexplained variability ---
    addSd <- fixed(0)
    label("Additive residual error; value not reported in abstract (mg/L)")
    # PAGE 31 (2023) Abstr 10502 Results: 'A one-compartment model with an
    # additive residual error best described clavulanic acid pharmacokinetics.'
    # Magnitude not reported in the conference abstract; encoded as fixed(0)
    # rather than a placeholder. Flagged in vignette Errata.
  })

  model({
    # 1. Individual parameters (weight-normalized dosing: amt in mg/kg,
    #    cl in L/h/kg, vc in L/kg -> kel in 1/h and Cc in mg/L)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)

    # 2. Micro-constants
    kel <- cl / vc

    # 3. ODE system (one compartment with first-order absorption depot)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 4. Bioavailability (oral depot doses only; IV doses enter central with F = 1)
    f(depot) <- exp(lfdepot)

    # 5. Observation and error
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
