Engbers_2021_caffeine <- function() {
  description <- paste(
    "One-compartment population PK model for caffeine in preterm infants with",
    "apnea of prematurity receiving caffeine with or without concomitant",
    "doxapram (Engbers 2021, PAGE 29 Abstract 9692, DINO study).",
    "First-order oral absorption with ka fixed to 4.0 1/h and bioavailability",
    "fixed to 100%, and linear elimination. Clearance increases as a power",
    "function of postnatal age (exponent 0.51, reference 23 days) and birth",
    "weight (exponent 0.71, reference 0.8 kg); volume of distribution is",
    "constant (0.513 L, no covariate scaling reported in the abstract).",
    "No statistically significant pharmacokinetic interaction with doxapram",
    "was identified. Log-normal IIV on clearance (20.5% CV); residual error",
    "was not reported in the conference abstract and is fixed to zero."
  )
  reference <- paste(
    "Engbers AGJ, Voller S, Poets CF, Knibbe CAJ, Reiss IKM, Koch BCP,",
    "Flint RB, Simons SHP. Lack of pharmacokinetic interaction between",
    "doxapram and caffeine for the treatment of preterm infants with apnea.",
    "PAGE 29 (2021) Abstr 9692 [www.page-meeting.org/?abstract=9692].",
    sep = " "
  )
  vignette <- "Engbers_2021_caffeine"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  # Oral/enteral doses enter depot (ka = 4.0 1/h, F = 1); IV doses may enter
  # central directly.
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "caffeine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "caffeine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    PNA = list(
      description = "Postnatal age (chronological age since birth). Time-varying.",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Engbers 2021 PAGE 29 Abstract 9692 reports PNA in DAYS (median 20,",
        "range 0-61 days) with a typical-infant reference of 23 days for the",
        "power model (PNA / 23)^0.51 on CL. model() converts canonical months",
        "to days using pna_days = PNA * 30.4375. Supply positive PNA values",
        "so CL > 0; at PNA = 0 exactly, the power term evaluates to zero."
      ),
      source_name = "PNA"
    ),
    WT_BIRTH = list(
      description = "Body weight at birth. Time-fixed per subject.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect (WT_BIRTH / 0.8)^0.71 on CL centred on the stated",
        "typical-infant birth weight of 0.8 kg (cohort median 0.8 kg, range",
        "0.5-1.3 kg; Engbers 2021 PAGE 29 Abstract 9692 Results)."
      ),
      source_name = "WTB"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Current body weight. Time-varying.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested as a covariate in Methods (cohort median 1.0 kg, range",
        "0.5-2.2 kg). Although Results quotes V = 513 mL for a typical infant",
        "with current weight 1.0 kg, no covariate relationship on V is stated",
        "in the abstract, so V is encoded as constant 0.513 L; see vignette",
        "Assumptions and deviations."
      ),
      source_name = "WT"
    ),
    GA = list(
      description = "Gestational age at birth. Time-fixed per subject.",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested as a covariate in Methods (cohort median 25.6 weeks, range",
        "24.0-28.0 weeks) and not retained in the final model."
      ),
      source_name = "GA"
    ),
    CONMED_DOXAPRAM = list(
      description = "Concomitant doxapram administration indicator (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (doxapram naive / no concomitant doxapram)",
      notes = paste(
        "Tested on caffeine CL during doxapram infusion and within 24, 48, or",
        "72 h after infusion (27 of 39 infants [69%] received doxapram; 65",
        "samples [39%] during infusion, 23 extra [13%] within 72 h). A +17%",
        "difference in CL did not meet significance or precision criteria",
        "(dOFV -3.5, p > 0.05, RSE 99%; dOFV -4.7 during infusion only,",
        "-3.6 up to 72 h post-infusion) and was not retained."
      ),
      source_name = "co-administration of doxapram"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    n_observations = 166L,
    age_range = "PNA 0-61 days (median 20 days)",
    ga_range = "24.0-28.0 weeks (median 25.6 weeks)",
    weight_range = "Birth weight 0.5-1.3 kg (median 0.8 kg); current weight 0.5-2.2 kg (median 1.0 kg)",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Preterm infants with apnea of prematurity receiving caffeine with or",
      "without concomitant doxapram (DINO study, NCT02421068)."
    ),
    dose_range = paste(
      "Not reported in abstract. All 39 preterm infants received caffeine;",
      "27 (69%) received additional doxapram for persistent apnea."
    ),
    regions = "The Netherlands (DINO study, NCT02421068)",
    co_medication = paste(
      "Doxapram in 27 of 39 infants (69%): 65 samples (39%) taken during",
      "doxapram infusion and 23 additional samples (13%) within 72 h after",
      "doxapram administration (10 [6%] within 24 h, 21 [12%] within 48 h).",
      "No significant pharmacokinetic interaction identified."
    ),
    notes = paste(
      "Demographics and estimates from Engbers 2021 PAGE 29 Abstract 9692",
      "Results section (NONMEM v7.3). Sex split, exact caffeine dosing",
      "schedule, and residual error were not reported in the abstract.",
      "A subsequent full article was published in Neonatology 2021;118(1):106-113",
      "(doi:10.1159/000513413); this implementation is extracted strictly",
      "from the PAGE 29 (2021) conference abstract."
    )
  )

  ini({
    # Absorption parameters fixed from Patel et al. 2013 (Ref [3]).
    lka <- fixed(log(4.0))
    label("First-order oral absorption rate constant ka from Patel 2013 (1/h)") # Engbers 2021 PAGE 29 Abstr 9692 Methods: rate of caffeine absorption fixed to 4.0 /h
    lfdepot <- fixed(log(1))
    label("Oral bioavailability F assumed complete from Patel 2013 (fraction)") # Engbers 2021 PAGE 29 Abstr 9692 Methods: bioavailability assumed to be 100%

    # Structural PK parameters for a typical preterm infant with WT_BIRTH = 0.8 kg,
    # current weight = 1.0 kg, and PNA = 23 days. Converted from mL/h and mL to
    # L/h and L so dose (mg) / vc (L) yields plasma concentration in mg/L.
    lcl <- log(0.00999)
    label("Clearance at WT_BIRTH = 0.8 kg and PNA = 23 days (L/h)") # Engbers 2021 PAGE 29 Abstr 9692 Results: CL 9.99 mL/h (RSE 4%) = 0.00999 L/h
    lvc <- log(0.513)
    label("Central volume of distribution (L)") # Engbers 2021 PAGE 29 Abstr 9692 Results: V 513 mL (RSE 16%) = 0.513 L

    # Covariate power exponents on CL.
    cov_pna_cl <- 0.51
    label("Power exponent of postnatal age (PNA/23 days) on clearance (unitless)") # Engbers 2021 PAGE 29 Abstr 9692 Results: PNA power exponent 0.51 (RSE 16%)
    cov_wt_birth_cl <- 0.71
    label("Power exponent of birth weight (WT_BIRTH/0.8 kg) on clearance (unitless)") # Engbers 2021 PAGE 29 Abstr 9692 Results: birth weight power exponent 0.71 (RSE 20%)

    # Inter-individual variability: identified on CL only (20.5% CV, RSE 11%,
    # shrinkage 11%), converted via log-normal identity omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.205^2) # Engbers 2021 PAGE 29 Abstr 9692 Results: IIV on CL 20.5% (RSE 11%, shrinkage 11%); no other IIV reported

    # Residual error: not reported in the PAGE 29 conference abstract; held at
    # zero rather than substituting a placeholder (see vignette Errata).
    propSd <- fixed(0)
    label("Proportional residual error; not reported in source (fraction)") # Engbers 2021 PAGE 29 Abstr 9692: residual error not reported; set to 0
  })

  model({
    # Recover postnatal age in days from canonical PNA (months).
    pna_days <- PNA * 30.4375

    # Individual PK parameters.
    ka <- exp(lka)
    fdepot <- exp(lfdepot)
    cl <- exp(lcl + etalcl) * (pna_days / 23)^cov_pna_cl * (WT_BIRTH / 0.8)^cov_wt_birth_cl
    vc <- exp(lvc)

    # First-order elimination micro-constant.
    kel <- cl / vc

    # One-compartment PK with first-order oral absorption.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Complete oral bioavailability (F = 1).
    f(depot) <- fdepot

    # Caffeine plasma concentration (mg / L = mg/L).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
