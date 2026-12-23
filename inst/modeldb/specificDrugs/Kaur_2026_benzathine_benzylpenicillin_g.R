Kaur_2026_benzathine_benzylpenicillin_g <- function() {
  description <- paste(
    "One-compartment typical-value PK model for serum benzylpenicillin after",
    "intramuscular benzathine benzylpenicillin G (benzathine penicillin G,",
    "Penidure LA 12) in Indian children and adolescents with chronic rheumatic",
    "heart disease receiving 3-weekly secondary prophylaxis (Kaur 2026).",
    "Fitted with uniform weighting to pooled mean serum concentrations at",
    "48, 144 and 336 h with first-order absorption (Ka = 0.0335 1/h,",
    "t1/2,abs = 20.7 h) and first-order elimination (CL/F = 106.5 L/h,",
    "V/F = 29,110 L, apparent t1/2 = 189.5 h). No covariates,",
    "inter-individual variability, or residual-error magnitude were reported",
    "in the source; no etas are declared and additive residual error is fixed",
    "at zero.",
    sep = " "
  )
  reference <- paste(
    "Kaur K, Sachdeva S, Kumar D, Velpandian T, Bhatt DD. Serum penicillin",
    "levels in Indian children and adolescents with rheumatic heart disease",
    "receiving benzathine penicillin G prophylaxis. Ann Pediatr Cardiol.",
    "2026;19(1):31-36. doi:10.4103/apc.apc_194_25.",
    sep = " "
  )
  vignette <- "Kaur_2026_benzathine_benzylpenicillin_g"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Doses are administered as milligrams of benzathine penicillin G salt
  # (Methods: 900 mg = 1.2 million units for weight >27 kg; 450 mg = 0.6
  # million units for weight <27 kg), and the measured analyte is serum
  # penicillin G (benzylpenicillin) quantified by LC-ESI-MS/MS. V/F and CL/F
  # are therefore apparent parameters absorbing both the salt-to-free-acid
  # mass conversion and bioavailability.
  compartmentData <- list(
    depot = list(
      analyte = "benzathine benzylpenicillin g",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "benzylpenicillin",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    BMI = list(
      description = "Body mass index at baseline; evaluated for association with serum penicillin levels but not retained in the PK model.",
      units = "kg/m^2",
      type = "continuous",
      notes = "Discussion: all children had BMI <20.7 kg/m^2 (mean 18.14 +/- 1.56 kg/m^2, none obese) and no significant association was found between serum penicillin levels and BMI.",
      source_name = "BMI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 23L,
    n_studies = 1L,
    age_range = "9-16 years (eligibility 5-18 years)",
    age_median = "13 years (mean 12.87 +/- 2.1 years)",
    weight_mean = "37.09 +/- 5.31 kg",
    height_mean = "142.52 +/- 5.50 cm",
    bmi_mean = "18.14 +/- 1.56 kg/m^2 (all <20.7 kg/m^2; none obese)",
    sex_female_pct = 52.2,
    race_ethnicity = "Indian children and adolescents (northern and eastern India; detailed ethnicity not reported)",
    disease_state = "confirmed chronic rheumatic heart disease (91.3% MR, 73.9% AR, 56.5% TR, 26.1% MS, 8.7% PR; 21.7% history of ARF recurrence) compliant with regular 3-weekly IM benzathine penicillin G prophylaxis for at least 6 months; excluded penicillin allergy, bleeding disorders, HIV, and renal disease",
    dose_range = "900 mg (1.2 million IU, n = 22, weight >27 kg) or 450 mg (0.6 million IU, n = 1, weight <27 kg) deep IM benzathine penicillin G (Penidure LA 12, Pfizer) every 21 days",
    regions = "India (ABVIMS and Dr. RML Hospital, New Delhi, serving northern and eastern India)",
    notes = paste(
      "Cross-sectional observational study conducted November 2019 to August",
      "2021. 83 serum penicillin G concentrations were assayed by validated",
      "LC-ESI-MS/MS across four sampling times: day 0 preinjection (n = 21),",
      "day 2 / 48 h (n = 23), day 6 / 144 h (n = 23), and day 14 / 336 h",
      "(n = 16). Baseline demographics: Table 1. Measured concentration",
      "distributions: Table 2 and Figure 2. Model schematic: Figure 1.",
      "Pharmacokinetic parameter estimates: Supplementary Table 1 (printed",
      "inline in Results). Observed vs predicted mean concentrations and",
      "residuals: Table 3.",
      sep = " "
    )
  )

  ini({
    # ==========================================================================
    # Structural PK parameters (naive-pooled mean fit, Supplementary Table 1)
    # ==========================================================================
    # Supplementary Table 1 reports V/F = 29.11 mg/(ng/mL) and
    # CL/F = 0.1065 mg/(ng/mL)/h. Since 1 mg = 1e6 ng and 1 mL = 1e-3 L,
    # 1 mg/(ng/mL) = 1000 L exactly, giving V/F = 29110 L and CL/F = 106.5 L/h.
    # The implied elimination rate constant CL/V = 106.5 / 29110 = 0.0036585 1/h
    # matches Supplementary Table 1 K10 = 0.00366 1/h and t1/2 K10 = 189.47 h.
    lka <- log(0.0335)
    label("First-order absorption rate constant from IM depot (1/h)") # Supplementary Table 1: Ka = 0.0335 1/h (t1/2 Ka = 20.7 h = 0.86 days)

    lcl <- log(0.1065 * 1000)
    label("Apparent clearance CL/F (L/h)") # Supplementary Table 1: CL/F = 0.1065 mg/(ng/mL)/h = 106.5 L/h (1 mg/(ng/mL) = 1000 L)

    lvc <- log(29.11 * 1000)
    label("Apparent central volume of distribution V/F (L)") # Supplementary Table 1: V/F = 29.11 mg/(ng/mL) = 29110 L (1 mg/(ng/mL) = 1000 L)

    # ==========================================================================
    # Residual variability
    # ==========================================================================
    # No inter-individual variability (omega) and no residual-error SD (sigma)
    # are reported in Kaur 2026; Table 3 states that uniform weighting
    # (weight = 1) was applied to the pooled mean concentrations. Rather than
    # invent a variance, no etas are declared and additive residual SD is fixed
    # at zero.
    addSd <- fixed(0)
    label("Additive residual error SD; not reported by the source (ng/mL)") # Table 3: uniform weighting (weight = 1), no residual SD reported
  })

  model({
    # 1. Individual parameters (typical-value model; no covariates or etas)
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    # 2. Micro-constants
    kel <- cl / vc

    # 3. ODE system (Figure 1: IM depot -> central blood/serum -> elimination)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 4. Observation and error
    # central is in mg and vc in L, so central / vc is in mg/L (ug/mL);
    # multiply by 1000 to report ng/mL, matching Tables 2-3 and
    # Supplementary Table 1.
    Cc <- central / vc * 1000
    Cc ~ add(addSd)
  })
}
