Kirschbrown_2019_pertuzumab <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order subcutaneous",
    "absorption and bioavailability for pertuzumab administered",
    "intravenously or subcutaneously (monotherapy, comixed, or coformulated",
    "fixed-dose combination with trastuzumab and rHuPH20) in healthy male",
    "volunteers and female patients with HER2-positive early breast cancer",
    "(Kirschbrown 2019, final Model 2)."
  )
  reference <- paste(
    "Kirschbrown WP, Wynne C, Kagedal M, Wada R, Li H, Wang B, Nijem I,",
    "Badovinac Crnjevic T, Gasser H, Heeson S, Eng-Wong J, Garg A.",
    "Development of a Subcutaneous Fixed-Dose Combination of Pertuzumab",
    "and Trastuzumab: Results From the Phase Ib Dose-Finding Study.",
    "J Clin Pharmacol. 2019;59(5):702-716. doi:10.1002/jcph.1362."
  )
  vignette <- "Kirschbrown_2019_pertuzumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot       = list(analyte = "pertuzumab", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "pertuzumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "pertuzumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    ROUTE_IV = list(
      description        = "Indicator for intravenous (IV) administration of pertuzumab",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (subcutaneous)",
      notes              = paste(
        "Per-subject dosing-route indicator (1 = IV pertuzumab, 0 = SC pertuzumab).",
        "Kirschbrown 2019 Methods ('PK Analyses and Clinical Trial Simulations to Select",
        "the SC Pertuzumab Dose') states: 'The proportional residual error was estimated",
        "for SC and IV pertuzumab independently in order to estimate sigma most accurately.'",
        "Used to switch the proportional residual SD between propSd_Cc_sc (0.29) and",
        "propSd_Cc_iv (0.073) per Table 2 (Model 2). Distinct from the rxode2 cmt event",
        "column (cmt = 'central' for IV doses, cmt = 'depot' for SC doses). No structural",
        "covariates were included in the final popPK model."
      ),
      source_name        = "IV"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 82L,
    n_studies      = 1L,
    study          = paste(
      "BO30185 (NCT02738970); open-label, 2-part phase Ib dose-finding and",
      "dose-confirmation study (88 subjects enrolled overall: 48 healthy male",
      "volunteers in Part 1 across Cohorts 1-8 [n = 6 each, of whom Cohort 5",
      "received SC trastuzumab monotherapy only and 42 received pertuzumab]",
      "plus 40 female patients with early breast cancer in Part 2 Cohorts B",
      "and C [n = 20 each, all receiving pertuzumab])."
    ),
    age_range      = "18-77 years (Part 1: 18-38 years; Part 2: 37-77 years)",
    weight_range   = "52.5-119.5 kg (Part 1: 54-105 kg; Part 2: 52.5-119.5 kg)",
    sex_female_pct = 48.8,
    race_ethnicity = c(
      White = 78.0,
      Asian = 7.3,
      `Native Hawaiian or other Pacific Islander` = 6.1,
      Multiple = 4.9,
      `American Indian or Alaska Native` = 3.7
    ),
    disease_state  = paste(
      "Healthy male volunteers (Part 1, n = 42 pertuzumab-dosed; BMI 18-32 kg/m^2,",
      "LVEF >= 55%) and female patients with HER2-positive early breast cancer",
      "who had completed standard (neo)adjuvant therapy >7 months prior",
      "(Part 2, n = 40; ECOG PS 0, LVEF >= 55%)."
    ),
    dose_range     = paste(
      "Single doses of pertuzumab: 420 mg IV (Cohort 1, n = 6); 400, 600, or",
      "1200 mg SC monotherapy (Cohorts 2-4, n = 6 each); 400 or 1200 mg SC",
      "comixed with 600 mg SC trastuzumab and 2000 or 667 U/mL rHuPH20",
      "(Cohorts 6-8, n = 6 each); 600 mg SC comixed with 600 mg SC trastuzumab",
      "and 1000 U/mL rHuPH20 (Part 2 Cohort B, n = 20); 600 mg SC coformulated",
      "FDC with 600 mg SC trastuzumab and 2000 U/mL rHuPH20 (Part 2 Cohort C, n = 20)."
    ),
    regions        = "New Zealand (2 clinical sites: Christchurch and Auckland)",
    sampling       = paste(
      "Rich single-dose serum sampling through Day 85 (Part 1) and Day 43 (Part 2).",
      "SC: predose, 6, 8, 12 h, Days 2, 3, 5, 8, 10, 15, 22, 43, 85.",
      "IV: predose, 1.5, 3 h, Days 2, 3, 5, 8, 15, 22, 35, 43, 85.",
      "Validated immunoaffinity LC-MS/MS assay, LLOQ 100 ng/mL."
    ),
    notes          = paste(
      "Baseline demographics summarized in Kirschbrown 2019 Results ('Study",
      "Population and Demographics') and Supplemental Table S1. Race percentages",
      "and sex_female_pct reflect the 82 pertuzumab-dosed subjects (excluding",
      "Part 1 Cohort 5, n = 6, who received SC trastuzumab alone). Table 2 reports",
      "three sequential model fits as data accrued: Model 1a (Part 1 interim),",
      "Model 1b (Part 1 + Part 2 Cohort B), and Model 2 (final refreshed model",
      "incorporating all Part 1 and Part 2 Cohorts B and C data), which is",
      "encoded here."
    )
  )

  ini({
    # Structural PK parameters (Kirschbrown 2019 Table 2, Model 2: final model
    # fit to Part 1 and Part 2 Cohorts B and C via NONMEM v7.2 FOCEI).
    # Time = day, dose = mg, volume = L -> Cc = central / vc in mg/L = ug/mL.
    lcl     <- log(0.176); label("Clearance (L/day)")                                # Kirschbrown 2019 Table 2, Model 2 (0.176 L/d, RSE 5.5%)
    lvc     <- log(3.30);  label("Central volume of distribution (L)")               # Kirschbrown 2019 Table 2, Model 2 (3.30 L, RSE 10.5%)
    lq      <- log(0.280); label("Distributional clearance (L/day)")                 # Kirschbrown 2019 Table 2, Model 2 (0.280 L/d, RSE 13.1%)
    lvp     <- log(2.43);  label("Peripheral volume of distribution (L)")            # Kirschbrown 2019 Table 2, Model 2 (2.43 L, RSE 8.3%)
    lfdepot <- log(0.654); label("Subcutaneous absolute bioavailability (fraction)") # Kirschbrown 2019 Table 2, Model 2 (0.654, RSE 6.8%)
    # Note: Table 2 prints 'Apparent first-order absorption rate constant (L/d)'
    # which is a typesetting typo in the source for 1/d (first-order rate constant).
    lka     <- log(0.289); label("First-order SC absorption rate constant (1/day)")  # Kirschbrown 2019 Table 2, Model 2 (0.289 1/d, RSE 11.9%)

    # Inter-individual variability (Kirschbrown 2019 Methods: 'Interindividual
    # variability of clearance, central volume, and first-order absorption rate
    # constant were modeled as diagonal'; Table 2 Model 2 reports %CV).
    # Converted to log-normal variance via omega^2 = log(1 + CV^2):
    #   CL: 35%  -> log(1 + 0.35^2)  = 0.115557
    #   Vc: 7.9% -> log(1 + 0.079^2) = 0.006222
    #   ka: 68%  -> log(1 + 0.68^2)  = 0.380081
    etalcl ~ log(1 + 0.35^2)   # Kirschbrown 2019 Table 2, Model 2 (IIV CL = 35%)
    etalvc ~ log(1 + 0.079^2)  # Kirschbrown 2019 Table 2, Model 2 (IIV Vc = 7.9%)
    etalka ~ log(1 + 0.68^2)   # Kirschbrown 2019 Table 2, Model 2 (IIV ka = 68%)

    # Route-specific proportional residual error (Kirschbrown 2019 Methods and
    # Table 2 Model 2: SC = 29%, IV = 7.3%; switched via ROUTE_IV in model()).
    propSd_Cc_sc <- 0.29;  label("Proportional residual error, SC administration (fraction)") # Kirschbrown 2019 Table 2, Model 2 (29%)
    propSd_Cc_iv <- 0.073; label("Proportional residual error, IV administration (fraction)") # Kirschbrown 2019 Table 2, Model 2 (7.3%)
  })

  model({
    # Individual structural PK parameters (no covariates on structural PK)
    cl     <- exp(lcl + etalcl)
    vc     <- exp(lvc + etalvc)
    q      <- exp(lq)
    vp     <- exp(lvp)
    ka     <- exp(lka + etalka)
    fdepot <- exp(lfdepot)

    # Micro-rate constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Two-compartment disposition with first-order SC absorption from depot.
    # SC doses enter depot (with bioavailability fdepot); IV doses enter central directly.
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                                k12 * central - k21 * peripheral1
    f(depot)          <- fdepot

    # Serum pertuzumab concentration (mg / L = ug / mL)
    Cc <- central / vc

    # Route-specific proportional residual error: propSd_Cc_sc when ROUTE_IV = 0,
    # propSd_Cc_iv when ROUTE_IV = 1.
    propSd <- propSd_Cc_sc + (propSd_Cc_iv - propSd_Cc_sc) * ROUTE_IV
    Cc ~ prop(propSd)
  })
}
