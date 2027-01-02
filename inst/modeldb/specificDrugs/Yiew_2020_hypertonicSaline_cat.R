Yiew_2020_hypertonicSaline_cat <- function() {
  description <- "Preclinical (cat). Two-volume fluid space (2-VOFS) population volume kinetic model of intravenous 5% hypertonic saline in healthy conscious cats, from the fluid-specific analysis: the infused volume expands a central fluid space that exchanges with a peripheral space by first-order rate constants and is eliminated as urine. Plasma dilution (from haemoglobin and red cell count) and cumulative urine volume are modelled. Time-varying mean arterial pressure lowers the elimination rate constant."
  reference <- "Yiew XT, Bateman SW, Hahn RG, Bersenas AME. Evaluation of the Distribution and Elimination of Balanced Isotonic Crystalloid, 5% Hypertonic Saline, and 6% Tetrastarch 130/0.4 Using Volume Kinetic Modeling and Analysis in Healthy Conscious Cats. Front Vet Sci. 2020;7:587564. doi:10.3389/fvets.2020.587564"
  vignette <- "Yiew_2020_fluidVolumeKinetics_cat"
  units <- list(time = "min", dosing = "mL", concentration = "mL/mL")

  covariateData <- list(
    MEAN_ARTERIAL_PRESSURE = list(
      description = "Mean arterial pressure (indirect, oscillometric)",
      units = "mmHg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying: recorded with each blood sample (Cardell 9401",
        "monitor) and 'evaluated at every time point' in the covariate",
        "search (Methods). Power effect on k10 divided by the mean MAP,",
        "taken as 84 mmHg: the Results give the HS half-life 'when MAP was",
        "84 mmHg' and the whole-study mean MAP as 84 +/- 17 mmHg."
      ),
      source_name = "MAP"
    )
  )

  compartmentData <- list(
    central = list(analyte = "5% hypertonic saline", units = "mL", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "5% hypertonic saline", units = "mL", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "5% hypertonic saline", units = "mL", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "cat (domestic shorthair)",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "27-33 weeks (median 33)",
    weight_range = "mean 4.79 +/- 0.69 kg",
    sex_female_pct = 0,
    disease_state = "Healthy, conscious, euvolemic, male intact purpose-bred cats",
    dose_range = "3.3 mL/kg 5% sodium chloride IV over 15 min (mean rate 1.1 mL/min)",
    co_medication = "trazodone 50-100 mg PO then butorphanol 0.4 mg/kg IV 90 min later",
    regions = "Canada (Ontario Veterinary College, University of Guelph)",
    notes = paste(
      "HS arm of a randomized, blinded 3 x 3 cross-over (Methods); 10 data",
      "sets. Estimated total urine output 16.2 +/- 8.4 mL. Fitted in Phoenix",
      "NLME 1.3 with FOCE-ELS; the 2-VOFS model was preferred over the",
      "1-VOFS model, and a three-volume osmotic model was explored but not",
      "retained (Table 2, Discussion)."
    )
  )

  ini({
    # Structural fixed effects: Table 2, HS column (2-VOFS, n = 10)
    lvc <- log(32.41); label("Volume of the central fluid space (mL)") # Table 2, HS 'Vc or V' = 32.41 mL (22.11-42.72)
    # Results: t1/2 for HS = 319 min at MAP 84 mmHg with t1/2 = ln 2 / k10
    # (Equation 6), so k10 = 0.002173 /min; Table 2 prints the rounded 0.002 /min
    lkel <- log(log(2) / 319); label("Elimination rate constant k10 at MAP 84 mmHg (1/min)") # Results: HS t1/2 = 319 min (95% CI 188-1054) at MAP 84 mmHg; Table 2 'k10' = 0.002 /min (0.000-0.004)
    lk12 <- log(0.141); label("Central-to-peripheral rate constant k12 (1/min)") # Table 2, HS 'k12' = 0.141 /min (0.018-0.263)
    lk21 <- log(0.186); label("Peripheral-to-central rate constant k21 (1/min)") # Table 2, HS 'k21' = 0.186 /min (0.048-0.323)

    # Covariate effect: Results, 'Individual fluid analysis'
    cov_mean_arterial_pressure_kel <- -2.865; label("Power exponent of MAP / 84 mmHg on k10 (unitless)") # Results: HS MAP-k10 covariance -2.865 (95% CI -5.350 to -0.380)

    # Residual error: the paper reports neither the residual-error model nor
    # its magnitude, so both endpoints carry a zero additive SD.
    addSd <- fixed(0); label("Additive residual SD on plasma dilution; not reported (mL/mL)") # not reported in the source
    addSd_urine <- fixed(0); label("Additive residual SD on cumulative urine volume; not reported (mL)") # not reported in the source
  })

  model({
    vc <- exp(lvc)
    # k10 individual = k10 population x (MAP / mean MAP)^covariance (Results)
    kel <- exp(lkel) * (MEAN_ARTERIAL_PRESSURE / 84)^cov_mean_arterial_pressure_kel
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # States are volume expansions above baseline (mL): central = vc(t) - Vc,
    # peripheral1 = vp(t) - Vp (Equations 3 and 4); the infusion R0 enters central
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # Urine output = k10 x (vc - Vc) (Equation 5)
    d/dt(urine) <- kel * central

    # Plasma dilution (vc - Vc) / Vc (Equation 1)
    Cc <- central / vc

    Cc ~ add(addSd)
    urine ~ add(addSd_urine)
  })
}
