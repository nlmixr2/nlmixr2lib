Yiew_2020_tetrastarch_cat <- function() {
  description <- "Preclinical (cat). One-volume fluid space (1-VOFS) population volume kinetic model of intravenous 6% tetrastarch 130/0.4 (hydroxyethyl starch) in healthy conscious cats, from the fluid-specific analysis: the infused volume expands a single body fluid space and is eliminated as urine by a first-order rate constant. Plasma dilution (from haemoglobin and red cell count) and cumulative urine volume are modelled. Time-varying mean arterial pressure raises the elimination rate constant."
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
        "taken as 84 mmHg: the Results give the HES half-life 'when MAP was",
        "84 mmHg' and the whole-study mean MAP as 84 +/- 17 mmHg."
      ),
      source_name = "MAP"
    )
  )

  compartmentData <- list(
    central = list(analyte = "6% tetrastarch 130/0.4", units = "mL", specimen = "plasma", verified = TRUE),
    urine = list(analyte = "6% tetrastarch 130/0.4", units = "mL", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "cat (domestic shorthair)",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "27-33 weeks (median 33)",
    weight_range = "mean 4.79 +/- 0.69 kg",
    sex_female_pct = 0,
    disease_state = "Healthy, conscious, euvolemic, male intact purpose-bred cats",
    dose_range = "5 mL/kg 6% tetrastarch 130/0.4 (VOLUVEN) IV over 15 min (mean rate 1.6 mL/min)",
    co_medication = "trazodone 50-100 mg PO then butorphanol 0.4 mg/kg IV 90 min later",
    regions = "Canada (Ontario Veterinary College, University of Guelph)",
    notes = paste(
      "HES arm of a randomized, blinded 3 x 3 cross-over (Methods); 10 data",
      "sets. Estimated total urine output 19.5 +/- 14.8 mL. Fitted in Phoenix",
      "NLME 1.3 with FOCE-ELS; the 1-VOFS model was preferred over the",
      "2-VOFS model (Table 2)."
    )
  )

  ini({
    # Structural fixed effects: Table 2, HES column (1-VOFS, n = 10)
    lvc <- log(80.33); label("Volume of the expandable body fluid space V (mL)") # Table 2, HES 'Vc or V' = 80.33 mL (58.59-102.07)
    # Results: t1/2 for HES = 104 min at MAP 84 mmHg with t1/2 = ln 2 / k10
    # (Equation 6), so k10 = 0.006665 /min; Table 2 prints the rounded 0.007 /min
    lkel <- log(log(2) / 104); label("Elimination rate constant k10 at MAP 84 mmHg (1/min)") # Results: HES t1/2 = 104 min (95% CI 69-213) at MAP 84 mmHg; Table 2 'k10' = 0.007 /min (0.003-0.010)

    # Covariate effect: Results, 'Individual fluid analysis'
    cov_mean_arterial_pressure_kel <- 2.904; label("Power exponent of MAP / 84 mmHg on k10 (unitless)") # Results: HES MAP-k10 covariance 2.904 (95% CI 0.017-5.790)

    # Residual error: the paper reports neither the residual-error model nor
    # its magnitude, so both endpoints carry a zero additive SD.
    addSd <- fixed(0); label("Additive residual SD on plasma dilution; not reported (mL/mL)") # not reported in the source
    addSd_urine <- fixed(0); label("Additive residual SD on cumulative urine volume; not reported (mL)") # not reported in the source
  })

  model({
    vc <- exp(lvc)
    # k10 individual = k10 population x (MAP / mean MAP)^covariance (Results)
    kel <- exp(lkel) * (MEAN_ARTERIAL_PRESSURE / 84)^cov_mean_arterial_pressure_kel

    # State is the volume expansion above baseline (mL): central = v(t) - V
    # (Equation 2); the infusion R0 enters central
    d/dt(central) <- -kel * central
    # Urine output = k10 x (v - V) (Equation 5)
    d/dt(urine) <- kel * central

    # Plasma dilution (v - V) / V (Equation 1)
    Cc <- central / vc

    Cc ~ add(addSd)
    urine ~ add(addSd_urine)
  })
}
