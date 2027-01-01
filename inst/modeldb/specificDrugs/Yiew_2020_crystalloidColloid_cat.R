Yiew_2020_crystalloidColloid_cat <- function() {
  description <- "Preclinical (cat). Two-volume fluid space (2-VOFS) population volume kinetic model fitted jointly to three intravenous fluids (balanced isotonic crystalloid Plasma-Lyte A, 5% hypertonic saline and 6% tetrastarch 130/0.4) in healthy conscious cats: the infused volume expands a central fluid space that exchanges with a peripheral space by first-order rate constants and is eliminated as urine. Plasma dilution (from haemoglobin and red cell count) and cumulative urine volume are modelled. Fluid type changes the central volume and time-varying mean arterial pressure scales the central-to-peripheral rate constant."
  reference <- "Yiew XT, Bateman SW, Hahn RG, Bersenas AME. Evaluation of the Distribution and Elimination of Balanced Isotonic Crystalloid, 5% Hypertonic Saline, and 6% Tetrastarch 130/0.4 Using Volume Kinetic Modeling and Analysis in Healthy Conscious Cats. Front Vet Sci. 2020;7:587564. doi:10.3389/fvets.2020.587564"
  vignette <- "Yiew_2020_fluidVolumeKinetics_cat"
  units <- list(time = "min", dosing = "mL", concentration = "mL/mL")

  covariateData <- list(
    TRT = list(
      description = "Intravenous fluid type given on the occasion",
      units = "(categorical)",
      type = "categorical",
      reference_category = "0 (Plasma-Lyte A)",
      notes = paste(
        "Coding: 0 = balanced isotonic crystalloid (PLASMA-LYTE A, 'PLA'),",
        "1 = 5% sodium chloride ('HS'), 2 = 6% tetrastarch 130/0.4",
        "(VOLUVEN, 'HES'). Three-period cross-over, so a cat carries a",
        "different TRT on each occasion. Selects the fluid-type effect on",
        "the central volume: Vc = 139 mL x exp(-1.840) for HS and",
        "x exp(-1.298) for HES (Results, 'Group fluid analysis')."
      ),
      source_name = "fluid type"
    ),
    MEAN_ARTERIAL_PRESSURE = list(
      description = "Mean arterial pressure (indirect, oscillometric)",
      units = "mmHg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying: recorded with each blood sample (Cardell 9401",
        "monitor) and 'evaluated at every time point' in the covariate",
        "search (Methods, 'Volume kinetic and covariate analyses'). Power",
        "effect on k12 divided by the mean MAP; the mean is taken as",
        "84 mmHg, the mean of all measurements (Results, 'mean 84 +/- 17",
        "mmHg'; median 86, IQR 74-93)."
      ),
      source_name = "MAP"
    )
  )

  compartmentData <- list(
    central = list(analyte = "infused intravenous fluid", units = "mL", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "infused intravenous fluid", units = "mL", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "infused intravenous fluid", units = "mL", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "cat (domestic shorthair)",
    n_subjects = 10L,
    n_studies = 1L,
    n_occasions = 29L,
    age_range = "27-33 weeks (median 33)",
    weight_range = "mean 4.79 +/- 0.69 kg",
    sex_female_pct = 0,
    disease_state = "Healthy, conscious, euvolemic, male intact purpose-bred cats",
    dose_range = paste(
      "20 mL/kg Plasma-Lyte A, 3.3 mL/kg 5% hypertonic saline or 5 mL/kg",
      "6% tetrastarch 130/0.4 IV over 15 min (mean rates 6.5, 1.1 and",
      "1.6 mL/min)"
    ),
    co_medication = "trazodone 50-100 mg PO then butorphanol 0.4 mg/kg IV 90 min later",
    regions = "Canada (Ontario Veterinary College, University of Guelph)",
    notes = paste(
      "Randomized, blinded 3 x 3 cross-over with >= 72 h washout (Methods).",
      "Plasma dilution from the mean of haemoglobin- and RBC-derived",
      "dilutions (Equation 1) at baseline, every 5 min to 20 min, every",
      "10 min to 60 min and every 15 min to 180 min; urine output from",
      "3-D bladder ultrasonography every 30 min. One PLA data set was",
      "excluded, leaving 29 occasions (Results). Fitted in Phoenix NLME",
      "1.3 with FOCE-ELS."
    )
  )

  ini({
    # Structural fixed effects: Table 1, 2-VOFS group fluid analysis (n = 29).
    # Table 1's 'CV' column is the estimate RSE% (SE / estimate), not IIV:
    # e.g. Vc 139 (83-195) gives SE = 28.6 mL = 20.6% of 139 (printed 20.49%).
    lvc <- log(139); label("Volume of the central fluid space for Plasma-Lyte A (mL)") # Table 1, 2-VOFS 'Vc' = 139 mL (83-195)
    lkel <- log(0.007); label("Elimination rate constant k10 (1/min)") # Table 1, 2-VOFS 'k10' = 0.007 /min (0.004-0.010)
    lk12 <- log(0.326); label("Central-to-peripheral rate constant k12 at MAP 84 mmHg (1/min)") # Table 1, 2-VOFS 'k12' = 0.326 /min (0.117-0.534)
    lk21 <- log(0.190); label("Peripheral-to-central rate constant k21 (1/min)") # Table 1, 2-VOFS 'k21' = 0.190 /min (0.128-0.252)

    # Covariate effects: Results, 'Group fluid analysis'
    cov_trt_hs_vc <- -1.840; label("Log-scale shift of Vc for 5% hypertonic saline vs Plasma-Lyte A (unitless)") # Results: HS covariance -1.840 (95% CI -2.089 to -1.590)
    cov_trt_hes_vc <- -1.298; label("Log-scale shift of Vc for 6% tetrastarch 130/0.4 vs Plasma-Lyte A (unitless)") # Results: HES covariance -1.298 (95% CI -1.621 to -0.975)
    cov_mean_arterial_pressure_k12 <- 0.053; label("Power exponent of MAP / 84 mmHg on k12 (unitless)") # Results: MAP-k12 covariance 0.053 (95% CI 0.029-0.077)

    # Residual error: the paper reports neither the residual-error model nor
    # its magnitude, so both endpoints carry a zero additive SD.
    addSd <- fixed(0); label("Additive residual SD on plasma dilution; not reported (mL/mL)") # not reported in the source
    addSd_urine <- fixed(0); label("Additive residual SD on cumulative urine volume; not reported (mL)") # not reported in the source
  })

  model({
    # Fluid-type effect on Vc: Vc individual = Vc population x e^covariance
    # (Results, 'Group fluid analysis'), PLA reference
    vc <- exp(lvc + cov_trt_hs_vc * (TRT == 1) + cov_trt_hes_vc * (TRT == 2))
    kel <- exp(lkel)
    # MAP effect on k12: k12 individual = k12 population x (MAP / mean MAP)^covariance
    k12 <- exp(lk12) * (MEAN_ARTERIAL_PRESSURE / 84)^cov_mean_arterial_pressure_k12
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
