Muir_2026_lactatedRingers_horse <- function() {
  description <- "Preclinical (horse). Two-volume fluid space (2-VOFS) population volume kinetic model of intravenous lactated Ringer's solution in conscious, euvolemic adult horses: the infused volume expands a central fluid space (plasma) that exchanges with a peripheral space by first-order rate constants and is excreted as urine. Plasma dilution (from albumin) and cumulative urine volume are both modelled. Systolic arterial pressure lowers the elimination rate constant and recruited haemoglobin mass from splenic contraction raises the central-to-peripheral rate constant."
  reference <- "Muir WW, Yiew XT, Bateman SW, Hahn RG. Volume kinetics of lactated Ringer's solution in adult horses. Equine Vet J. 2026;58(1):220-229. doi:10.1111/evj.14534"
  vignette <- "Muir_2026_lactatedRingers_horse"
  units <- list(time = "min", dosing = "mL", concentration = "mL/mL")

  covariateData <- list(
    SBP = list(
      description = "Systolic arterial blood pressure (indirect, oscillometric)",
      units = "mmHg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying: recorded with each blood sample (SunTech Vet 30E",
        "cuff) and entered in Phoenix as an fcovariate. Power effect on the",
        "elimination rate constant, centred at 112.5 mmHg, the mean of all",
        "measurements in all horses (Discussion, 'Simulations'; Code S1",
        "centres at mean(SAP)). Pre-infusion 107 +/- 16 mmHg, rising to",
        "124 +/- 14 mmHg during the infusion (Results)."
      ),
      source_name = "SAP"
    ),
    HGB_RECRUITED_MASS = list(
      description = "Haemoglobin mass recruited into the circulation by splenic contraction",
      units = "g",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Computed by the authors as Hbt x (albumin-derived dilution -",
        "Hb-derived dilution) (Methods, 'Volume kinetic (VK) analysis'),",
        "where the blood volume is taken as 8% of body weight. Phoenix",
        "column 'VcDeriv_Splen_Contr' (Code S1), entered as an fcovariate.",
        "Power effect on k12 centred at 152 g (Table 1 footnote). Table 1",
        "labels the covariate 'Hb (g/dL) recruitment'; that unit is a",
        "misprint for grams (Methods states the difference is a weight of",
        "Hb in g, and 152 is not a plausible blood Hb concentration). The",
        "power form needs a positive value: zero gives k12 = 0 and a",
        "negative value is undefined. The paper does not say how",
        "non-positive recruitment values were handled."
      ),
      source_name = "VcDeriv_Splen_Contr"
    )
  )

  compartmentData <- list(
    central = list(analyte = "lactated Ringer's solution", units = "mL", specimen = "plasma", verified = TRUE),
    peripheral1 = list(
      analyte = "lactated Ringer's solution",
      units = "mL",
      specimen = "tissue",
      verified = TRUE
    ),
    urine = list(analyte = "lactated Ringer's solution", units = "mL", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "horse",
    n_subjects = 13L,
    n_studies = 1L,
    age_range = "4-16 years",
    weight_range = "400-560 kg",
    weight_mean = "463 +/- 56 kg",
    sex_female_pct = 100,
    disease_state = "Healthy, conscious, euvolemic adult mares",
    dose_range = "20 mL/kg lactated Ringer's solution IV over 30 min (9.48 +/- 1.59 L)",
    co_medication = "butorphanol 0.01 mg/kg IV and midazolam 0.01 mg/kg IV about 45 min before the infusion",
    regions = "USA (Lincoln Memorial University, Tennessee)",
    notes = paste(
      "Single-baseline, multiple-subject before-and-after study (Methods,",
      "'Horses and examination', 'Study design'). Plasma albumin and blood",
      "haemoglobin at baseline, every 5 min for 60 min, then at 70, 90,",
      "110, 130, 150 and 180 min; urine volume via Foley catheter every",
      "30 min to 240 min. 252 albumin-based dilution and 92 urine-output",
      "observations were modelled (Results, 'Volume kinetics')."
    )
  )

  ini({
    # Structural fixed effects: Table 1 (final covariate model, Phoenix 8.4 FOCE-ELS)
    lvc <- log(26202); label("Volume of the central fluid space (mL)") # Table 1, 'Vc' = 26,202 mL
    lkel <- log(2.11e-3); label("Elimination rate constant k10 at SBP 112.5 mmHg (1/min)") # Table 1, 'k10' = 2.11 x 10^-3 /min
    lk12 <- log(51.4e-3); label("Central-to-peripheral rate constant k12 at 152 g recruited Hb (1/min)") # Table 1, 'k12' = 51.4 x 10^-3 /min
    lk21 <- log(4.15e-3); label("Peripheral-to-central rate constant k21 (1/min)") # Table 1, 'k21' = 4.15 x 10^-3 /min

    # Covariate effects: Table 1 and its footnote equations (power models)
    cov_sbp_kel <- -4.58; label("Power exponent of SBP / 112.5 on k10 (unitless)") # Table 1, 'Effect of SAP (mm Hg) on k10' = -4.58
    cov_hgb_recruited_mass_k12 <- 0.71; label("Power exponent of recruited Hb mass / 152 g on k12 (unitless)") # Table 1, 'Effect of Hb recruitment on k12' = 0.71

    # IIV: no final-model OMEGA is printed (Table 1's CV% column is the theta
    # RSE%, SE / estimate). These are the authors' converged base 2-VOFS
    # values, loaded as initial estimates for the covariate search in Code S1.
    etalvc ~ fixed(0.02389072) # Code S1 ranef(diag(nV, nKe, nK12, nK21)), base-model nV
    etalkel ~ fixed(0.82471347) # Code S1 ranef, base-model nKe
    etalk12 ~ fixed(0.13558084) # Code S1 ranef, base-model nK12
    etalk21 ~ fixed(0.59101371) # Code S1 ranef, base-model nK21

    # Residual error: additive on both outputs (Code S1 observe(CObs = C + CEps),
    # observe(A0Obs = A0 + A0Eps)). Base 2-VOFS values loaded as initials in Code S1.
    addSd <- fixed(0.037263261745364); label("Additive residual SD on plasma dilution (mL/mL)") # Code S1 error(CEps = 0.037263261745364)
    addSd_urine <- fixed(184.888123037488); label("Additive residual SD on cumulative urine volume (mL)") # Code S1 error(A0Eps = 184.888123037488)
  })

  model({
    # Individual parameters (Table 1 footnote equations; exponential IIV per Code S1 stparm())
    vc <- exp(lvc + etalvc)
    kel <- exp(lkel + etalkel) * (SBP / 112.5)^cov_sbp_kel
    k12 <- exp(lk12 + etalk12) * (HGB_RECRUITED_MASS / 152)^cov_hgb_recruited_mass_k12
    k21 <- exp(lk21 + etalk21)

    # States are volume expansions above baseline (mL): central = vc_expanded - Vc,
    # peripheral1 = vp_expanded - Vp (Methods differential equations; Code S1 A1, A2, A0)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(urine) <- kel * central

    # Plasma dilution (Alb0 - Albt) / Albt equals the central expansion / Vc (Code S1 C = A1 / V)
    Cc <- central / vc

    Cc ~ add(addSd)
    urine ~ add(addSd_urine)
  })
}
