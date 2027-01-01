Gregoire_2026_amikacin_plasma <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption from a depot",
    "for plasma amikacin after vibrating-mesh nebulisation (20 mg/kg ideal body",
    "weight, maximum 2 g, once daily for 3 days) in intubated, mechanically",
    "ventilated ICU adults (Gregoire 2026). Apparent volume V/F scales by power",
    "functions of age (reference 64 years) and body weight (reference 79 kg); the",
    "elimination rate constant ke falls exponentially with serum creatinine at",
    "inclusion (uncentred). Log-normal inter-individual variability on ka, V/F and",
    "ke and inter-occasion (per nebulisation) variability on ka and V/F;",
    "proportional residual error. Fit independently of the companion",
    "tracheal-aspirate model (Gregoire_2026_amikacin_tracheal)."
  )
  reference <- paste(
    "Gregoire N, Barbier F, Quenot JP, Herbrecht JE, Roux D, Landais M, Schnell D,",
    "Veinstein A, Dahyot-Fizelier C, Heuze Vourc'h N, Respaud R, Tavernier E,",
    "Ehrmann S. Amikacin pharmacokinetics after nebulization among intubated",
    "patients. Crit Care. 2026. doi:10.1186/s13054-026-05965-3.",
    "Parameter estimates and covariate equations from Additional File 1, Table S3.",
    sep = " "
  )
  vignette <- "Gregoire_2026_amikacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "amikacin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "amikacin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on V/F normalised to 64 years, the value printed in the",
        "equation under Table S3 (main-text Table 1 gives a cohort median of 65",
        "years, IQR 54-73; the equation's 64 is used)."
      ),
      source_name = "age"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on V/F normalised to 79 kg (equation under Table S3; cohort median 79 kg, IQR 68-95).",
      source_name = "weight"
    ),
    CREAT = list(
      description = "Serum (plasma) creatinine at inclusion",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters ke as exp(beta * CREAT) with no centring (equation under Table S3,",
        "Ke = Kepop * exp(beta_ke_creat * Creat)), so Kepop = 0.2 h-1 is ke at",
        "CREAT = 0. Units umol/L (main-text Table 1; cohort median 68, IQR",
        "52-106): at 68 umol/L, ke = 0.0947 h-1 and ln(2)/ke = 7.3 h, the typical",
        "plasma half-life the paper reports. Baseline value, not time-varying."
      ),
      source_name = "Creat"
    ),
    OCC = list(
      description = "Nebulisation occasion index (1, 2 or 3) selecting the inter-occasion etas",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Each daily nebulisation is one occasion (up to three, on consecutive",
        "days). Give every record from the start of nebulisation k until the next",
        "nebulisation OCC = k. Records with OCC outside 1-3 carry no inter-occasion",
        "variability."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened (BIC); not retained. Ventilation and circuit settings, oxygenation",
        "(SpO2, FiO2, PaO2), sedation, muscle relaxation and nebulisation side",
        "effects were also screened and none was retained (main text Results)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 261L,
    n_studies = 1L,
    n_observations = 602L,
    age_range = "median 65 years (IQR 54-73)",
    weight_range = "median 79 kg (IQR 68-95)",
    sex_female_pct = 33.3,
    disease_state = paste(
      "Adult ICU patients on invasive mechanical ventilation for 72-96 h without",
      "suspected or confirmed ventilator-associated pneumonia, chronic renal disease,",
      "acute renal failure, renal replacement therapy, tracheostomy or systemic",
      "aminoglycoside therapy; amikacin arm of the AMIKINHAL trial (NCT03149640),",
      "nebulised amikacin for prevention of ventilator-associated pneumonia."
    ),
    dose_range = paste(
      "20 mg/kg ideal body weight (protocol maximum 2 g) placed in a vibrating-mesh",
      "nebuliser (Aerogen Solo) once daily for 3 days; administered doses 625-2500 mg",
      "(median 1625 mg); nebulisation duration median 49 min (IQR 40-56)."
    ),
    creatinine_summary = "Serum creatinine at inclusion median 68 umol/L (IQR 52-106).",
    regions = "9 ICUs in France (ancillary pharmacokinetic study of AMIKINHAL).",
    notes = paste(
      "Demographics from main-text Table 1. 602 plasma concentrations (1-5 per",
      "patient, 37 below the 0.05 mg/L LLOQ and treated as censored) over 730",
      "nebulisations. Monolix 2023R1, SAEM. Time zero is the start of the first",
      "sampled nebulisation. Systemic bioavailability is not identifiable: the",
      "volume is apparent (V/F)."
    )
  )

  ini({
    # Typical values: Additional File 1, Table S3 'Population mean'.
    lka <- log(4.13); label("First-order absorption rate constant from the depot (1/h)") # Table S3, Ka = 4.13 h-1 (RSE 39%)
    lvc <- log(533); label("Apparent volume of distribution V/F at 64 years and 79 kg (L)") # Table S3, Vpop/F = 533 L (RSE 7%)
    lkel <- log(0.2); label("Elimination rate constant at serum creatinine = 0 (1/h)") # Table S3, Kepop = 0.2 h-1 (RSE 14%)

    # Covariate effects: Table S3 and the equations printed under it.
    cov_age_vc <- -0.81; label("Power exponent of age / 64 on V/F (unitless)") # Table S3, beta_V_age = -0.81 (RSE 26%)
    cov_wt_vc <- 0.88; label("Power exponent of weight / 79 on V/F (unitless)") # Table S3, beta_V_weight = 0.88 (RSE 23%)
    cov_creat_kel <- -0.011; label("Exponential effect of serum creatinine on ke (1/(umol/L))") # Table S3, beta_Ke_creat = -0.011 (RSE 17%)

    # Inter-individual variability: Table S3 'Inter-individual variability
    # Estimate (CV)', omega^2 = log(CV^2 + 1).
    etalka ~ 10.95100 # Table S3, Ka IIV 23877% CV
    etalvc ~ 0.31634 # Table S3, Vpop/F IIV 61% CV
    etalkel ~ 0.28134 # Table S3, Kepop IIV 57% CV

    # Inter-occasion variability (one occasion per nebulisation, three
    # occasions) on ka and V/F only: Table S3 'Intra-individual variability
    # Estimate (%CV)', omega^2 = log(CV^2 + 1). Occasions 2 and 3 share
    # occasion 1's variance.
    etaiov_lka_1 ~ 4.37580 # Table S3, Ka IOV 886% CV
    etaiov_lka_2 ~ fixed(4.37580) # same variance as occasion 1
    etaiov_lka_3 ~ fixed(4.37580) # same variance as occasion 1
    etaiov_lvc_1 ~ 0.13488 # Table S3, Vpop/F IOV 38% CV
    etaiov_lvc_2 ~ fixed(0.13488) # same variance as occasion 1
    etaiov_lvc_3 ~ fixed(0.13488) # same variance as occasion 1

    propSd <- 0.32; label("Proportional residual error (fraction)") # Table S3, proportional error 32% (RSE 10%)
  })
  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_lka <- oc1 * etaiov_lka_1 + oc2 * etaiov_lka_2 + oc3 * etaiov_lka_3
    iov_lvc <- oc1 * etaiov_lvc_1 + oc2 * etaiov_lvc_2 + oc3 * etaiov_lvc_3

    ka <- exp(lka + etalka + iov_lka)
    # V/F = Vpop/F * (age/64)^beta_V_age * (weight/79)^beta_V_weight
    vc <- exp(lvc + etalvc + iov_lvc) * (AGE / 64)^cov_age_vc * (WT / 79)^cov_wt_vc
    # Ke = Kepop * exp(beta_ke_creat * Creat)
    kel <- exp(lkel + etalkel + cov_creat_kel * CREAT)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
