Smit_2022_amoxicillin <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption for",
    "intravenous and oral amoxicillin in hospitalized adults (intensive care,",
    "intermediate care and haematology/transplant wards) with a wide range of",
    "kidney function (Smit 2022). Clearance and volume both carry fixed",
    "allometric weight scaling (exponent 0.75, reference 70 kg); clearance is",
    "additionally proportional to the CKD-EPI estimated glomerular filtration",
    "rate (exponent fixed to 1, reference 94 mL/min/1.73 m^2). Ka is fixed",
    "from the literature (1.02 1/h) and oral bioavailability is 49.8%.",
    "Interindividual variability on Ka (fixed), CL and V; combined additive",
    "plus proportional residual error."
  )
  reference <- paste(
    "Smit C, Sen S, von Dach E, Karmime A, Lescuyer P, Tonoli D, Bielicki J,",
    "Huttner A, Pfister M. Steering Away from Current Amoxicillin Dose",
    "Reductions in Hospitalized Patients with Impaired Kidney Function to",
    "Avoid Subtherapeutic Drug Exposure. Antibiotics (Basel).",
    "2022;11(9):1190. doi:10.3390/antibiotics11091190"
  )
  vignette <- "Smit_2022_amoxicillin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  # Oral doses go to `depot` (bioavailability f(depot)); intravenous doses
  # (1-h infusions in the source simulations, Methods 2.3) go to `central`.
  # Total amoxicillin was measured in lithium-heparinized plasma by LC-MS/MS
  # (Methods 2.1), so `central` holds total plasma amoxicillin.
  compartmentData <- list(
    depot = list(analyte = "amoxicillin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "amoxicillin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline body weight. Enters CL and V as allometric power terms",
        "(WT / 70)^0.75 with the exponent FIXED at 0.75 for both parameters",
        "(Table 2 equations 'CLi = CLpop x (WT/70)^0.75 x (CKD-EPI/94)' and",
        "'Vd,i = Vd,pop x (WT/70)^0.75'). Table 1: median 70 kg (IQR 61-83,",
        "range 30-140)."
      ),
      source_name = "WT"
    ),
    CRCL = list(
      description = paste(
        "Estimated glomerular filtration rate by the 2009 creatinine CKD-EPI",
        "equation (Levey 2009, source reference 14), BSA-normalized"
      ),
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source column 'CKD-EPI'. Computed from the serum creatinine (Jaffe",
        "method) closest to the first amoxicillin concentration (Methods",
        "2.1); time-fixed per patient in the source analysis. Enters CL",
        "linearly as (CRCL / 94): the power exponent was estimated at 1.20",
        "(Supplement Table S1) and then FIXED to 1 in the final model",
        "(Results 3.2; dOFV +1.4). Not capped (capping at 120/130/140 was",
        "tested and rejected, Supplement Table S2). Not de-indexed by BSA",
        "(de-indexed CKD-EPI fitted worse, Results 3.2). Table 1: median",
        "94.4 (IQR 67.0-115.6, range 11.5-165.8) mL/min/1.73 m^2."
      ),
      source_name = "CKD-EPI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 155L,
    n_studies = 1L,
    n_concentrations = 209L,
    age_range = "16-93 years",
    age_median = "72 years (IQR 54-80)",
    weight_range = "30-140 kg",
    weight_median = "70 kg (IQR 61-83)",
    sex_female_pct = 33,
    disease_state = paste(
      "Hospitalized adults treated with amoxicillin for suspected or",
      "confirmed systemic bacterial infection (73% suspected pneumonia);",
      "69% admitted to the ICU (APACHE II median 26). Patients on",
      "extracorporeal renal replacement therapy were excluded."
    ),
    renal_function = paste(
      "CKD-EPI 11.5-165.8 mL/min/1.73 m^2 (median 94.4); K/DOQI class",
      "normal 54%, mild 21%, moderate 16%, severe 6%, kidney failure 2%."
    ),
    dose_range = paste(
      "Routine clinical intravenous or oral amoxicillin dosing; 141 (91%)",
      "IV only, 9 (6%) oral only, 5 (3%) both. 1-2 samples on the second",
      "day of treatment."
    ),
    regions = "Switzerland (University Hospital Geneva; OPTIMAL TDM study, NCT03790631)",
    notes = "Baseline demographics from Smit 2022 Table 1."
  )

  ini({
    # Structural parameters (Table 2; typical values for a 70 kg patient with
    # CKD-EPI 94 mL/min/1.73 m^2)
    lka <- fixed(log(1.02))
    label("Absorption rate constant (1/h)") # Table 2: Ka 1.02 FIX (from literature, Arancibia 1980)
    lcl <- log(17.2)
    label("Clearance for 70 kg and CKD-EPI 94 mL/min/1.73 m^2 (L/h)") # Table 2: CLpop 17.2 L/h (RSE 5%)
    lvc <- log(56.6)
    label("Volume of distribution for 70 kg (L)") # Table 2: Vd,pop 56.6 L (RSE 6%)
    lfdepot <- log(0.498)
    label("Oral bioavailability (fraction)") # Table 2: F 49.8% (RSE 15%)

    # Covariate effects (Table 2 equations; all fixed)
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL (unitless)") # Table 2: CLi = CLpop x (WT/70)^0.75 x (CKD-EPI/94)
    cov_wt_vc <- fixed(0.75)
    label("Allometric exponent of body weight on V (unitless)") # Table 2: Vd,i = Vd,pop x (WT/70)^0.75
    cov_crcl_cl <- fixed(1)
    label("Exponent of CKD-EPI eGFR on CL (unitless)") # Results 3.2: beta CKD-EPI fixed to one (linear); Table 2 equation (CKD-EPI/94)

    # IIV: Monolix reports omega as the SD of the log-normal random effect, so
    # the variance is omega^2.
    etalka ~ fixed(0.04) # Table 2: omega Ka 0.2 FIX (SD) -> 0.2^2
    etalcl ~ 0.231361 # Table 2: omega CL 0.481 (RSE 8%) (SD) -> 0.481^2
    etalvc ~ 0.051076 # Table 2: omega Vd 0.226 (RSE 20%) (SD) -> 0.226^2

    # Residual error (Table 2)
    addSd <- 0.146
    label("Additive residual error (mg/L)") # Table 2: additional error 0.146 mg/L (RSE 36%)
    propSd <- 0.226
    label("Proportional residual error (fraction)") # Table 2: proportional error 0.226 (SD) (RSE 15%)
  })
  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (CRCL / 94)^cov_crcl_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- exp(lfdepot)

    # Dose in mg, volume in L, so central / vc is mg/L (total amoxicillin).
    Cc <- central / vc
    # Monolix combined error model; the paper does not say combined1 or
    # combined2, Monolix's default 'combined1' (SD = a + b * f) is used.
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
