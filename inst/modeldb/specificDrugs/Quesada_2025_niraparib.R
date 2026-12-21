Quesada_2025_niraparib <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "linear elimination for oral niraparib in women with platinum-sensitive",
    "recurrent ovarian cancer on maintenance therapy in routine care",
    "(Quesada 2025, ancillary PK-PD analysis of the French GINECO NiQoLe",
    "phase IV study, n = 49, 200 or 300 mg once daily). Sparse sampling (one",
    "concentration at each of day 8 and day 90) supported only CL/F and V/F",
    "with between-subject variability on CL/F; the absorption rate constant",
    "was fixed to 0.85 1/h from the EMA assessment report. No covariate was",
    "retained. The paper used individual post hoc parameters from this model",
    "to derive the day-8 steady-state trough (Cmin,ss) that drives the",
    "companion time-to-dose-limiting-toxicity model",
    "Quesada_2025_niraparib_dlt.",
    sep = " "
  )
  reference <- paste(
    "Quesada S, Puszkiel A, Jouinot A, Thomas R, Kalbacher E, Follana P,",
    "Hardy-Bessard AC, Brachet PE, Combe P, Selle F, Lebreton C, Fournel P,",
    "Mille D, Alexandre J, Grellety T, Emambux S, Le Roux D, Spaeth D,",
    "Fabbro M, Joly F, Blanchet B. Exposure-response relationship of",
    "niraparib in maintenance therapy for recurrent ovarian cancer:",
    "ancillary analysis of the French GINECO-NiQoLe study.",
    "ESMO Open. 2025;10(5):105054. doi:10.1016/j.esmoop.2025.105054.",
    "Final parameter estimates from Supplementary Table S2.",
    sep = " "
  )
  vignette <- "Quesada_2025_niraparib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "niraparib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "niraparib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested on CL/F with the COSSAC procedure in Monolix and not retained (Supplementary Material S1, Covariate analysis; Results, Population PK analysis: 'None of the tested covariates was significantly associated with niraparib CL/F')."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested on CL/F and not retained (Supplementary Material S1)."
    ),
    ECOG_GE1 = list(
      description = "ECOG performance status >= 1 (the paper grouped ECOG into 0 versus 1-2)",
      units = "(binary)",
      type = "binary",
      notes = "ECOG performance status was tested on CL/F and not retained (Supplementary Material S1); the Statistical analysis grouped it into two classes."
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Tested on CL/F and not retained (Supplementary Material S1). Only 3 of 47 patients had albumin < 35 g/L (Table 1)."
    ),
    ALT = list(
      description = "Baseline alanine aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Tested on CL/F and not retained (Supplementary Material S1)."
    ),
    AST = list(
      description = "Baseline aspartate aminotransferase",
      units = "IU/L",
      type = "continuous",
      notes = "Tested on CL/F and not retained (Supplementary Material S1)."
    ),
    ALP = list(
      description = "Baseline alkaline phosphatase",
      units = "IU/L",
      type = "continuous",
      notes = "Tested on CL/F and not retained (Supplementary Material S1)."
    ),
    GGT = list(
      description = "Baseline gamma-glutamyl transferase",
      units = "IU/L",
      type = "continuous",
      notes = "Tested on CL/F and not retained (Supplementary Material S1)."
    ),
    TBILI = list(
      description = "Baseline total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Tested on CL/F and not retained (Supplementary Material S1)."
    ),
    CRP = list(
      description = "Baseline C-reactive protein",
      units = "mg/L",
      type = "continuous",
      notes = "Tested on CL/F and not retained (Supplementary Material S1)."
    ),
    CRCL = list(
      description = "Baseline creatinine clearance (Cockcroft-Gault)",
      units = "mL/min",
      type = "continuous",
      notes = "Tested on CL/F and not retained (Supplementary Material S1). Median eGFR 71.0 mL/min (IQR 60.2-87.0) in Table 1."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 49L,
    n_studies = 1L,
    n_observations = "Up to two plasma concentrations per patient, one at day 8 and one at day 90, drawn at any time within the dosing interval",
    age_range = "median 70.5 years (IQR 65.2-74.8)",
    weight_range = "38 of 49 patients (78%) < 77 kg (Supplementary Table S1); 27 of 49 (55%) BMI >= 25 kg/m^2 (Table 1)",
    sex_female_pct = 100,
    disease_state = "Platinum-sensitive recurrent high-grade epithelial ovarian, fallopian or primary peritoneal cancer in complete or partial response after platinum-based chemotherapy, on niraparib maintenance",
    dose_range = "Niraparib 200 mg (n = 39) or 300 mg (n = 10) orally once daily as the individualised starting dose (200 mg if body weight < 77 kg and/or platelets < 150 G/L); later reductions in 100 mg steps",
    regions = "France (27 sites)",
    renal_function = "median eGFR (Cockcroft-Gault) 71.0 mL/min, IQR 60.2-87.0 (Table 1)",
    notes = "Ancillary PK-PD substudy of NiQoLe (GINECO-OV239b, NCT03752216); 49 of the 139 enrolled patients took part. Baseline characteristics did not differ from the whole cohort (Supplementary Table S1). Fitted in Monolix 2021R1 by SAEM."
  )

  ini({
    # Supplementary Table S2 'Parameter estimates of the final model'
    # (Monolix). The Discussion repeats CL/F = 11.4 L/h and V/F = 1014 L.
    lka <- fixed(log(0.85)); label("Absorption rate constant (1/h)") # Table S2: ka = 0.85 1/h (fixed); literature value from the EMA Zejula assessment report (Results, Population PK analysis)
    lcl <- log(11.4); label("Apparent clearance CL/F (L/h)") # Table S2: CL/F = 11.4 L/h (RSE 8.6%)
    lvc <- log(1014); label("Apparent volume of distribution V/F (L)") # Table S2: V/F = 1014 L (RSE 48%)

    # Monolix 'omega' is the SD of the normal random effect; variance =
    # 0.33^2 = 0.1089. The Results quote this as 'IIV in niraparib CL/F
    # was estimated at 33%'. IIV on V/F was tested and not retained.
    etalcl ~ 0.1089 # Table S2: omega on CL/F = 0.33 (RSE 18%), variance 0.33^2

    propSd <- 0.34; label("Proportional residual error (fraction)") # Table S2: proportional residual error = 0.34 (RSE 15%)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central

    # Dose in mg, volume in L: central / vc is mg/L; x 1000 gives ng/mL,
    # the unit the paper reports Cmin,ss in.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
