Koomen_2020_aleglitazar <- function() {
  description <- paste(
    "Two-compartment population PK model for oral aleglitazar (PPAR-alpha/gamma",
    "agonist, 150 ug once daily) in adults with type 2 diabetes mellitus and a",
    "recent acute coronary syndrome (Koomen 2020; AleCardio PK substudy, 514",
    "patients). First-order absorption and elimination, allometric body-weight",
    "scaling with fixed exponents (0.75 on CL/F and Q/F, 1 on V2/F and V3/F;",
    "70 kg reference assumed), a non-fasted effect on ka and a concomitant",
    "clopidogrel effect on CL/F."
  )
  reference <- paste(
    "Koomen JV, Heerspink HJL, Schrieks IC, Schwartz GG, Lincoff AM, Nicholls SJ,",
    "Svensson A, Wedel H, Weichert A, Grobbee DE, Stevens J (2020). Exposure and",
    "response analysis of aleglitazar on cardiovascular risk markers and safety",
    "outcomes: An analysis of the AleCardio trial. Diabetes Obes Metab",
    "22(1):30-38. doi:10.1111/dom.13862.",
    sep = " "
  )
  vignette <- "Koomen_2020_aleglitazar"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "aleglitazar", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "aleglitazar", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "aleglitazar", units = "ug", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Results: 'Allometric scaling with fixed power coefficients improved",
        "goodness-of-fit plots and was therefore included in the model.' The",
        "paper prints neither the exponents nor the reference weight, nor",
        "whether baseline or time-varying weight was retained (both were",
        "screened, Methods). Encoded with the standard fixed allometric",
        "exponents (0.75 on CL/F and Q/F, 1 on V2/F and V3/F) and a 70 kg",
        "reference. The 70 kg reference reproduces the paper's mean",
        "EBE-predicted AUC0-24 (142.2 and 174.7 ng*h/mL without/with",
        "clopidogrel) to within about 1%, whereas centring on the cohort",
        "weight (mean 83.7 kg) would overpredict them by about 15%; see the",
        "vignette. PK cohort mean (SD) 83.7 (20.0) kg, Table 1."
      ),
      source_name = "body weight"
    ),
    FED = list(
      description = "Non-fasted state at dosing (1 = non-fasted, 0 = fasted)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = paste(
        "Multiplicative effect on ka: ka = 0.508 * 0.807^FED (Table 2 'Linear",
        "coefficient for non-fasted conditions on absorption rate constant'",
        "= 0.807). The Discussion's 'Under fasting conditions, the absorption",
        "rate constant increased by 23.9%' (1/0.807 = 1.239) confirms that",
        "the Table 2 KA of 0.508/h is the fasted value. Study medication was",
        "taken without a specified relation to meals (Methods), so the state",
        "was recorded per PK visit."
      ),
      source_name = "food effect (fasted vs. non-fasted state)"
    ),
    CONMED_CLOPIDOGREL = list(
      description = "Concomitant clopidogrel use (1 = using clopidogrel, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no clopidogrel)",
      notes = paste(
        "Multiplicative effect on CL/F: CL/F = 1.07 * 0.836^CONMED_CLOPIDOGREL",
        "(Table 2 'Linear coefficient for clopidogrel use on apparent",
        "clearance from central compartment' = 0.836; Discussion '16.4%",
        "lower apparent clearance'). Screened as baseline co-medication",
        "(Methods); 420 of 514 PK patients used clopidogrel (Table 1). The",
        "paper attributes the effect to CYP2C8 inhibition by clopidogrel."
      ),
      source_name = "clopidogrel use"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 514L,
    n_studies = 1L,
    n_observations = 1761L,
    age_range = "mean (SD) 60.1 (9.7) years",
    weight_range = "mean (SD) 83.7 (20.0) kg",
    sex_female_pct = 24.9,
    race_ethnicity = c(Caucasian = 71.2, Asian = 23.3, `African American` = 2.9, Other = 2.5),
    disease_state = paste(
      "Type 2 diabetes mellitus with a recent acute coronary syndrome",
      "(unstable angina or acute myocardial infarction); eGFR >= 45 mL/min/1.73 m^2"
    ),
    dose_range = "Aleglitazar 150 ug orally once daily (steady state)",
    regions = "Multinational (AleCardio: 720 sites in 26 countries)",
    renal_function = "eGFR mean (SD) 79.3 (20.5) mL/min/1.73 m^2",
    co_medication = "Clopidogrel in 420 of 514 (81.7%)",
    notes = paste(
      "PK substudy of the phase 3 AleCardio trial (NCT01042769), Koomen 2020",
      "Table 1 'Pharmacokinetic analysis / All'. 1761 samples from 514",
      "patients (1-4 per patient): either predose plus three samples up to 4 h",
      "postdose at one visit (n = 117) or predose and postdose samples at two",
      "consecutive visits (n = 398). Mean HbA1c 7.9%; 20.2% smokers."
    )
  )

  ini({
    # Structural parameters -- Koomen 2020 Table 2 'Parameter estimate'. Typical
    # values for a 70 kg patient (assumed reference), fasted, without clopidogrel.
    lcl <- log(1.07); label("Apparent clearance CL/F (L/h)") # Table 2 'Cl/F' = 1.07 L/h (RSE 6.7%)
    lvc <- log(1.23); label("Apparent central volume V2/F (L)") # Table 2 'V2/F' = 1.23 L (RSE 13.7%)
    lq <- log(2.16); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 2 'Q/F' = 2.16 L/h (RSE 19.0%)
    lvp <- log(8.40); label("Apparent peripheral volume V3/F (L)") # Table 2 'V3/F' = 8.40 L (RSE 4.2%)
    lka <- log(0.508); label("First-order absorption rate constant ka, fasted (1/h)") # Table 2 'KA' = 0.508 1/h (RSE 15.5%)

    # Allometric exponents: Results 'Allometric scaling with fixed power
    # coefficients'; values not printed, standard 0.75 (clearances) and 1 (volumes).
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent of body weight on CL/F and Q/F (unitless)") # Results 'fixed power coefficients'; value not printed, standard 0.75 assumed
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent of body weight on V2/F and V3/F (unitless)") # Results 'fixed power coefficients'; value not printed, standard 1 assumed

    # Categorical covariate effects: 'linear coefficient' multiplying the parameter.
    cov_fed_ka <- 0.807; label("Non-fasted multiplicative factor on ka; power-form base (unitless)") # Table 2 'Linear coefficient for non-fasted conditions on absorption rate constant' = 0.807 (RSE 6.0%)
    cov_conmed_clopidogrel_cl <- 0.836; label("Clopidogrel multiplicative factor on CL/F; power-form base (unitless)") # Table 2 'Linear coefficient for clopidogrel use on apparent clearance' = 0.836 (RSE 6.9%)

    # Inter-individual variability (log-normal). Table 2 reports CV% only;
    # omega^2 = log(1 + CV^2). No IIV covariance reported.
    etalcl ~ 0.2818 # Table 2 CV 57.1% on Cl/F -> log(1 + 0.571^2) = 0.2818
    etalvc ~ 3.568 # Table 2 CV 587% on V2/F -> log(1 + 5.87^2) = 3.568

    # Residual error: Results 'a proportional residual error model'.
    propSd <- 0.198; label("Proportional residual error (fraction)") # Table 2 'Proportional residual error' = 0.198 (RSE 5.76%)
  })

  model({
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q *
      cov_conmed_clopidogrel_cl^CONMED_CLOPIDOGREL
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 70)^cov_wt_cl_q
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc_vp
    ka <- exp(lka) * cov_fed_ka^FED

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in ug and volumes in L give ug/L = ng/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
