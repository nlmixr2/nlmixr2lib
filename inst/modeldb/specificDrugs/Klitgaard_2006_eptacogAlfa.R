Klitgaard_2006_eptacogAlfa <- function() {
  description <- paste(
    "Two-compartment population PK model for recombinant activated factor",
    "VII (rFVIIa, eptacog alfa) in adult trauma patients with severe",
    "bleeding (Klitgaard 2006; n = 230, 123 rFVIIa-treated), fitted to",
    "plasma FVII coagulant activity after IV bolus doses of 200, 100 and",
    "100 ug/kg at 0, 1 and 3 h. All volumes and clearances are per kg of",
    "body weight and the dose is supplied as FVII coagulant activity",
    "units per kg. The observation is drug activity plus a",
    "subject-specific, time-constant endogenous FVII baseline. Clearance",
    "increases with the number of red blood cell units transfused after",
    "the first dose through a power function centred at 8.7 units. IIV",
    "on clearance, central volume and baseline; log-normal residual",
    "error."
  )
  reference <- paste(
    "Klitgaard T, Tabanera y Palacios R, Boffard KD, Iau PT, Warren B,",
    "Rizoli S, Rossaint R, Kluger Y, Riou B. Pharmacokinetics of",
    "recombinant activated factor VII in trauma patients with severe",
    "bleeding. Crit Care. 2006;10(4):R104. doi:10.1186/cc4977.",
    sep = " "
  )
  vignette <- "Klitgaard_2006_eptacogAlfa"
  units <- list(
    time = "h",
    dosing = "U/kg (FVII coagulant activity units per kg body weight)",
    concentration = "U/mL (FVII coagulant activity)"
  )

  compartmentData <- list(
    central = list(
      analyte = "eptacogAlfa",
      units = "U/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "eptacogAlfa",
      units = "U/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    TRANSF_RBC_POSTDOSE = list(
      description = paste(
        "Number of red blood cell units transfused after the first",
        "rFVIIa dose"
      ),
      units = "RBC units",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. Klitgaard 2006 Results: 'RBC is the RBC",
        "requirement after the first dose of rFVIIa and 8.7 is the",
        "average post-dose RBC requirement of the trauma population'.",
        "The post-dose counting window is not stated in the paper. The",
        "covariate is measured after dosing, so it describes the",
        "bleeding course rather than a quantity known when the dose is",
        "chosen. Table 3 and Figure 4 evaluate 0, 8.7, 20, 30 and 40",
        "units."
      ),
      source_name = "RBC"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested as a covariate and not retained (Klitgaard 2006",
        "Materials and methods, Population analysis). The model is",
        "parameterised per kg, so absolute CL and V scale linearly with",
        "weight through the per-kg dose."
      ),
      source_name = "body weight"
    ),
    TRAUMA_PENETRATING = list(
      description = "Type of injury, penetrating (vs blunt) trauma",
      units = "(binary)",
      type = "binary",
      reference_category = "blunt trauma",
      notes = "Tested as a covariate and not retained.",
      source_name = "type of injury (blunt or penetrating)"
    ),
    INJURY_SEVERITY_SCORE = list(
      description = "Injury Severity Score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a covariate and not retained.",
      source_name = "injury severity score"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      reference_category = "male",
      notes = "Tested as a covariate and not retained.",
      source_name = "sex"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a covariate and not retained.",
      source_name = "age"
    ),
    ETHNICITY = list(
      description = "Ethnicity",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = "Tested as a covariate and not retained; categories not reported.",
      source_name = "ethnicity"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 230L,
    n_studies = 2L,
    age_range = "16-64 years (eligibility); mean 32 +/- 11 years",
    sex_female_pct = 17,
    disease_state = paste(
      "Blunt (n = 110) or penetrating (n = 120) trauma with severe",
      "bleeding: six RBC units within four hours of admission, dosed",
      "after the eighth RBC unit"
    ),
    dose_range = paste(
      "rFVIIa 200 ug/kg IV bolus followed by 100 ug/kg at 1 h and",
      "100 ug/kg at 3 h (n = 123); placebo (n = 107) contributed",
      "baseline FVII coagulant activity"
    ),
    regions = "Multinational (two parallel randomized placebo-controlled trials)",
    injury_severity_score = "mean 28 +/- 13",
    rbc_postdose = "mean 8.7 units after the first dose",
    notes = paste(
      "Population characteristics from Klitgaard 2006 Results.",
      "About 50 patients had frequent sampling (pre-dose, 0.5, 1, 2,",
      "3, 4, 6, 8, 12 h) and the rest sparse sampling in at least two",
      "of four windows to 12 h. FVII coagulant activity was measured",
      "with a one-stage clotting assay (LLOQ 0.06 U/mL) that does not",
      "distinguish endogenous FVII/FVIIa from rFVIIa."
    )
  )

  ini({
    lcl <- log(40.45); label("Clearance at 8.7 post-dose RBC units (mL/h/kg)") # Results equation 'CL = 40.45 x 1.014^(RBC-8.7)'; Table 2 rounds to 40 (37-44)
    lvc <- log(89); label("Central volume of distribution (mL/kg)") # Table 2 'Central compartment volume' 89 (60-132) ml/kg
    lq <- log(24); label("Inter-compartmental clearance (mL/h/kg)") # Table 2 'Inter-compartmental clearance' 24 (8-76) ml/kg/h
    lvp <- log(31); label("Peripheral volume of distribution (mL/kg)") # Table 2 'Peripheral compartment volume' 31 (13-74) ml/kg
    lrbase <- log(0.29); label("Endogenous baseline FVII coagulant activity (U/mL)") # Table 2 'Baseline concentration' 0.29 (0.27-0.31) U/ml

    cov_transf_rbc_postdose_cl <- 1.014; label("Multiplicative change in clearance per post-dose RBC unit (unitless)") # Table 2 'Delta Clearance/RBC' 1.014; Results equation base 1.014

    # Between-patient CV from Table 2, converted to log-scale variance
    # omega^2 = log(1 + CV^2) for the log-normal random effects (Statistical
    # analysis). No IIV on Q or Vp (Statistical analysis); no covariances reported.
    etalcl ~ 0.086178 # Table 2 between-patient CV 30% on clearance
    etalvc ~ 0.097490 # Table 2 between-patient CV 32% on central volume
    etalrbase ~ 0.141585 # Table 2 between-patient CV 39% on baseline

    expSd <- 0.3122; label("Log-normal residual error SD on the log scale (unitless)") # Table 2 footnote within-patient variability 32% CV; sqrt(log(1 + 0.32^2))
  })
  model({
    cl <- exp(lcl + etalcl) *
      cov_transf_rbc_postdose_cl^(TRANSF_RBC_POSTDOSE - 8.7)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    rbase <- exp(lrbase + etalrbase)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    # FVII coagulant activity = drug activity + time-constant endogenous baseline
    Cc <- central / vc + rbase
    Cc ~ lnorm(expSd)
  })
}
