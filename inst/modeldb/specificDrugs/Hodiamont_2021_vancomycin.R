Hodiamont_2021_vancomycin <- function() {
  description <- "Two-compartment population PK model of intravenous vancomycin in critically ill adult ICU patients (Hodiamont 2021), with allometric scaling of all parameters on total body weight (reference 70 kg), a power effect of Cockcroft-Gault creatinine clearance on CL (reference 83 mL/min), between-subject variability on CL, V1 and V2, inter-occasion variability on V1 (each dose a new occasion), and an additive residual error on log-transformed concentrations."
  reference <- paste(
    "Hodiamont CJ, Juffermans NP, Berends SE, van Vessem DJ, Hakkens N,",
    "Mathot RAA, de Jong MD, van Hest RM.",
    "Impact of a vancomycin loading dose on the achievement of target",
    "vancomycin exposure in the first 24 h and on the accompanying risk of",
    "nephrotoxicity in critically ill patients.",
    "J Antimicrob Chemother 2021;76(11):2941-2949.",
    "doi:10.1093/jac/dkab278.",
    sep = " "
  )
  vignette <- "Hodiamont_2021_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of all four PK parameters to 70 kg total body",
        "weight (Table 2 footnotes a-d): exponent 0.75 on CL and Q, 1 on V1",
        "and V2. Table 1 cohort mean 76.2 +/- 16.6 kg."
      ),
      source_name = "TBW"
    ),
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance (raw, NOT BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Methods: 'CLCR was calculated using the Cockcroft and Gault formula",
        "(CRGT)'; no BSA normalization is mentioned, so values are raw mL/min",
        "(the register's CRCL entry accepts raw Cockcroft-Gault when the",
        "source does not normalize). The weight used in the formula is not",
        "stated; total body weight is the only weight the paper collected.",
        "Power term (CRCL / 83)^0.65 on CL (Table 2 footnote a). Time-varying:",
        "daily serum creatinine was recorded and the covariate was taken from",
        "the day of each concentration sample. Table 1 cohort mean at study",
        "entry 87.6 +/- 65.7 mL/min. The paper's missing-CRCL branch (a factor",
        "0.99 on CL when CRCL was unavailable, 2.5% of samples) is not",
        "encoded; supply CRCL for every simulated record."
      ),
      source_name = "CRGT"
    ),
    OCC = list(
      description = "Dosing occasion: k for the interval from the k-th to the (k+1)-th vancomycin dose",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Methods, 'PK analysis': 'each new dose being defined as a new",
        "occasion'. Increment OCC on every dose record and keep it constant",
        "until the next dose. Consumed by the ini() nesting syntax",
        "'etaiov_lvc ~ ... | OCC'. rxode2 draws the occasion etas only when",
        "at least one simulated subject carries two or more OCC values."
      ),
      source_name = "occasion (each dose)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as a covariate in the stepwise search but did not improve the model (Results, 'Model').",
      source_name = "age"
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "male",
      notes = "Tested as a covariate in the stepwise search but did not improve the model (Results, 'Model').",
      source_name = "sex"
    ),
    RRT_CRRT_ACTIVE = list(
      description = "Continuous veno-venous haemofiltration (CVVH) running at the event (1 = on)",
      units = "(binary)",
      type = "binary",
      reference_category = "0",
      notes = paste(
        "Recorded on/off per event and tested as a covariate, but did not",
        "improve the model (Results, 'Model'). 33.7% of courses had CVVH at",
        "some time during vancomycin treatment (Table 1)."
      ),
      source_name = "CVVH"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 82L,
    n_studies = 1L,
    n_courses = 104L,
    n_observations = 609L,
    n_doses = 544L,
    age_mean = "58.8 +/- 14.0 years",
    weight_mean = "TBW 76.2 +/- 16.6 kg; height 172.3 +/- 12.0 cm; 10.6% of courses BMI > 30 kg/m^2",
    sex_female_pct = 43.3,
    renal_function = "Cockcroft-Gault CLCR at study entry 87.6 +/- 65.7 mL/min; SCr 138 +/- 120 umol/L; CVVH at any time during treatment in 33.7% of courses",
    disease_state = paste(
      "Critically ill adults in a mixed ICU receiving intravenous vancomycin,",
      "predominantly for abdominal infection and catheter-related",
      "bloodstream infection (APACHE II 18.7 +/- 7.0)."
    ),
    dose_range = paste(
      "First dose either a fixed 1000 mg (conventional-dose group, 39",
      "courses) or a weight-based 25 mg/kg loading dose capped at 2500 mg",
      "(loading-dose group, 50 courses); 15 further courses received a",
      "loading dose below or above 25 mg/kg. All followed by 1000 mg twice",
      "daily with TDM. Infusion duration not reported."
    ),
    regions = "Single-centre cohort: Amsterdam UMC, location Academic Medical Center ICU, the Netherlands; December 2013 - December 2014.",
    notes = paste(
      "Baseline demographics from Hodiamont 2021 Table 1 (all 104 courses",
      "used for model building; patients with more than one course counted",
      "once per course). Fitted in NONMEM 7.3 with FOCE-I on log-transformed",
      "concentrations measured by immunoassay (COBAS INTEGRA 400 plus,",
      "LLOQ 0.74 mg/L)."
    )
  )

  ini({
    # Structural parameters (Hodiamont 2021 Table 2, 'Final model' column),
    # for a 70 kg patient with Cockcroft-Gault CLCR 83 mL/min.
    lcl <- log(1.86); label("Clearance at WT = 70 kg and CRCL = 83 mL/min (L/h)") # Table 2 CL 1.86 L/h (RSE 6%)
    lvc <- log(13.4); label("Central volume at WT = 70 kg (L)") # Table 2 V1 13.4 L (RSE 14%)
    lq <- log(7.57); label("Intercompartmental clearance at WT = 70 kg (L/h)") # Table 2 Q 7.57 L/h (RSE 7%)
    lvp <- log(36.9); label("Peripheral volume at WT = 70 kg (L)") # Table 2 V2 36.9 L (RSE 7%)

    # Allometric exponents are fixed theory-based values (Methods: 'PK
    # parameters were normalized by allometric scaling'; Table 2 footnotes
    # a-d print them without uncertainty).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on (WT/70) for CL (unitless)") # Table 2 footnote a: (TBW/70)^0.75
    cov_wt_q <- fixed(0.75); label("Allometric exponent on (WT/70) for Q (unitless)") # Table 2 footnote c: (TBW/70)^0.75
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on (WT/70) for V1 and V2 (unitless)") # Table 2 footnotes b and d: (TBW/70), linear

    cov_crcl_cl <- 0.65; label("Power exponent on (CRCL/83) for CL (unitless)") # Table 2 'CRGT on CL' 0.65 (RSE 8%); footnote a (CRGT/83)^0.65

    # Between-subject variability. Table 2 footnote e: CV% = sqrt(exp(omega^2) - 1) x 100,
    # so omega^2 = log(1 + CV^2).
    etalcl ~ 0.216775 # Table 2 IIV CL 49.2% CV: log(1 + 0.492^2)
    etalvc ~ 0.978898 # Table 2 IIV V1 128.9% CV: log(1 + 1.289^2)
    etalvp ~ 0.382871 # Table 2 IIV V2 68.3% CV: log(1 + 0.683^2)

    # Inter-occasion variability on V1, each dose a new occasion. Written as a
    # literal: with a '| OCC' condition lotri drops an enclosing log().
    etaiov_lvc ~ 0.291717 | OCC # Table 2 IOV V1 58.2% CV: log(1 + 0.582^2)

    # Residual error: 'additive' error on log-transformed data (Methods: models
    # 'were fitted on log-transformed data'), i.e. exponential in linear space.
    # Table 2 prints 0.209, read as the log-scale SD (see the vignette).
    expSd <- 0.209; label("Log-scale residual SD (unitless)") # Table 2 'Additive error' 0.209 (RSE 2%)
  })
  model({
    # Individual PK parameters (Table 2 footnotes a-d). The missing-CRCL
    # branch (factor 0.99 when CRGT was unavailable) is not encoded.
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (CRCL / 83)^cov_crcl_cl
    vc <- exp(lvc + etalvc + etaiov_lvc) * (WT / 70)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 70)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vc_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L, so central / vc is mg/L.
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
