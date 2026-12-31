Liu_2026_dorzagliatinEmpagliflozin_cpeptide <- function() {
  description <- paste(
    "Population oral C-peptide minimal model (OMM) for the 75-g oral glucose tolerance",
    "test (OGTT) in adults with type 2 diabetes and obesity on empagliflozin 25 mg QD",
    "plus dorzagliatin 75 mg BID (study Day 10). Two-compartment C-peptide kinetics with per-subject Van",
    "Cauter micro rate constants supplied as data, secretion from a delayed",
    "static (second-phase) provision driven by glucose above basal (beta, alpha) plus",
    "a dynamic (first-phase) term proportional to the positive rate of glucose rise",
    "(kdyn). Plasma glucose and its rate of change are forcing functions. One of",
    "three separately fitted per-arm C-peptide OMMs in Liu 2026; the sibling",
    "Liu_2026_dorzagliatinEmpagliflozin_glucose model is the matching glucose OMM.",
    sep = " "
  )
  reference <- paste(
    "Liu Y, et al. (2026). A pharmacokinetic and pharmacodynamic drug-drug interaction",
    "study of dorzagliatin and empagliflozin in patients with type 2 diabetes and",
    "obesity: an open-label phase I trial. Nat Commun.",
    "doi:10.1038/s41467-026-71798-x. PMID 42014686; PMCID PMC13287472.",
    sep = " "
  )
  vignette <- "Liu_2026_dorzagliatin_empagliflozin"

  paper_specific_compartments <- c("provision")

  paper_specific_parameters <- c("lresponsivity_dynamic_glucose", "lresponsivity_static_glucose")
  units <- list(
    time = "min",
    dosing = "n/a (no exogenous C-peptide; the OGTT acts through the glucose forcing functions)",
    concentration = "pmol/L (plasma C-peptide)"
  )

  compartmentData <- list(
    central = list(
      analyte = "C-peptide",
      units = "pmol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "C-peptide",
      units = "pmol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    provision = list(
      analyte = "C-peptide",
      units = "pmol/L/min",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    GLU = list(
      description = "Plasma glucose time course (forcing function)",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Error-free time-varying input supplied at every record (the code's GLU / LGLU).",
        "Declared nocb() in model(): the published code evaluates LGLU in $PK, where it",
        "equals GLU at every record time, and NONMEM uses the value of the record that",
        "ends each integration interval.",
        sep = " "
      ),
      source_name = "GLU"
    ),
    GLU_RATE = list(
      description = "Rate of change of plasma glucose dG/dt (forcing function)",
      units = "mg/dL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The code's DERG / LDER, supplied as data. In the authors' dataset it is 0 at",
        "time 0, the central difference at interior samples and the backward difference",
        "at 240 min. Only its positive part drives secretion, and only while GLU exceeds",
        "FPG (code LLDER and CONS). Declared nocb() like GLU.",
        sep = " "
      ),
      source_name = "DERG"
    ),
    FPG = list(
      description = "Basal (fasting, pre-load) plasma glucose; the C-peptide secretion threshold",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The code's threshold GLUH = GSS; in the authors' dataset GSS equals the fasting",
        "glucose GB on every record, so a single column serves both.",
        sep = " "
      ),
      source_name = "GSS (= GB)"
    ),
    CPEPTIDE_BL = list(
      description = "Basal (fasting) plasma C-peptide concentration",
      units = "pmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Initial condition CP1(0) = CPEPTIDE_BL, steady-state peripheral",
        "CP2(0) = CPEPTIDE_BL * CPEPTIDE_K21 / CPEPTIDE_K12 and basal secretion",
        "SRb = CPEPTIDE_K01 * CPEPTIDE_BL (Eq. 12; the dataset's SRB column).",
        sep = " "
      ),
      source_name = "CPB"
    ),
    CPEPTIDE_K01 = list(
      description = "Per-subject C-peptide elimination rate constant from the central compartment",
      units = "1/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Van Cauter C-peptide kinetics, supplied as data (paper Ke_cp). Fixed, not estimated.",
      source_name = "K01"
    ),
    CPEPTIDE_K12 = list(
      description = "Per-subject C-peptide transfer rate constant from peripheral to central (Cobelli notation)",
      units = "1/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cobelli notation k_ij = from j to i, so K12 is peripheral -> central. This is",
        "the dataset column K12; the paper's Eq. 6-7 use the opposite labels (their K21).",
        sep = " "
      ),
      source_name = "K12"
    ),
    CPEPTIDE_K21 = list(
      description = "Per-subject C-peptide transfer rate constant from central to peripheral (Cobelli notation)",
      units = "1/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Dataset column K21 (central -> peripheral); the paper's Eq. 6-7 call it K12.",
      source_name = "K21"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    age_range = "33-66 years (Table 1 source data; mean 55.56, SD 9.27, N = 16 enrolled)",
    weight_range = "57.3-112.3 kg (Source Data model dataset)",
    sex_female_pct = 62.5,
    race_ethnicity = "White 68.8%, Black/African American 31.3%; Hispanic or Latino 75.0% (N = 16)",
    disease_state = "type 2 diabetes mellitus with obesity (mean BMI 31.09 kg/m^2, HbA1c 8.33%, fasting glucose 160.4 mg/dL)",
    dose_range = "empagliflozin 25 mg QD plus dorzagliatin 75 mg BID for 5 days (Days 6-10, after the empagliflozin run); 75-g OGTT 30 min after the Day-10 morning dose, sampled 0-240 min",
    regions = "United States (two sites in New Jersey)",
    notes = paste(
      "Phase I open-label single-sequence DDI trial NCT03790787: empagliflozin 25 mg QD",
      "(Days 1-5), then empagliflozin plus dorzagliatin 75 mg BID (Days 6-10), then",
      "dorzagliatin 75 mg BID alone (Days 11-15). 16 enrolled, 15 completed and",
      "contribute the OGTT data. Demographics are for the 16 enrolled (Table 1).",
      sep = " "
    )
  )

  ini({
    # Table S2, 'Empagliflozin+ Dorzagliatin' estimate column (second column block). NONMEM code (Supplementary
    # Appendix B.6): KD, BETA and ALPH are THETA * EXP(ETA), so log-scale here.
    lresponsivity_dynamic_glucose <- log(11) ; label("Dynamic (first-phase) secretion index Kd_GSIS (pmol/L/(mg/dL))") # Table S2 row 'KD_0' = 11 (RSE 31.3%)
    lresponsivity_static_glucose <- log(1.14) ; label("Static (second-phase) secretion index beta (pmol/L/min/(mg/dL))") # Table S2 row 'BETA' = 1.14 (RSE 19.5%)
    lkout_provision <- log(0.0238) ; label("Rate constant of the secretion provision delay Kt_cp (1/min)") # Table S2 row 'ALPHA' = 0.0238 (RSE 11.1%)

    # IIV (variances).
    etalresponsivity_dynamic_glucose ~ 1.02 # Table S2 row 'IIKD_0' = 1.02 (RSE 56.5%, shrinkage 22.2%)
    etalresponsivity_static_glucose ~ 0.557 # Table S2 row 'IIVBETA' = 0.557 (RSE 37%, shrinkage 0.1%)
    etalkout_provision ~ 0.136 # Table S2 row 'IIVALPHA' = 0.136 (RSE 45.1%, shrinkage 20.7%)

    # Residual error: Y = IPRED + IPRED*ERR(1) + ERR(2). S2 = 0.1 is printed with no
    # RSE in every arm while S1 carries one, so the additive variance is fixed.
    propSd <- 0.1067708 ; label("Proportional residual SD on plasma C-peptide (fraction)") # Table S2 row 'S1' = 0.0114 (variance; RSE 16%); sqrt(0.0114)
    addSd <- fixed(0.3162278) ; label("Additive residual SD on plasma C-peptide (pmol/L)") # Table S2 row 'S2' = 0.1 (variance, no RSE); sqrt(0.1)
  })

  model({
    # Error-free forcing inputs are read from the record that ends each integration
    # interval, as NONMEM does with $PK quantities used in $DES.
    nocb(GLU, GLU_RATE)

    responsivity_dynamic_glucose <- exp(lresponsivity_dynamic_glucose + etalresponsivity_dynamic_glucose)
    responsivity_static_glucose <- exp(lresponsivity_static_glucose + etalresponsivity_static_glucose)
    kout_provision <- exp(lkout_provision + etalkout_provision)

    # Per-subject C-peptide kinetics (Cobelli notation: k12 peripheral -> central,
    # k21 central -> peripheral) and basal secretion SRb = k01 * CPb (Eq. 12).
    k01 <- CPEPTIDE_K01
    k12 <- CPEPTIDE_K12
    k21 <- CPEPTIDE_K21
    srb <- k01 * CPEPTIDE_BL

    # Static secretion target (code Q3EF): basal secretion plus beta times the glucose
    # excess over basal, floored at 0. Dynamic secretion (code LLDER): the positive
    # rate of glucose rise, only while glucose is above basal (code CONS).
    provision_ss <- max(responsivity_static_glucose * (GLU - FPG) + srb, 0)
    glu_rise <- max(GLU_RATE, 0) * (GLU > FPG)

    # Eq. 6-9 in the published code's absolute form (code $DES). The printed code
    # carries -(K01+K12)*A(4) + K21*A(2) in the central equation, which does not
    # conserve mass with its own peripheral equation DADT(2) = K21*A(4) - K12*A(2) and
    # misses the authors' tabulated predictions; the mass-conserving form below is the
    # one Eq. 6-7 print and the one that reproduces them.
    d/dt(central) <- -(k01 + k21) * central + k12 * peripheral1 + provision + responsivity_dynamic_glucose * glu_rise
    d/dt(peripheral1) <- k21 * central - k12 * peripheral1
    d/dt(provision) <- -kout_provision * (provision - provision_ss)
    central(0) <- CPEPTIDE_BL
    peripheral1(0) <- CPEPTIDE_BL * k21 / k12
    provision(0) <- srb

    # Beta-cell function indices (code $PK; Eq. 13-14), 1e-9 1/min.
    phi_d <- responsivity_dynamic_glucose * 18.016
    phi_s <- responsivity_static_glucose * 18.016
    phi_b <- srb / FPG * 18.016

    Cc <- central
    Cc ~ add(addSd) + prop(propSd)
  })
}
