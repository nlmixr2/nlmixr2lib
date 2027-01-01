Liu_2026_dorzagliatin_glucose <- function() {
  description <- paste(
    "Population oral glucose minimal model (OMM) for the 75-g oral glucose tolerance",
    "test (OGTT) in adults with type 2 diabetes and obesity on dorzagliatin 75 mg BID",
    "alone (study Day 15). Bergman-type glucose kinetics with glucose effectiveness SG",
    "and a remote insulin-action state X driven by the plasma insulin time course",
    "(INS, a forcing function), and a closed-form gut appearance rate Ra(t)",
    "(zero-order input over d1 into a first-order gut compartment, rate ka). One of",
    "three separately fitted per-arm glucose OMMs in Liu 2026; the sibling",
    "Liu_2026_dorzagliatin_cpeptide model is the matching C-peptide OMM.",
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

  paper_specific_compartments <- c("insulin_action")

  paper_specific_parameters <- c("lratio_fdepot_v_glucose", "lglucose_effectiveness")
  units <- list(
    time = "min",
    dosing = "mg (oral glucose; the 75-g OGTT load is fixed inside the model)",
    concentration = "mg/dL (plasma glucose)"
  )

  compartmentData <- list(
    central = list(
      analyte = "glucose",
      units = "mg/dL",
      specimen = "plasma",
      verified = TRUE
    ),
    insulin_action = list(
      analyte = "insulin action (remote insulin effect X)",
      units = "1/min",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    T_OGTT = list(
      description = "Time since ingestion of the oral glucose load",
      units = "min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supply T_OGTT = time on every record (glucose load at time 0). It drives the",
        "closed-form gut glucose appearance Ra(t). Declared nocb() in model(): the",
        "published NONMEM code computes Ra in $PK from the record TIME, so over each",
        "sampling interval the fitted Ra is the value at the interval's end record",
        "(next observation carried backward). With the authors' 30-min grid this",
        "reproduces the published population predictions; with a dense grid it tends",
        "to the continuous Eq. 4.",
        sep = " "
      ),
      source_name = "TIME (record time, used inside $PK)"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Divides the 75-g glucose load in Ra(t) (Eq. 4; Ra is per kg body weight).",
      source_name = "WT"
    ),
    FPG = list(
      description = "Basal (fasting, pre-load) plasma glucose; the minimal-model Gb",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Sets the initial condition G(0) = Gb and the endogenous production SG * Gb.",
      source_name = "GB"
    ),
    INS = list(
      description = "Plasma insulin time course (forcing function)",
      units = "uU/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Error-free time-varying input supplied at every record. Declared nocb() in",
        "model() because NONMEM reads INS from the record that ends each integration",
        "interval. NONMEM reads a missing '.' as 0; supply measured values.",
        sep = " "
      ),
      source_name = "INS"
    ),
    INS_BL = list(
      description = "Basal (fasting) plasma insulin; the minimal-model Ib",
      units = "uU/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Reference level of the insulin-action ODE dX/dt = -P2 X + P3 (INS - INS_BL).",
      source_name = "IB"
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
    dose_range = "dorzagliatin 75 mg BID alone for 5 days (Days 11-15, after the empagliflozin and combination periods); 75-g OGTT 30 min after the Day-15 morning dose, sampled 0-240 min",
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
    # Table S1, 'Dorzagliatin alone' estimate column (third column block). NONMEM code (Supplementary
    # Appendix B): every parameter is THETA * EXP(ETA), so log-scale here.
    # Table S1 prints VG = 0.0433 (RSE 14%) in this column, but its own bootstrap
    # median is 0.76 (95% CI 0.55-0.92) and 0.0433 misses the authors' tabulated
    # Fig. S5C population predictions by 74%. The printed bootstrap median is used.
    lratio_fdepot_v_glucose <- log(0.76) ; label("Absorbed glucose fraction over glucose volume F/VG (kg/dL)") # Table S1 row 'VG' bootstrap median 0.76 (24.9%); printed estimate 0.0433 is a misprint; code THETA(1) 'FVG'
    lglucose_effectiveness <- log(0.0105) ; label("Glucose effectiveness SG (1/min)") # Table S1 row 'SG' = 0.0105 (RSE 49.4%)
    lkdecay_insulin_action <- fixed(-4.41) ; label("Insulin-action decay rate constant P2 (1/min)") # Table S1 row 'P2' = '-4.41 (FIX)'; code P2 = DEXP(THETA(3)+ETA(3))
    lkprod_insulin_action <- log(4.58e-6) ; label("Insulin-action activation rate constant P3 (1/min^2/(uU/mL))") # Table S1 row 'P3' = 4.58 (RSE 15.4%) in units of 1e-6; code P3 = THETA(4)*EXP(ETA(4))/1000000
    ld1 <- log(144) ; label("Duration of the zero-order glucose input to the gut, Tabs (min)") # Table S1 row 'Tabs' = 144 (RSE 3.5%)
    lka <- log(0.043) ; label("First-order gut glucose absorption rate constant (1/min)") # Table S1 row 'kel' = 0.043 (RSE 67.2%); code OMEGA comment 'ka'

    # IIV (variances). Table S1 IIVVG and IIVTabs are 0 (code '0 FIX'), so lfvg and
    # ld1 carry no eta. IIVP2 = 0.01 is printed with no RSE and no shrinkage while
    # its estimated neighbours carry both, and P2 itself is FIX, so it is fixed().
    etalglucose_effectiveness ~ 0.394 # Table S1 row 'IIVSG' = 0.394 (RSE 167%, shrinkage 13.5%)
    etalkdecay_insulin_action ~ fixed(0.01) # Table S1 row 'IIVP2' = 0.01 (no RSE, no shrinkage)
    etalkprod_insulin_action ~ 0.0441 # Table S1 row 'IIVP3' = 0.0441 (RSE 99.1%, shrinkage 26.4%)
    etalka ~ 0.548 # Table S1 row 'IIVkel' = 0.548 (RSE 122.6%, shrinkage 3.7%)

    # Residual error: Y = IPRED + IPRED*ERR(1) + ERR(2); Table S1 S2 (additive
    # variance) = 0, so the model is proportional only. propSd = sqrt(0.00434).
    propSd <- 0.06587868 ; label("Proportional residual SD on plasma glucose (fraction)") # Table S1 row 'S1' = 0.00434 (variance; RSE 33.6%)
  })

  model({
    # Error-free forcing inputs are read from the record that ends each integration
    # interval, as NONMEM does with $PK quantities used in $DES.
    nocb(INS, T_OGTT)

    ratio_fdepot_v_glucose <- exp(lratio_fdepot_v_glucose)
    glucose_effectiveness <- exp(lglucose_effectiveness + etalglucose_effectiveness)
    kdecay_insulin_action <- exp(lkdecay_insulin_action + etalkdecay_insulin_action)
    kprod_insulin_action <- exp(lkprod_insulin_action + etalkprod_insulin_action)
    d1 <- exp(ld1)
    ka <- exp(lka + etalka)

    # Gut glucose appearance per unit volume (Eq. 4; code $PK RA). The 75-g load is
    # the published code's DOSE1 = 75000 mg. Equivalent to a 75 g zero-order input
    # over d1 into a gut compartment emptying at rate ka, scaled by F/VG per kg.
    dose_ogtt <- 75000
    ra_peak <- dose_ogtt * ratio_fdepot_v_glucose / d1 / WT
    if (T_OGTT < d1) {
      ra <- ra_peak * (1 - exp(-ka * T_OGTT))
    } else {
      ra <- ra_peak * (1 - exp(-ka * d1)) * exp(-ka * (T_OGTT - d1))
    }

    # Glucose (concentration, mg/dL) and remote insulin action X (Eq. 2-3; code $DES).
    d/dt(central) <- glucose_effectiveness * FPG - (glucose_effectiveness + insulin_action) * central + ra
    d/dt(insulin_action) <- -kdecay_insulin_action * insulin_action + kprod_insulin_action * (INS - INS_BL)
    central(0) <- FPG
    insulin_action(0) <- 0

    # Insulin sensitivity index IS (Eq. 5; 1e-4 dL/kg/min per uU/mL) with the fixed
    # SAAM-II glucose volume VG = 1.45 dL/kg the Methods state. The code's $PK SI uses
    # FVG instead; Eq. 5 is the form that matches the IS values of Fig. 2.
    vg <- 1.45
    si <- kprod_insulin_action / kdecay_insulin_action * vg * 10000

    Cc <- central
    Cc ~ prop(propSd)
  })
}
