Meng_2022_tirabrutinib <- function() {
  description <- paste(
    "Semi-mechanistic two-compartment population PK and irreversible Bruton's",
    "tyrosine kinase (BTK) target-engagement PD model for oral tirabrutinib",
    "(GS-4059 / ONO-4059) in healthy adults and adults with rheumatoid",
    "arthritis (RA). First-order absorption with lag time, power age effect on",
    "ka (reference 41 years) and a 71.5% reduction in relative bioavailability",
    "after multiple-dose rifampin, coupled to turnover ODEs for free and total",
    "BTK in peripheral blood mononuclear cells with second-order irreversible",
    "covalent binding driven by unbound tirabrutinib and negative feedback of",
    "free BTK depletion on total BTK synthesis."
  )
  reference <- paste(
    "Meng A, Humeniuk R, Jurgensmeier JM, Hsueh CH, Matzkies F, Grant E,",
    "Truong H, Billin AN, Yu H, Feng J, Kwan E, Tarnowski T, Nelson CH.",
    "Semi-Mechanistic PK/PD Modeling and Simulation of Irreversible BTK",
    "Inhibition to Support Dose Selection of Tirabrutinib in Subjects with RA.",
    "Clin Pharmacol Ther. 2022;111(2):416-424. doi:10.1002/cpt.2439"
  )
  vignette <- "Meng_2022_tirabrutinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    AGE = list(
      description = "Subject age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed baseline age in years. Enters ka as the power function",
        "(AGE / 41)^cov_age_ka per Supplement 5 final PK NONMEM control stream",
        "($PK: KA = THETA(5) * EXP(ETA(3)) * ((AGE/41)**THETA(9))). The",
        "41-year centering value is reported in the Supplement 5 control stream",
        "and not printed in the main text. Pooled cohort range: 18-64 years."
      ),
      source_name = "AGE"
    ),
    CONMED_RIFAMPICIN = list(
      description = "Multiple-dose concomitant rifampin (strong CYP3A4/P-gp inducer) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (tirabrutinib alone or with single-dose rifampin)",
      notes = paste(
        "Per-dose-record (time-varying) indicator: 1 = tirabrutinib dosed",
        "after 7 days of multiple-dose rifampin 600 mg once daily (Day 17 of",
        "Study 1), 0 = tirabrutinib alone (Day 1) or coadministered with a",
        "single 600 mg dose of rifampin (Day 8, which had no retained effect",
        "in the final model). Reduces relative bioavailability F1 from 1 to",
        "0.285 (a 71.5% decrease) per Supplement 5 $PK (IF(RIF.EQ.1) F1 =",
        "THETA(8)) and Table 3."
      ),
      source_name = "RIF"
    ),
    DIS_RA = list(
      description = "Rheumatoid arthritis disease-state indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy adult volunteer)",
      notes = paste(
        "Time-fixed per subject: 1 = adult patient with rheumatoid arthritis",
        "(Study 2 Part B; NONMEM PAT = 2), 0 = healthy adult volunteer",
        "(Study 1 and Study 2 Part A; NONMEM PAT = 1). Selects baseline free",
        "BTK (16.1 ng/mL in RA vs 58.4 ng/mL in healthy volunteers) and",
        "stratifies the proportional residual error on free BTK per Supplement",
        "5 final PK/PD NONMEM control stream ($PK and $ERROR) and Table 3."
      ),
      source_name = "PAT"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested on CL/F, Vc/F, and ka in stepwise covariate search (Methods) and not retained."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Tested on CL/F, Vc/F, and ka in stepwise covariate search (Methods) and not retained."
    ),
    RACE_BLACK = list(
      description = "Black or African American race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Race was tested on CL/F, Vc/F, and ka in stepwise covariate search (Methods) and not retained."
    ),
    RACE_WHITE = list(
      description = "White race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Race was tested on CL/F, Vc/F, and ka in stepwise covariate search (Methods) and not retained."
    ),
    RACE_HISPANIC = list(
      description = "Hispanic or Latino ethnicity indicator",
      units = "(binary)",
      type = "binary",
      notes = "Ethnicity was tested on CL/F, Vc/F, and ka in stepwise covariate search (Methods) and not retained."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Tested on CL/F, Vc/F, and ka in stepwise covariate search (Methods) and not retained."
    ),
    ALT = list(
      description = "Baseline alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Tested on CL/F, Vc/F, and ka in stepwise covariate search (Methods) and not retained."
    ),
    AST = list(
      description = "Baseline aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Tested on CL/F, Vc/F, and ka in stepwise covariate search (Methods) and not retained."
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = "Tested on CL/F, Vc/F, and ka in stepwise covariate search (Methods) and not retained."
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "tirabrutinib",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "tirabrutinib",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "tirabrutinib",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    target = list(
      analyte = "Bruton's tyrosine kinase (free, unoccupied)",
      units = "ng/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    target_total = list(
      analyte = "Bruton's tyrosine kinase (total: free plus bound)",
      units = "ng/mL",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 55L,
    n_studies = 2L,
    n_observations = paste(
      "1103 plasma tirabrutinib PK observations (232 BLOQ excluded; LLOQ",
      "1.0 ng/mL) and 1771 PBMC free/total BTK PD observations (138 excluded;",
      "LLOQ 12 ng/mL, LOD 6.8 ng/mL) across 55 subjects (47 active, 8 placebo)"
    ),
    age_range = "18-64 years (Study 1 HV median 33 [18-41]; Study 2 Part A HV medians 36-43 [22-45]; Study 2 Part B RA medians 54-58 [35-64])",
    bmi_range = "20.3-58.9 kg/m^2 (Study 1 HV 20.3-29.4; Study 2 Part A HV 21.7-29.8; Study 2 Part B RA active 23.0-41.8, placebo 23.9-58.9)",
    bsa_range = "1.54-2.37 m^2",
    sex_female_pct = 54.5,
    race_ethnicity = c(
      White = 80.0,
      Black = 18.2,
      `Native Hawaiian or Other Pacific Islander` = 1.8
    ),
    ethnicity = c(`Hispanic or Latino` = 50.9, `Not Hispanic or Latino` = 49.1),
    disease_state = paste(
      "Pooled phase I cohort: 34 healthy adult volunteers (Study 1, n = 15;",
      "Study 2 Part A, n = 19 evaluable) and 21 adult subjects with",
      "rheumatoid arthritis on stable methotrexate (Study 2 Part B,",
      "NCT02626026, n = 16 tirabrutinib + 5 placebo; active disease not",
      "required)"
    ),
    dose_range = paste(
      "Study 1: tirabrutinib 100 mg oral single dose on Days 1, 8 (with",
      "rifampin 600 mg single dose), and 17 (after rifampin 600 mg q.d. on",
      "Days 10-16). Study 2 Part A: 20 mg q.d. or 10 mg b.i.d. (or placebo)",
      "for 1 week. Study 2 Part B: 20 mg q.d. (or placebo) for 4 weeks."
    ),
    renal_function = "Cockcroft-Gault CrCl 72.3-215.6 mL/min (>= 90 mL/min required in HV; >= 60 mL/min in RA)",
    regions = "United States (Study 1 conducted at PPD Development, LP, Austin, TX; Study 2 NCT02626026)",
    notes = paste(
      "Baseline demographics summarized from Meng 2022 Table 1, Table 2, and",
      "Supplements 1-2. Note two typographical errors in Table 2 of the",
      "published article: Cohort 2 of Study 2 Part A is misheaded '20 mg q.d.'",
      "(Table 1 and Supplement 2 confirm 10 mg b.i.d.) and the BSA footnote",
      "reads 'bovine serum albumin' instead of body surface area."
    )
  )

  ini({
    # PK structural parameters -- Meng 2022 Table 3 and Supplement 5 final PK control stream
    lcl <- log(62.6); label("Apparent oral clearance CL/F (L/h)") # Table 3 PK theta1 = 62.6 L/h (RSE 4%)
    lvc <- log(357); label("Apparent central volume of distribution Vc/F (L)") # Table 3 PK theta2 = 357 L (RSE 7%)
    lq <- log(13.4); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 3 PK theta3 = 13.4 L/h (RSE 24%)
    lvp <- log(123); label("Apparent peripheral volume of distribution Vp/F (L)") # Table 3 PK theta4 = 123 L (RSE 13%)
    lka <- log(0.800); label("First-order absorption rate constant at AGE 41 years (1/h)") # Table 3 PK theta5 = 0.800 1/h (RSE 14%); centering 41 y from Supplement 5 $PK
    ltlag <- log(0.465); label("Absorption lag time ALAG1 (h)") # Table 3 PK theta6 = 0.465 h (RSE 1%)
    lfdepot <- fixed(log(1)); label("Reference relative oral bioavailability without multiple-dose rifampin (fraction)") # Supplement 5 $PK: F1 = 1

    # PK covariate effects -- Table 3 and Supplement 5 final PK control stream
    cov_conmed_rifampicin_fdepot <- 0.285; label("Relative oral bioavailability F1 after multiple-dose rifampin (fraction)") # Table 3 PK theta8 = 0.285 (RSE 7%); Supplement 5 $PK: IF(RIF.EQ.1) F1 = THETA(8)
    cov_age_ka <- -1.74; label("Power exponent of AGE/41 on absorption rate constant ka (unitless)") # Table 3 PK theta9 = -1.74 (RSE 26%); Supplement 5 $PK: (AGE/41)**THETA(9)

    # PK IIV -- Table 3 (CV% converted via omega^2 = log(1 + CV^2) for log-normal etas)
    # and Supplement 5 $OMEGA BLOCK(2) for CL/Vc plus independent omega for ka.
    #   CL/F: 27.5% -> log(1 + 0.275^2) = 0.072898
    #   Vc/F: 53.7% -> log(1 + 0.537^2) = 0.253377
    #   Cov(CL/F, Vc/F) = 0.111 (r = 0.817)
    #   ka:   93.4% -> log(1 + 0.934^2) = 0.627197
    etalcl + etalvc ~ c(0.072898, 0.111, 0.253377) # Table 3 PK omega2 CL 27.5% (RSE 7%), CovCLVc 0.111 (RSE 23%), omega2 VC 53.7% (RSE 10%)
    etalka ~ 0.627197 # Table 3 PK omega2 ka 93.4% (RSE 13%)

    # PK residual error -- Table 3 prints sqrt(theta7) = 60.0% (RSE 4%), while
    # Supplement 5 $ERROR defines W = SQRT(THETA(7)**2 * IPRED**2 + 1e-6) with
    # $SIGMA 1 FIX (initial THETA(7) = 0.36). Inverting sqrt(theta7) = 0.600
    # recovers the NONMEM proportional SD theta7 = 0.600^2 = 0.360; see vignette.
    propSd <- 0.360; label("Proportional residual SD for plasma tirabrutinib (fraction)") # Table 3 PK sqrt(theta7) = 60.0% -> theta7 = 0.360 per Supplement 5 $ERROR

    # PD structural parameters -- Meng 2022 Table 3 and Supplement 5 final PK/PD control stream
    lrbase_target_hv <- log(58.4); label("Baseline free BTK in healthy subjects (ng/mL)") # Table 3 PD theta1 = 58.4 ng/mL (RSE 6%)
    lrbase_target_patient <- log(16.1); label("Baseline free BTK in subjects with RA (ng/mL)") # Table 3 PD theta7 = 16.1 ng/mL (RSE 6%); Supplement 5 $PK: IF(PAT.EQ.2)
    rbase_target_total <- 65.8; label("Baseline total BTK (ng/mL)") # Table 3 PD theta4 = 65.8 ng/mL (RSE 3%); linear proportional IIV in Supplement 5 $PK
    lkdeg <- fixed(log(0.0289)); label("First-order BTK protein degradation rate constant kdeg, from Evans 2013 (1/h)") # Table 3 PD theta2 = FIX to 0.0289 1/h (ref 31); Supplement 5 $THETA (0.0289 FIX)
    lkirrev <- fixed(log(0.0864)); label("Second-order irreversible BTK binding rate constant kinact/Ki, from Liclican 2020 (L/nmol/h)") # Table 3 PD theta3 = FIX to 2.4e4 M^-1 s^-1 (ref 18) = 0.0864 L/nmol/h; Supplement 5 $THETA (0.0864 FIX)
    fu <- fixed(0.08); label("Fraction unbound of tirabrutinib in human plasma (fraction)") # Supplement 5 $DES: *0.08 (hardcoded fu in DADT(4))
    ksyn <- -0.0301; label("Negative feedback exponent on total BTK synthesis from free BTK depletion (unitless)") # Table 3 PD theta5 = -0.0301 (RSE 59%; table misprints h^-1, dimensionless exponent in Eq. 2 and Supplement 5 $DES)

    # PD IIV -- Table 3 and Supplement 5 $OMEGA BLOCK(2).
    # In Supplement 5 $PK, fBTK uses exponential IIV (THETA * EXP(ETA(1))),
    # whereas btBTK uses linear proportional IIV (THETA * (1 + ETA(2))).
    #   fBTK: 49.2% -> log(1 + 0.492^2) = 0.216770
    #   tBTK: 22.1% -> 0.221^2          = 0.048841
    #   Cov(fBTK, tBTK) = 0.0203 (r = 0.197)
    etalrbase_target + etarbase_target_total ~ c(0.216770, 0.0203, 0.048841) # Table 3 PD omega2 fBTK 49.2% (RSE 9%), Cov 0.0203 (RSE 72.4%), omega2 tBTK 22.1% (RSE 9%)

    # PD residual errors -- Table 3 prints sqrt(theta6) = 86.3%, sqrt(theta8) = 53.4%,
    # sqrt(theta9) = 74.1%, while Supplement 5 $ERROR defines W = SQRT(THETA**2 *
    # IPRED**2 + 1e-5) with $SIGMA 1 FIX. Inverting sqrt(theta) recovers the
    # NONMEM proportional SDs (0.7448, 0.2852, 0.5491), verified against Fig. 1 VPC.
    propSd_Ctarget_hv <- 0.744769; label("Proportional residual SD for free BTK in healthy subjects (fraction)") # Table 3 PD sqrt(theta6) = 86.3% -> theta6 = 0.863^2 = 0.744769 per Supplement 5 $ERROR
    propSd_Ctarget_patient <- 0.549081; label("Proportional residual SD for free BTK in subjects with RA (fraction)") # Table 3 PD sqrt(theta9) = 74.1% -> theta9 = 0.741^2 = 0.549081 per Supplement 5 $ERROR
    propSd_Ctarget_total <- 0.285156; label("Proportional residual SD for total BTK (fraction)") # Table 3 PD sqrt(theta8) = 53.4% -> theta8 = 0.534^2 = 0.285156 per Supplement 5 $ERROR
  })

  model({
    # 1. Individual PK parameters (Supplement 5 final PK $PK block)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ka <- exp(lka + etalka) * (AGE / 41)^cov_age_ka
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot) * cov_conmed_rifampicin_fdepot^CONMED_RIFAMPICIN

    # 2. PK micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Individual PD parameters (Supplement 5 final PK/PD $PK block)
    rbase_target <- (exp(lrbase_target_hv) * (1 - DIS_RA) + exp(lrbase_target_patient) * DIS_RA) *
      exp(etalrbase_target)
    tbtk0 <- rbase_target_total * (1 + etarbase_target_total)
    kdeg <- exp(lkdeg)
    kirrev <- exp(lkirrev)

    # 4. Plasma tirabrutinib concentration (ng/mL): dose in mg, vc in L ->
    #    central / vc is mg/L = ug/mL; x 1000 gives ng/mL (Supplement 5 S2 = V2/1000).
    Cc <- 1000 * central / vc

    # 5. ODE system (Supplement 5 final PK/PD $DES block; Eqs. 1 and 2).
    #    In DADT(4), Cc (ng/mL) * fu (0.08) * 2.037 converts total plasma
    #    concentration to unbound molar concentration in nmol/L (2.037 = 1000 / 490.92,
    #    matching the Supplement 5 $DES factor); multiplying by kirrev (L/nmol/h)
    #    gives the first-order irreversible inactivation rate in 1/h.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(target) <- rbase_target * kdeg - kirrev * target * Cc * fu * 2.037 - kdeg * target
    d/dt(target_total) <- tbtk0 * kdeg * (target / rbase_target)^ksyn - kdeg * target_total

    # Initial conditions and oral dosing modifiers (Supplement 5 $PK)
    target(0) <- rbase_target
    target_total(0) <- tbtk0
    alag(depot) <- tlag
    f(depot) <- fdepot

    # 6. Observations and derived BTK occupancy outputs
    Ctarget <- target
    Ctarget_total <- target_total
    # Unadjusted BTK occupancy (%) used in Meng 2022 Figure 2 simulations
    btk_occupancy <- 100 * (1 - target / target_total)
    # Baseline-normalized BTK occupancy (%) defined in Supplement 4 assay methods
    btk_occupancy_norm <- 100 * (1 - (target / target_total) / (rbase_target / tbtk0))

    propSd_Ctarget <- propSd_Ctarget_hv * (1 - DIS_RA) + propSd_Ctarget_patient * DIS_RA
    Cc ~ prop(propSd)
    Ctarget ~ prop(propSd_Ctarget)
    Ctarget_total ~ prop(propSd_Ctarget_total)
  })
}
