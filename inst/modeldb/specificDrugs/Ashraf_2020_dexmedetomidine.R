Ashraf_2020_dexmedetomidine <- function() {
  description <- paste(
    "Semi-mechanistic sequential population PK-PD model for intravenous and",
    "subcutaneous dexmedetomidine in 10 healthy men (8 in the IV phase), each",
    "given a single 1 ug/kg 10-min infusion (Ashraf 2020). Dexmedetomidine",
    "disposition is two-compartment; subcutaneous absorption is biphasic",
    "through a depot and a subcutaneous-fat reservoir with fast and slow",
    "first-order inputs and a fractional-bioavailability model. The",
    "pharmacodynamic layers are driven sequentially by norepinephrine (NE): an",
    "indirect-response NE model (release + plasma compartments) whose synthesis",
    "is inhibited by central dexmedetomidine, biphasic systolic and diastolic",
    "blood-pressure models combining an NE-mediated hypotensive and a",
    "dexmedetomidine-mediated hypertensive effect-compartment arm, and a heart-",
    "rate model combining an NE effect arm with a central-nervous-system (CNS)",
    "baroreflex turnover arm driven by predicted systolic pressure. Encoded",
    "verbatim from the printed Electronic Supplementary Material equations; see",
    "the vignette for the printed-vs-stated bioavailability discrepancy."
  )
  reference <- paste(
    "Ashraf MW, Uusalo P, Scheinin M, Saari TI. Population Modelling of",
    "Dexmedetomidine Pharmacokinetics and Haemodynamic Effects After",
    "Intravenous and Subcutaneous Administration.",
    "Clin Pharmacokinet. 2020;59(11):1467-1482.",
    "doi:10.1007/s40262-020-00900-3. PMID 32462542. PMCID PMC7658092.",
    "Structural equations from the Electronic Supplementary Material",
    "(sections 2.1-2.5, pp. 4-12); parameter values from Tables 2 and 3."
  )
  vignette <- "Ashraf_2020_dexmedetomidine"
  paper_specific_parameters <- c(
    "lk_depot_fat",
    "lf_available_fat",
    "lec50neRel",
    "lkoutr",
    "lkoutp",
    "fspill",
    "lke0hpnSap",
    "lec50neSap",
    "lhillHpnSap",
    "leminSap",
    "le0sap",
    "lke0htnSap",
    "lec50dexSap",
    "lhillHtnSap",
    "lke0hpnDap",
    "lec50neDap",
    "lhillHpnDap",
    "leminDap",
    "le0dap",
    "lke0htnDap",
    "lec50dexDap",
    "lhillHtnDap",
    "lke0hrNe",
    "lec50neHr",
    "lhillNeHr",
    "leminHr",
    "lkoutcns",
    "lke0cns",
    "lhillNr",
    "ec50sapCns",
    "cbaseCns",
    "ec50cns"
  )

  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ng/mL (dexmedetomidine); NE in nM; blood pressure in mmHg; heart rate in beats/min"
  )

  # Mechanistic states that do not map onto a canonical compartment name.
  # Documented here so checkModelConventions() does not flag them.
  paper_specific_compartments <- c(
    "fat",
    "release",
    "neplasma",
    "esapNe",
    "esapDex",
    "edapNe",
    "edapDex",
    "ehrNe",
    "cns",
    "ecns"
  )

  dosing <- c("central", "depot")

  compartmentData <- list(
    depot = list(
      analyte = "dexmedetomidine",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    fat = list(
      analyte = "dexmedetomidine",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    central = list(
      analyte = "dexmedetomidine",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "dexmedetomidine",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    release = list(
      analyte = "norepinephrine",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    neplasma = list(
      analyte = "norepinephrine",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    esapNe = list(
      analyte = "norepinephrine",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    esapDex = list(
      analyte = "dexmedetomidine",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    edapNe = list(
      analyte = "norepinephrine",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    edapDex = list(
      analyte = "dexmedetomidine",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    ehrNe = list(
      analyte = "norepinephrine",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    cns = list(
      analyte = "central baroreflex neural activity",
      units = "arbitrary",
      specimen = "not applicable",
      verified = TRUE
    ),
    ecns = list(
      analyte = "central baroreflex neural activity",
      units = "arbitrary",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10,
    notes = paste(
      "10 healthy men (8 completed the intravenous phase); two-period",
      "randomised crossover with a 3-week washout. Single 1 ug/kg",
      "dexmedetomidine as a 10-min intravenous or subcutaneous infusion."
    ),
    age_range = "19-27 years (median 22)",
    weight_range = "71-90 kg (median 80)",
    sex_female_pct = 0,
    disease_state = "healthy volunteers",
    dose_range = "1 ug/kg (single 10-min infusion), IV or SC",
    regions = "Finland"
  )

  ini({
    # --- Dexmedetomidine disposition (Table 2) ---
    lcl <- log(31.1); label("Elimination clearance Cl1 (L/h)") # Table 2
    lvc <- log(15.0); label("Central volume V1 (L)") # Table 2
    lq <- log(82.4); label("Intercompartmental clearance Cl2 (L/h)") # Table 2
    lvp <- log(58.6); label("Peripheral volume V2 (L)") # Table 2

    # --- Subcutaneous absorption (Table 2); printed ESM p.5 ODEs ---
    lka_fast <- log(0.983); label("Fast SC absorption rate ka,FAST (1/h)") # Table 2
    lka_slow <- log(0.151); label("Slow SC absorption rate ka,SLOW (1/h)") # Table 2
    lk_depot_fat <- log(3.36); label("SC-fat partition rate kFAT (1/h)") # Table 2
    lfdepot <- log(0.788); label("Bioavailable depot fraction FDEPOT (fraction)") # Table 2
    lf_available_fat <- log(0.552); label("Fraction entering the fat layer FFAT (fraction)") # Table 2

    # --- Norepinephrine indirect-response model (Table 2) ---
    lec50neRel <- log(0.334); label("DEX conc for 50% NE-release inhibition (ng/mL)") # Table 2 EC50,NE; table unit 'nM' is a misprint, see vignette
    lrbase_norepinephrine <- log(0.814); label("Baseline plasma NE CE0 (nM)") # Table 2
    lkoutr <- log(9.03); label("NE loss from release compartment kOUT,R (1/h)") # Table 2
    lkoutp <- log(11.4); label("NE loss from plasma kOUT,P (1/h)") # Table 2
    fspill <- fixed(0.15); label("NE spill-over fraction to plasma fSPILL (fraction)") # Table 2, fixed

    # --- Systolic blood pressure model (Table 3, SAP) ---
    lke0hpnSap <- log(22.1); label("SAP biophase rate, NE hypotensive arm ke0,HPN (1/h)") # Table 3
    lec50neSap <- log(4.56); label("SAP biophase NE for 50% effect EC50,NE (nM)") # Table 3
    lhillHpnSap <- log(6.01); label("SAP Hill, hypotension gamma,HPN (unitless)") # Table 3
    leminSap <- log(49.6); label("SAP at 100% NE inhibition EMIN,SAP (mmHg)") # Table 3
    le0sap <- log(136); label("Baseline SAP E0,SAP (mmHg)") # Table 3
    lke0htnSap <- fixed(log(22.1)); label("SAP biophase rate, DEX hypertensive arm ke0,HTN (1/h)") # Table 3, fixed
    lec50dexSap <- log(2.37); label("SAP biophase DEX for 50% hypertensive effect EC50,DEX (ng/mL)") # Table 3
    lhillHtnSap <- log(1.52); label("SAP Hill, hypertension gamma,HTN (unitless)") # Table 3

    # --- Diastolic blood pressure model (Table 3, DAP) ---
    lke0hpnDap <- log(24.3); label("DAP biophase rate, NE hypotensive arm ke0,HPN (1/h)") # Table 3
    lec50neDap <- log(4.32); label("DAP biophase NE for 50% effect EC50,NE (nM)") # Table 3
    lhillHpnDap <- log(4.99); label("DAP Hill, hypotension gamma,HPN (unitless)") # Table 3
    leminDap <- log(30.2); label("DAP at 100% NE inhibition EMIN,DAP (mmHg)") # Table 3
    le0dap <- log(83.5); label("Baseline DAP E0,DAP (mmHg)") # Table 3
    lke0htnDap <- fixed(log(30)); label("DAP biophase rate, DEX hypertensive arm ke0,HTN (1/h)") # Table 3, fixed
    lec50dexDap <- log(0.761); label("DAP biophase DEX for 50% hypertensive effect EC50,DEX (ng/mL)") # Table 3
    lhillHtnDap <- log(1.99); label("DAP Hill, hypertension gamma,HTN (unitless)") # Table 3

    # --- Heart rate model (Table 3, HR) ---
    lke0hrNe <- log(6.15); label("HR biophase rate, NE arm ke0,HR_NE (1/h)") # Table 3
    lrbase_hr <- log(62.0); label("Baseline HR E0,HR (1/min)") # Table 3, beats/min
    lec50neHr <- log(3.12); label("HR biophase NE for 50% effect EC50,NE (nM)") # Table 3
    lhillNeHr <- log(2.85); label("HR Hill, NE effect gamma,NE (unitless)") # Table 3
    leminHr <- log(24.28); label("HR at 100% NE inhibition EMIN,HR (1/min)") # Table 3, beats/min
    lkoutcns <- log(0.428); label("CNS reflex dissociation kOUT,NR (1/h)") # Table 3
    lke0cns <- log(0.438); label("CNS reflex biophase rate ke0,NR (1/h)") # Table 3
    lhillNr <- log(12.4); label("HR Hill, CNS reflex gamma,NR (unitless)") # Table 3
    ec50sapCns <- fixed(1e-4); label("SAP for 50% CNS output inhibition EC50,SAP (mmHg)") # Table 3, fixed
    cbaseCns <- fixed(1e-4); label("Baseline CNS reflex level at t=0 E0,NR (unitless)") # Table 3, fixed
    ec50cns <- fixed(1e-4); label("CNS reflex level for 50% HR effect EC50,NR (unitless)") # Table 3, fixed

    # --- Between-subject variability (Tables 2-3; reported values are SDs, so
    #     the ini() variance is SD^2) ---
    etalcl ~ 0.015376 # Table 2 'eta,CL1' SD 0.124
    etalvc ~ 0.207936 # Table 2 'eta,V1' SD 0.456
    etalfdepot ~ 0.017161 # Table 2 'eta,FDEPOT' SD 0.131
    etalf_available_fat ~ 0.113569 # Table 2 'eta,FFAT' SD 0.337
    etalrbase_norepinephrine ~ 0.198916 # Table 2 'eta,CE0' SD 0.446
    etalkoutr ~ 0.056169 # Table 2 'eta,kOUT,R' SD 0.237
    etalec50neSap ~ 0.198025 # Table 3 SAP 'eta,EC50,NE' SD 0.445
    etale0sap ~ 0.010816 # Table 3 SAP 'eta,E0,SAP' SD 0.104
    etalec50dexSap ~ 0.592900 # Table 3 SAP 'eta,EC50,DEX' SD 0.770
    etalec50neDap ~ 0.145924 # Table 3 DAP 'eta,EC50,NE' SD 0.382
    etalec50dexDap ~ 0.292681 # Table 3 DAP 'eta,EC50,DEX' SD 0.541
    etalec50neHr ~ 0.247009 # Table 3 HR 'eta,EC50,NE' SD 0.497 (ESM: BSV on C50,NE only)

    # --- Residual error (SC phase; IV-phase SDs noted in the vignette) ---
    propSd <- 0.189; label("Proportional RE, dexmedetomidine (fraction)") # Table 2, SC; IV 0.129
    addSd_NEp <- 0.125; label("Additive RE, norepinephrine (nM)") # Table 2, SC; IV 0.097
    addSd_SAP <- 10.8; label("Additive RE, systolic pressure (mmHg)") # Table 3, SC; IV 9.53
    addSd_DAP <- 8.73; label("Additive RE, diastolic pressure (mmHg)") # Table 3, SC; IV 6.30
    addSd_HR <- 5.51; label("Additive RE, heart rate (1/min)") # Table 3, SC; IV 5.46
  })

  model({
    # --- Individual disposition parameters ---
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    kafast <- exp(lka_fast)
    kaslow <- exp(lka_slow)
    k_depot_fat <- exp(lk_depot_fat)
    fdepot <- exp(lfdepot + etalfdepot)
    f_available_fat <- exp(lf_available_fat + etalf_available_fat)

    k10 <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Dexmedetomidine central concentration (ng/mL = ug/L)
    C1 <- central / vc

    # --- Norepinephrine indirect-response parameters ---
    ec50neRel <- exp(lec50neRel)
    rbase_norepinephrine <- exp(lrbase_norepinephrine + etalrbase_norepinephrine)
    koutr <- exp(lkoutr + etalkoutr)
    koutp <- exp(lkoutp)
    # Release-compartment baseline from plasma baseline: C_NE,P = C_NE,R * fspill
    rbaseR <- rbase_norepinephrine / fspill
    kinr0 <- rbaseR * koutr # de novo NE release rate at t=0
    kinp <- koutr * fspill # NE spill-over rate into plasma
    # DEX-inhibited NE synthesis (hyperbolic Imax, Emax=1)
    kinr <- kinr0 * (1 - C1 / (ec50neRel + C1))

    # --- Systolic blood-pressure parameters ---
    ke0hpnSap <- exp(lke0hpnSap)
    ec50neSap <- exp(lec50neSap + etalec50neSap)
    hillHpnSap <- exp(lhillHpnSap)
    eminSap <- exp(leminSap)
    e0sap <- exp(le0sap + etale0sap)
    ke0htnSap <- exp(lke0htnSap)
    ec50dexSap <- exp(lec50dexSap + etalec50dexSap)
    hillHtnSap <- exp(lhillHtnSap)

    # --- Diastolic blood-pressure parameters ---
    ke0hpnDap <- exp(lke0hpnDap)
    ec50neDap <- exp(lec50neDap + etalec50neDap)
    hillHpnDap <- exp(lhillHpnDap)
    eminDap <- exp(leminDap)
    e0dap <- exp(le0dap)
    ke0htnDap <- exp(lke0htnDap)
    ec50dexDap <- exp(lec50dexDap + etalec50dexDap)
    hillHtnDap <- exp(lhillHtnDap)

    # --- Heart-rate parameters ---
    ke0hrNe <- exp(lke0hrNe)
    rbase_hr <- exp(lrbase_hr)
    ec50neHr <- exp(lec50neHr + etalec50neHr)
    hillNeHr <- exp(lhillNeHr)
    eminHr <- exp(leminHr)
    koutcns <- exp(lkoutcns)
    ke0cns <- exp(lke0cns)
    hillNr <- exp(lhillNr)

    # --- Pharmacokinetic ODEs (ESM p.5, printed verbatim) ---
    d/dt(depot) <- -kafast * depot * fdepot - k_depot_fat * depot
    d/dt(fat) <- k_depot_fat * depot * f_available_fat - kaslow * fat
    d/dt(central) <- kafast * depot + kaslow * fat - k10 * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # --- Norepinephrine ODEs (ESM p.7) ---
    d/dt(release) <- kinr - koutr * release
    d/dt(neplasma) <- kinp * release - koutp * neplasma
    release(0) <- rbaseR
    neplasma(0) <- rbase_norepinephrine

    # --- Blood-pressure effect-compartment ODEs (ESM p.9) ---
    d/dt(esapNe) <- ke0hpnSap * release - ke0hpnSap * esapNe
    d/dt(esapDex) <- ke0htnSap * C1 - ke0htnSap * esapDex
    d/dt(edapNe) <- ke0hpnDap * release - ke0hpnDap * edapNe
    d/dt(edapDex) <- ke0htnDap * C1 - ke0htnDap * edapDex
    esapNe(0) <- rbaseR
    edapNe(0) <- rbaseR

    # Combined blood pressure = EMIN * (hypotensive + hypertensive), EMAX fixed 1
    EhpnSap <- 1 + esapNe^hillHpnSap / (ec50neSap^hillHpnSap + esapNe^hillHpnSap)
    EhtnSap <- 1 + esapDex^hillHtnSap / (ec50dexSap^hillHtnSap + esapDex^hillHtnSap)
    sapHat <- eminSap * (EhpnSap + EhtnSap)
    EhpnDap <- 1 + edapNe^hillHpnDap / (ec50neDap^hillHpnDap + edapNe^hillHpnDap)
    EhtnDap <- 1 + edapDex^hillHtnDap / (ec50dexDap^hillHtnDap + edapDex^hillHtnDap)
    dapHat <- eminDap * (EhpnDap + EhtnDap)

    # --- Heart-rate ODEs (ESM pp.11-12) ---
    d/dt(ehrNe) <- ke0hrNe * release - ke0hrNe * ehrNe
    ehrNe(0) <- rbaseR
    # CNS baroreflex turnover driven by predicted SAP (printed verbatim: the
    # build-up loss term uses the effect-compartment level ecns)
    kincns0 <- koutcns * cbaseCns
    kincns <- kincns0 * (1 - sapHat / (ec50sapCns + sapHat))
    d/dt(cns) <- kincns - koutcns * ecns
    d/dt(ecns) <- ke0cns * cns - ke0cns * ecns
    cns(0) <- cbaseCns
    ecns(0) <- cbaseCns

    EhrNe <- eminHr * (1 + ehrNe^hillNeHr / (ec50neHr^hillNeHr + ehrNe^hillNeHr))
    # The CNS reflex state decays toward zero; floor its Hill base at 0 so a
    # solver-noise negative value does not make the fractional power NaN. The
    # limit as ecns -> 0 is the printed one (sigmoid -> 0, EhrCns -> eminHr).
    ecnsPos <- max(ecns, 0)
    EhrCns <- eminHr * (1 - ecnsPos^hillNr / (ec50cns^hillNr + ecnsPos^hillNr))
    hrHat <- EhrNe + EhrCns

    # --- Outputs ---
    # Observed baselines at t=0 use the separately estimated E0 parameters;
    # t>0 uses the mechanistic expressions (ESM pp.9-11).
    Cc <- C1
    NEp <- neplasma
    SAP <- ifelse(time <= 0, e0sap, sapHat)
    DAP <- ifelse(time <= 0, e0dap, dapHat)
    HR <- ifelse(time <= 0, rbase_hr, hrHat)

    Cc ~ prop(propSd)
    NEp ~ add(addSd_NEp)
    SAP ~ add(addSd_SAP)
    DAP ~ add(addSd_DAP)
    HR ~ add(addSd_HR)
  })
}
