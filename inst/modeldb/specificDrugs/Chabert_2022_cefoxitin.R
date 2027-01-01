Chabert_2022_cefoxitin <- function() {
  description <- paste(
    "One-compartment intravenous population PK model for cefoxitin in",
    "critically ill adults with cefoxitin-susceptible ESBL-producing",
    "Enterobacterales infections (Chabert 2022; n = 41 ICU patients, 72",
    "total serum concentrations, mostly continuous infusion after a loading",
    "dose). Clearance is piecewise by continuous renal replacement therapy",
    "(CRRT) status: patients without RRT have clearance scaling as a power",
    "function of ideal-body-weight Cockcroft-Gault creatinine clearance",
    "centered on 100 mL/min (10 L/h at 100 mL/min, exponent 1.09) with",
    "exponential IIV (omega = 0.558), whereas patients on CRRT have a",
    "clearance of 2.38 L/h without IIV. Central volume is fixed at 12 L",
    "(from Isla et al. 2012) with exponential IIV (omega = 1.12), and",
    "residual variability is proportional (36.1%)."
  )
  reference <- paste(
    "Chabert P, Provoost J, Cohen S, Dupieux-Chabert C, Bitker L, Ferry T,",
    "Goutelle S, Richard JC (2022).",
    "Pharmacokinetics, efficacy and tolerance of cefoxitin in the treatment",
    "of cefoxitin-susceptible extended-spectrum beta-lactamase producing",
    "Enterobacterales infections in critically ill patients: a retrospective",
    "single-center study.",
    "Annals of Intensive Care 12:90.",
    "doi:10.1186/s13613-022-01059-9. PMID: 36175707. PMCID: PMC9522958.",
    sep = " "
  )
  vignette <- "Chabert_2022_cefoxitin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Methods ('Biological analysis'): total serum cefoxitin concentration was
  # measured by HPLC-HRMS (Orbitrap; validated range 0.5-100 mg/L).
  compartmentData <- list(
    central = list(analyte = "cefoxitin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = paste(
        "Creatinine clearance estimated by the Cockcroft-Gault equation",
        "using ideal body weight (CCRIBW)."
      ),
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on non-RRT clearance only, centered on 100 mL/min",
        "(Additional file 2, Table S2 footnote 1: CL = CLpop * (CCRIBW /",
        "100)^beta_CCRIBW, with CLpop = 10 L/h and beta_CCRIBW = 1.09).",
        "Raw Cockcroft-Gault mL/min (not BSA-normalized), computed with ideal",
        "body weight; selected over TBW- and ABW-based Cockcroft-Gault.",
        "Table 1 reports baseline CCR median 82 mL/min (IQR 43-90) among the",
        "33 non-RRT patients, with 15/33 (45%) having CCR >= 100 mL/min.",
        "Switched off when RRT_CRRT_STATUS = 1 (supply any non-negative",
        "placeholder, e.g., 0 or 100, for CRRT records)."
      ),
      source_name = "CCRIBW"
    ),
    RRT_CRRT_STATUS = list(
      description = paste(
        "1 = patient receiving continuous renal replacement therapy (CRRT);",
        "0 = no RRT."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Piecewise switch on clearance (Additional file 2, Table S2 footnote",
        "1): when RRT_CRRT_STATUS = 0, CL = CLpop * (CCRIBW / 100)^1.09 *",
        "exp(etalcl); when RRT_CRRT_STATUS = 1, CL = CLRRT = 2.38 L/h with",
        "no between-subject variability on CLRRT (Table S2 names the random",
        "effect omega_CLpop and reports no omega_CLRRT; confirmed against",
        "Additional file 6 Figure S4 and Figure 2 PTA thresholds). Table 1:",
        "8/41 patients (20%) received RRT, and 8/8 (100%) were on continuous",
        "RRT (median ultrafiltration rate 2000 mL/h, IQR 1925-2300; median",
        "blood flow rate 250 mL/min, IQR 250-250)."
      ),
      source_name = "RRT"
    )
  )

  # Methods ('Statistical analysis'): covariates screened in Monolix covariate
  # modeling and not retained in the final model. TBW- and ABW-based
  # Cockcroft-Gault CCR were also screened and superseded by CCRIBW.
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      notes = "Screened in Monolix; Table 1 median 59 years (IQR 53-74). Not retained.",
      source_name = "age"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      notes = "Screened in Monolix; Table 1: 31/41 male (76%), 10/41 female (24%). Not retained.",
      source_name = "sex"
    ),
    WT = list(
      description = "Total body weight.",
      units = "kg",
      type = "continuous",
      notes = "Screened directly and via Cockcroft-Gault CCRTBW; Table 1 median 65 kg (IQR 59-83). Not retained.",
      source_name = "TBW"
    ),
    IBW = list(
      description = "Ideal body weight.",
      units = "kg",
      type = "continuous",
      notes = "Screened directly in covariate modeling (not retained independently; enters only via CCRIBW). Summary not tabulated.",
      source_name = "IBW"
    ),
    ABW = list(
      description = "Adjusted body weight.",
      units = "kg",
      type = "continuous",
      notes = "Screened directly and via Cockcroft-Gault CCRABW. Not retained; summary not tabulated.",
      source_name = "ABW"
    ),
    SAPS_II = list(
      description = "Simplified Acute Physiology Score II at ICU admission.",
      units = "points",
      type = "continuous",
      notes = "Screened in Monolix; Table 1 median 48 (IQR 38-66) at ICU admission. Not retained.",
      source_name = "SAPS-II"
    ),
    SOFA = list(
      description = "Sequential Organ Failure Assessment score.",
      units = "points",
      type = "continuous",
      notes = "Screened in Monolix; Table 1 median 7 (IQR 5-12) at ICU admission and 8 (IQR 6-12) at inclusion. Not retained.",
      source_name = "SOFA"
    ),
    TPRO = list(
      description = "Total serum protein concentration.",
      units = "g/L",
      type = "continuous",
      notes = "Screened in Monolix. Not retained; summary not tabulated.",
      source_name = "serum protein"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 41L,
    n_studies = 1L,
    n_observations = 72L,
    age_range = "adult (>= 18 years; IQR 53-74 years)",
    age_median = "59 years",
    weight_range = "IQR 59-83 kg",
    weight_median = "65 kg",
    sex_female_pct = 24.4,
    disease_state = paste(
      "Critically ill adult medical ICU patients with cefoxitin-susceptible",
      "extended-spectrum beta-lactamase-producing Enterobacterales (ESBL-PE)",
      "infection treated with cefoxitin for >= 24 h (Table 1). Primary sites",
      "(multiple allowed): respiratory tract 35/41 (85%), bloodstream 11/41",
      "(27%), urinary tract 3/41 (7%), catheter-related 3/41 (7%), ascites",
      "1/41 (2%). Pathogens: Klebsiella pneumoniae 61%, Escherichia coli 34%,",
      "Klebsiella oxytoca 5%, Citrobacter koseri 2%. Sepsis 88%, septic shock",
      "39%, invasive mechanical ventilation 59%, vasopressors 54%, CRRT 20%,",
      "ECMO 7%, immunocompromised 41%."
    ),
    dose_range = paste(
      "Loading dose of 2 g (39/41, 95%) or 4 g (2/41, 5%), followed by",
      "continuous IV infusion (39/41, 95%) or intermittent IV (2/41, 5%)",
      "at initial maintenance doses of 2-12 g/24 h (median 6 g/24 h, IQR",
      "6-6; 26/41 received 6 g/24 h) for median 5 days (IQR 4-7) (Table 1)."
    ),
    renal_function = paste(
      "33/41 (80%) without RRT: serum creatinine median 82 umol/L (IQR",
      "52-129), Cockcroft-Gault CCR median 82 mL/min (IQR 43-90), 15/33",
      "(45%) with CCR >= 100 mL/min. 8/41 (20%) on continuous RRT:",
      "ultrafiltration rate median 2000 mL/h (IQR 1925-2300), blood flow",
      "rate median 250 mL/min (IQR 250-250) (Table 1)."
    ),
    regions = "France (single-center university teaching hospital medical ICU, Hospices Civils de Lyon).",
    notes = paste(
      "Baseline demographics from Chabert 2022 Table 1; TDM and PK summary",
      "from Table 2; parameter estimates from Additional file 2 (Table S2).",
      "72 total serum cefoxitin concentrations measured by HPLC-HRMS",
      "(Orbitrap; 0.5-100 mg/L; intra- and inter-assay CV < 15%), with",
      "1 (44%), 2 (36%), or 3 (20%) TDM occasions per patient (first TDM at",
      "median 19 h [IQR 13-24] after bolus, median 37 mg/L [IQR 22-72]).",
      "Population PK fitted in Monolix 2019R2; Monte Carlo PTA simulations",
      "(1000 subjects per scenario) performed in Pmetrics assuming 80%",
      "protein binding (free fraction 0.20, target Css >= 5 x MIC for 100%",
      "fT>MIC on day 2)."
    )
  )

  ini({
    # Structural parameters (Additional file 2, Table S2; Results 'Cefoxitin administration and PK')
    lvc <- fixed(log(12)); label("Central volume of distribution; literature value from Isla 2012 (L)") # Additional Table 2: Vpop = 12 L (fixed); Results: fixed at 12 L per Isla et al. [41]
    lcl <- log(10); label("Clearance without RRT at CCRIBW = 100 mL/min (L/h)") # Additional Table 2: CLpop = 10 L/h (RSE 11.7%)
    cov_crcl_cl <- 1.09; label("Power exponent of CCRIBW/100 on non-RRT clearance (unitless)") # Additional Table 2: beta_CCR_IBW = 1.09 (table prints 0.153 in RSE% column)
    lcl_crrt <- log(2.38); label("Clearance during continuous RRT (L/h)") # Additional Table 2: CLRRT = 2.38 L/h (RSE 8.82%); Results: equivalent to CCRIBW 27 mL/min

    # Inter-individual variability (Monolix reports log-scale SD omega; nlmixr2 ini() takes variance omega^2)
    etalvc ~ 1.12^2   # Additional Table 2: omega_V = 1.12 (SD, RSE 32.4%); variance = 1.2544
    etalcl ~ 0.558^2  # Additional Table 2: omega_CLpop = 0.558 (SD, RSE 15.5%); variance = 0.311364; applies to non-RRT clearance only

    # Residual error (Monolix proportional error parameter beta = 0.361)
    propSd <- 0.361; label("Proportional residual error (fraction)") # Additional Table 2: beta = 0.361 (RSE 11.4%)
  })

  model({
    # Individual clearance: piecewise by CRRT status (Additional Table 2 footnote 1).
    # Non-RRT clearance scales as a power of CCRIBW/100 and carries etalcl;
    # CRRT clearance is CLRRT without between-subject variability.
    cl_off <- exp(lcl + etalcl) * (CRCL / 100)^cov_crcl_cl
    cl_on  <- exp(lcl_crrt)
    cl     <- cl_off * (1 - RRT_CRRT_STATUS) + cl_on * RRT_CRRT_STATUS

    # Individual central volume of distribution
    vc <- exp(lvc + etalvc)

    # First-order elimination rate constant
    kel <- cl / vc

    # One-compartment intravenous ODE
    d/dt(central) <- -kel * central

    # Total serum cefoxitin concentration (dose in mg, volume in L -> mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
