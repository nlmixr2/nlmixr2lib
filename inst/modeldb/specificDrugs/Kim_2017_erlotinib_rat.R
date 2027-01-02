Kim_2017_erlotinib_rat <- function() {
  description <- paste(
    "Preclinical (rat). Population PK model for oral erlotinib (20 mg/kg,",
    "co-administered with IV gemcitabine 10 mg/kg) and its two active",
    "O-demethylated isomer metabolites OSI-420 and OSI-413 in male",
    "Sprague-Dawley rats, with a herb-drug interaction arm for the",
    "gastroprotective traditional herbal medicine Hyangsayukgunja-tang",
    "(HYT, 1200 mg/kg/day orally for 14 consecutive days before erlotinib;",
    "Kim 2017). Erlotinib follows first-order oral absorption with lag time",
    "(ka, Tlag) into a two-compartment disposition model. Equal assumed",
    "fractions (Fmet = 0.1 each) of erlotinib systemic clearance feed",
    "parallel two-compartment models for OSI-420 and OSI-413. Repeated",
    "14-day HYT pretreatment is carried as the binary covariate",
    "CONMED_HYANGSAYUKGUNJATANG, which selects between separately estimated",
    "control and HYT-pretreated apparent systemic clearances of OSI-420",
    "(1.88-fold higher with HYT) and OSI-413 (1.92-fold higher with HYT);",
    "all other structural parameters are shared. Table 3 metabolite",
    "clearance row labels are swapped relative to Section 2.3/3 fold-ratios,",
    "Table 2 NCA, and Figure 4 VPC and are corrected here. Residual error",
    "is not reported in the source and is carried as fixed(0) -- see",
    "vignette Assumptions and deviations."
  )
  reference <- paste(
    "Kim TH, Shin S, Kim S, Bulitta JB, Weon KY, Joo SH, Ma E, Yoo SD,",
    "Park GY, Kwon DR, Jeong SW, Lee DY, Shin BS. Alterations in",
    "Pharmacokinetics of Gemcitabine and Erlotinib by Concurrent",
    "Administration of Hyangsayukgunja-Tang, a Gastroprotective Herbal",
    "Medicine. Molecules. 2017;22(9):1515. doi:10.3390/molecules22091515"
  )
  vignette <- "Kim_2017_erlotinib_rat"
  units <- list(
    time = "h",
    dosing = "ug/kg",
    concentration = "ng/mL"
  )

  # Issue #482: analyte, amount units and biological matrix for each ODE state.
  # Verified against Kim 2017 Section 4.5 Equations 1-7 and Figure 3.
  compartmentData <- list(
    depot = list(
      analyte = "erlotinib",
      units = "ug/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "erlotinib",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "erlotinib",
      units = "ug/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_osi420 = list(
      analyte = "OSI-420",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_osi420 = list(
      analyte = "OSI-420",
      units = "ug/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_osi413 = list(
      analyte = "OSI-413",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_osi413 = list(
      analyte = "OSI-413",
      units = "ug/kg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONMED_HYANGSAYUKGUNJATANG = list(
      description = paste(
        "Hyangsayukgunja-tang (HYT) 14-day repeated pretreatment status:",
        "1 = rat received HYT 1200 mg/kg orally once daily for 14 consecutive",
        "days immediately before erlotinib administration; 0 = rat received",
        "the 1% CMC-Na vehicle control on the same schedule."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (1% CMC-Na vehicle control)",
      notes = paste(
        "Time-fixed arm indicator in the source parallel-group design.",
        "Selects between the separately estimated control and 14-day",
        "HYT-pretreated systemic clearances of OSI-420 and OSI-413 (Kim 2017",
        "Section 2.3 and Table 3); all other structural parameters are shared.",
        "Single-dose HYT pretreatment produced no significant pharmacokinetic",
        "alteration (Section 2.2) and was not modelled as a separate stratum."
      ),
      source_name = "con / HYT (Kim 2017 Table 3 parameter subscripts)"
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 9L,
    n_studies = 1L,
    sex = "male",
    age_range = "8 weeks",
    weight_range = "280-300 g",
    disease_state = "Healthy male Sprague-Dawley rats (fasted overnight before dosing); no tumour model.",
    dose_range = paste(
      "Single oral dose of erlotinib 20 mg/kg (20,000 ug/kg) suspended in 0.5%",
      "methyl cellulose, co-administered with IV gemcitabine 10 mg/kg in",
      "saline, immediately after the final daily oral dose of HYT 1200 mg/kg",
      "or 1% CMC-Na vehicle (14 consecutive days)."
    ),
    regions = "Korea (Catholic University of Daegu).",
    n_observations = paste(
      "Jugular-vein plasma collected predose and at 5, 15, 30 min and 1, 2, 4,",
      "8, 12, 24, 36, 48, 60 and 72 h post-dose; erlotinib, OSI-420 and",
      "OSI-413 assayed simultaneously by LC-MS/MS (LLOQ 1 ng/mL each)."
    ),
    notes = paste(
      "Population PK model fitted to the 14-day multiple-dose experiment:",
      "vehicle control (n = 4) and 14-day HYT pretreatment (n = 5), confirmed",
      "by Section 2.3 and individual observation counts in Figure 4. A",
      "separate single-dose HYT experiment (n = 7 control, n = 6 HYT; total",
      "study n = 22) showed no significant PK alteration and was evaluated by",
      "NCA only (Table 2). Co-administered gemcitabine and its metabolite",
      "dFdU were unaffected by HYT (Table 1) and were not included in the",
      "population model. Software: importance-sampling MC-PEM (pmethod = 4)",
      "in parallelised S-ADAPT 1.57."
    )
  )

  ini({
    # ---- Erlotinib absorption ----
    lka <- log(1.14)
    label("Erlotinib first-order absorption rate constant; ka (1/h)") # Kim 2017 Table 3, row 'Absorption rate constant for erlotinib': ka = 1.14 1/h
    ltlag <- log(0.155)
    label("Erlotinib oral absorption lag time; Tlag (h)") # Kim 2017 Table 3, row 'Absorption lag time for erlotinib': Tlag = 0.155 h

    # ---- Erlotinib disposition (apparent, /F) ----
    lcl <- log(1.5)
    label("Erlotinib apparent clearance; CLerlotinib/F (L/h/kg)") # Kim 2017 Table 3, row 'Clearance for erlotinib': CLerlotinib/F = 1.5 L/h/kg
    lq <- log(2.68)
    label("Erlotinib apparent distribution clearance; CLDerlotinib/F (L/h/kg)") # Kim 2017 Table 3, row 'Distribution clearance for erlotinib': CLDerlotinib/F = 2.68 L/h/kg
    lvc <- log(3.97)
    label("Erlotinib apparent central volume; V1,erlotinib/F (L/kg)") # Kim 2017 Table 3, row 'Central volume of distribution for erlotinib': V1,erlotinib/F = 3.97 L/kg
    lvp <- log(3.91)
    label("Erlotinib apparent peripheral volume; V2,erlotinib/F (L/kg)") # Kim 2017 Table 3, row 'Peripheral volume of distribution for erlotinib': V2,erlotinib/F = 3.91 L/kg

    # ---- Metabolite formation fraction ----
    # Kim 2017 Section 4.5: 'A fraction (Fmet) of the erlotinib in X1,erlotinib
    # was metabolized to OSI-420 (X1,OSI420) and OSI-413 (X1,OSI413), which was
    # assumed to 0.1 for both metabolism.' Reported in Table 3 without BSV.
    fm <- fixed(0.1)
    label("Assumed fraction of erlotinib clearance forming each metabolite; Fmet (fraction)") # Kim 2017 Section 4.5 and Table 3, row 'Fraction of erlotinib clearance for metabolite formation': Fmet = 0.1 (assumed)

    # ---- OSI-420 disposition (apparent, /F) ----
    # Table 3 CL row labels for OSI-420 and OSI-413 are swapped relative to
    # Section 2.3/3 fold-ratios (1.88-fold for OSI-420: 2.22/1.18 = 1.881;
    # 1.92-fold for OSI-413: 0.35/0.182 = 1.923), Table 2 NCA, and Figure 4
    # VPC. Corrected here by assigning the 1.18 / 2.22 L/h/kg CL pair to
    # OSI-420 while keeping CLD, V1, V2 as printed; see vignette Errata.
    lcl_osi420_ctl <- log(1.18)
    label("OSI-420 apparent clearance, vehicle control arm; CLOSI420,con/F (L/h/kg)") # Kim 2017 Table 3 (CL rows swapped between OSI-420 and OSI-413; printed under CLOSI413,con/F = 1.18 L/h/kg; matches Section 2.3/3 1.88-fold ratio, Table 2 NCA, and Figure 4 VPC)
    lcl_osi420_hyangsayukgunjatang <- log(2.22)
    label("OSI-420 apparent clearance, 14-day HYT arm; CLOSI420,HYT/F (L/h/kg)") # Kim 2017 Table 3 (CL rows swapped between OSI-420 and OSI-413; printed under CLOSI413,HYT/F = 2.22 L/h/kg; 2.22/1.18 = 1.88-fold per Section 2.3/3)
    lq_osi420 <- log(4.51)
    label("OSI-420 apparent distribution clearance; CLDOSI420/F (L/h/kg)") # Kim 2017 Table 3, row 'Distribution clearance for OSI-420': CLDOSI420/F = 4.51 L/h/kg
    lvc_osi420 <- log(0.0278)
    label("OSI-420 apparent central volume; V1,OSI420/F (L/kg)") # Kim 2017 Table 3, row 'Central volume of distribution for OSI-420': V1,OSI420/F = 0.0278 L/kg
    lvp_osi420 <- log(1.88)
    label("OSI-420 apparent peripheral volume; V2,OSI420/F (L/kg)") # Kim 2017 Table 3, row 'Peripheral volume of distribution for OSI-420': V2,OSI420/F = 1.88 L/kg

    # ---- OSI-413 disposition (apparent, /F) ----
    # Corrected CL assignment (0.182 / 0.35 L/h/kg; 0.35/0.182 = 1.923 =
    # 1.92-fold per Section 2.3/3); CLD, V1, V2 kept as printed in Table 3.
    lcl_osi413_ctl <- log(0.182)
    label("OSI-413 apparent clearance, vehicle control arm; CLOSI413,con/F (L/h/kg)") # Kim 2017 Table 3 (CL rows swapped between OSI-420 and OSI-413; printed under CLOSI420,con/F = 0.182 L/h/kg; matches Section 2.3/3 1.92-fold ratio, Table 2 NCA, and Figure 4 VPC)
    lcl_osi413_hyangsayukgunjatang <- log(0.35)
    label("OSI-413 apparent clearance, 14-day HYT arm; CLOSI413,HYT/F (L/h/kg)") # Kim 2017 Table 3 (CL rows swapped between OSI-420 and OSI-413; printed under CLOSI420,HYT/F = 0.35 L/h/kg; 0.35/0.182 = 1.92-fold per Section 2.3/3)
    lq_osi413 <- log(0.943)
    label("OSI-413 apparent distribution clearance; CLDOSI413/F (L/h/kg)") # Kim 2017 Table 3, row 'Distribution clearance for OSI-413': CLDOSI413/F = 0.943 L/h/kg
    lvc_osi413 <- log(0.00235)
    label("OSI-413 apparent central volume; V1,OSI413/F (L/kg)") # Kim 2017 Table 3, row 'Central volume of distribution for OSI-413': V1,OSI413/F = 0.00235 L/kg
    lvp_osi413 <- log(0.4)
    label("OSI-413 apparent peripheral volume; V2,OSI413/F (L/kg)") # Kim 2017 Table 3, row 'Peripheral volume of distribution for OSI-413': V2,OSI413/F = 0.4 L/kg

    # ---- Between-subject variability ----
    # Kim 2017 Table 3 reports S-ADAPT 1.57 BSV as bare-decimal log-scale SD
    # (apparent CV convention in S-ADAPT / SADAPT-TRAN), so omega^2 = BSV^2.
    # Confirmed against all five VPC percentiles (10th-90th) across all six
    # panels of Figure 4 (variance reading produces 2-3x excessive spread);
    # see vignette Assumptions and deviations.
    etalka ~ 0.81^2 # Kim 2017 Table 3, ka BSV (log-scale SD) = 0.81
    etaltlag ~ 0.777^2 # Kim 2017 Table 3, Tlag BSV (log-scale SD) = 0.777
    etalcl ~ 0.148^2 # Kim 2017 Table 3, CLerlotinib/F BSV (log-scale SD) = 0.148
    etalq ~ 0.655^2 # Kim 2017 Table 3, CLDerlotinib/F BSV (log-scale SD) = 0.655
    etalvc ~ 0.0473^2 # Kim 2017 Table 3, V1,erlotinib/F BSV (log-scale SD) = 0.0473
    etalvp ~ 0.554^2 # Kim 2017 Table 3, V2,erlotinib/F BSV (log-scale SD) = 0.554

    etalcl_osi420_ctl ~ 0.257^2 # Kim 2017 Table 3 (CL rows swapped; printed under CLOSI413,con/F), BSV (log-scale SD) = 0.257
    etalcl_osi420_hyangsayukgunjatang ~ 0.163^2 # Kim 2017 Table 3 (CL rows swapped; printed under CLOSI413,HYT/F), BSV (log-scale SD) = 0.163
    etalq_osi420 ~ 0.0598^2 # Kim 2017 Table 3, CLDOSI420/F BSV (log-scale SD) = 0.0598
    etalvc_osi420 ~ 0.316^2 # Kim 2017 Table 3, V1,OSI420/F BSV (log-scale SD) = 0.316
    etalvp_osi420 ~ 0.047^2 # Kim 2017 Table 3, V2,OSI420/F BSV (log-scale SD) = 0.047

    etalcl_osi413_ctl ~ 0.174^2 # Kim 2017 Table 3 (CL rows swapped; printed under CLOSI420,con/F), BSV (log-scale SD) = 0.174
    etalcl_osi413_hyangsayukgunjatang ~ 0.122^2 # Kim 2017 Table 3 (CL rows swapped; printed under CLOSI420,HYT/F), BSV (log-scale SD) = 0.122
    etalq_osi413 ~ 0.0244^2 # Kim 2017 Table 3, CLDOSI413/F BSV (log-scale SD) = 0.0244
    etalvc_osi413 ~ 0.359^2 # Kim 2017 Table 3, V1,OSI413/F BSV (log-scale SD) = 0.359
    etalvp_osi413 ~ 0.0394^2 # Kim 2017 Table 3, V2,OSI413/F BSV (log-scale SD) = 0.0394

    # ---- Residual unexplained variability ----
    # Kim 2017 Section 4.5 and Table 3 do not report a residual error model or
    # residual-error parameter estimates. Carried as fixed(0) so no variance is
    # invented; see vignette Assumptions and deviations.
    propSd <- fixed(0)
    label("Erlotinib proportional residual SD; not published (fraction)") # Kim 2017 Section 4.5 / Table 3: residual error not reported
    propSd_osi420 <- fixed(0)
    label("OSI-420 proportional residual SD; not published (fraction)") # Kim 2017 Section 4.5 / Table 3: residual error not reported
    propSd_osi413 <- fixed(0)
    label("OSI-413 proportional residual SD; not published (fraction)") # Kim 2017 Section 4.5 / Table 3: residual error not reported
  })

  model({
    # 1. Arm-specific metabolite clearances. CONMED_HYANGSAYUKGUNJATANG
    # switches between the vehicle control (0) and 14-day HYT-pretreated (1)
    # estimates of Kim 2017 Table 3. Each log-parameter is formed on its own
    # line to preserve mu-referencing.
    ilcl_osi420_ctl <- lcl_osi420_ctl + etalcl_osi420_ctl
    ilcl_osi420_hyangsayukgunjatang <- lcl_osi420_hyangsayukgunjatang +
      etalcl_osi420_hyangsayukgunjatang
    ilcl_osi413_ctl <- lcl_osi413_ctl + etalcl_osi413_ctl
    ilcl_osi413_hyangsayukgunjatang <- lcl_osi413_hyangsayukgunjatang +
      etalcl_osi413_hyangsayukgunjatang

    cl_osi420 <- exp(
      ilcl_osi420_ctl * (1 - CONMED_HYANGSAYUKGUNJATANG) +
        ilcl_osi420_hyangsayukgunjatang * CONMED_HYANGSAYUKGUNJATANG
    )
    cl_osi413 <- exp(
      ilcl_osi413_ctl * (1 - CONMED_HYANGSAYUKGUNJATANG) +
        ilcl_osi413_hyangsayukgunjatang * CONMED_HYANGSAYUKGUNJATANG
    )

    # 2. Shared individual parameters.
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)

    q_osi420 <- exp(lq_osi420 + etalq_osi420)
    vc_osi420 <- exp(lvc_osi420 + etalvc_osi420)
    vp_osi420 <- exp(lvp_osi420 + etalvp_osi420)

    q_osi413 <- exp(lq_osi413 + etalq_osi413)
    vc_osi413 <- exp(lvc_osi413 + etalvc_osi413)
    vp_osi413 <- exp(lvp_osi413 + etalvp_osi413)

    # 3. Compartment concentrations (ng/mL = ug/L when states are ug/kg and
    # volumes are L/kg).
    Cc <- central / vc
    Cp <- peripheral1 / vp
    Cc_osi420 <- central_osi420 / vc_osi420
    Cp_osi420 <- peripheral1_osi420 / vp_osi420
    Cc_osi413 <- central_osi413 / vc_osi413
    Cp_osi413 <- peripheral1_osi413 / vp_osi413

    # 4. ODE system (Kim 2017 Section 4.5 Equations 1-7 and Figure 3).
    # Printed Equations 4 and 6 omit the factor C1,erlotinib on the metabolite
    # formation term Fmet * CLerlotinib * C1,erlotinib; restored here per
    # Figure 3 and dimensional consistency.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl + q) * Cc + q * Cp
    d/dt(peripheral1) <- q * Cc - q * Cp
    d/dt(central_osi420) <- fm * cl * Cc - (cl_osi420 + q_osi420) * Cc_osi420 +
      q_osi420 * Cp_osi420
    d/dt(peripheral1_osi420) <- q_osi420 * Cc_osi420 - q_osi420 * Cp_osi420
    d/dt(central_osi413) <- fm * cl * Cc - (cl_osi413 + q_osi413) * Cc_osi413 +
      q_osi413 * Cp_osi413
    d/dt(peripheral1_osi413) <- q_osi413 * Cc_osi413 - q_osi413 * Cp_osi413

    # 5. Absorption lag time.
    alag(depot) <- tlag

    # 6. Observations and residual error (magnitudes not published; fixed(0)).
    Cc ~ prop(propSd)
    Cc_osi420 ~ prop(propSd_osi420)
    Cc_osi413 ~ prop(propSd_osi413)
  })
}
