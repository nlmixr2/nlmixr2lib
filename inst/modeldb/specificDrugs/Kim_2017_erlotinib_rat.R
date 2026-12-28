Kim_2017_erlotinib_rat <- function() {
  description <- paste(
    "Preclinical (rat). Population PK model for oral erlotinib and its two",
    "active O-desmethyl metabolites OSI-420 and OSI-413 in rats, with a",
    "herb-drug interaction arm for the traditional Korean gastroprotective",
    "polyherbal medicine Hyangsayukgunja-tang (HYT, 1200 mg/kg/day orally",
    "for 14 consecutive days before the erlotinib dose; Kim 2017).",
    "Erlotinib is absorbed first-order with a lag time into a",
    "two-compartment disposition model; its full clearance CLerlotinib is",
    "removed from the central compartment, of which the fraction Fmet (= 0.1,",
    "fixed) forms each metabolite and CLerlotinib*(1 - 2*Fmet) is",
    "non-metabolic elimination (Figure 3). OSI-420 and OSI-413 each follow",
    "their own two-compartment disposition. HYT pretreatment is carried as",
    "the binary covariate CONMED_HYT, which selects between separately",
    "estimated control and HYT-pretreated systemic clearances of OSI-420 and",
    "OSI-413 (CLOSI420 and CLOSI413); all other parameters are shared across",
    "the two arms. Multiple-dose HYT raised the metabolite clearances",
    "1.88-fold (OSI-420) and 1.92-fold (OSI-413), lowering their exposure,",
    "while erlotinib disposition was unchanged. Residual error is not",
    "reported in the source and is carried as fixed(0) -- see vignette",
    "Errata."
  )
  reference <- "Kim TH, Shin S, Kim S, Bulitta JB, Weon KY, Joo SH, Ma E, Yoo SD, Park GY, Kwon DR, Jeong SW, Lee DY, Shin BS. Alterations in Pharmacokinetics of Gemcitabine and Erlotinib by Concurrent Administration of Hyangsayukgunja-Tang, a Gastroprotective Herbal Medicine. Molecules. 2017;22(9):1515. doi:10.3390/molecules22091515"
  vignette <- "Kim_2017_erlotinib_rat"
  units <- list(
    time = "h",
    dosing = "ug/kg",
    concentration = "ng/mL"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Verified against Kim 2017 Section 4.5 equations 1-7
  # and Figure 3 (structural model diagram).
  compartmentData <- list(
    depot = list(analyte = "erlotinib", units = "ug/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "erlotinib", units = "ug/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "erlotinib", units = "ug/kg", specimen = "tissue", verified = TRUE),
    central_osi420 = list(
      analyte = "OSI-420 (O-desmethyl erlotinib)",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_osi420 = list(
      analyte = "OSI-420 (O-desmethyl erlotinib)",
      units = "ug/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_osi413 = list(
      analyte = "OSI-413 (O-desmethyl erlotinib)",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_osi413 = list(
      analyte = "OSI-413 (O-desmethyl erlotinib)",
      units = "ug/kg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONMED_HYT = list(
      description = "Hyangsayukgunja-tang (HYT) pretreatment status: 1 = rat received HYT 1200 mg/kg orally once daily for 14 consecutive days immediately before the erlotinib dose; 0 = rat received the 1% CMC-Na vehicle on the same schedule.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (1% CMC-Na vehicle control)",
      notes = "Time-fixed arm indicator in the source parallel-group design. Selects between the separately estimated control and HYT-pretreated values of the OSI-420 and OSI-413 systemic clearances (Kim 2017 Table 3); all other structural parameters are shared. The modelled HYT arm is the 14-day REPEATED-dose pretreatment group -- a single HYT dose produced no significant pharmacokinetic change (Kim 2017 Section 2.2) and was not carried as a separate stratum.",
      source_name = "con / HYT (Kim 2017 Table 3 clearance subscripts)"
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    disease_state = "Healthy rats; no tumour model.",
    dose_range = "Single intravenous gemcitabine 10 mg/kg plus single oral erlotinib 20 mg/kg, given immediately after the final HYT (1200 mg/kg) or 1% CMC-Na pretreatment dose. Only erlotinib and its metabolites were modelled; gemcitabine and dFdU were analysed noncompartmentally only.",
    regions = "Korea (Catholic University of Daegu).",
    n_observations = "Plasma erlotinib, OSI-420 and OSI-413 assayed by LC-MS/MS (LLOQ 1 ng/mL for all three) over 0-48 h after the oral erlotinib dose.",
    notes = "The population model (Kim 2017 Section 4.5, Table 3) was fitted to the erlotinib, OSI-420 and OSI-413 plasma profiles of the multiple-dose experiment: control (1% CMC-Na, 14 days) and HYT-pretreated (1200 mg/kg/day, 14 days) rats. Gemcitabine and dFdU were co-administered and assayed but were NOT part of the population model and are not represented in this file. Modelling software: importance-sampling MC-PEM (pmethod = 4) in parallelised S-ADAPT 1.57."
  )

  ini({
    # ---- Erlotinib absorption ----
    # Kim 2017 equation 1: dXgut/dt = -ka * Xgut, with an absorption lag.
    lka <- log(1.14)
    label("Erlotinib absorption rate constant; ka (1/h)") # Kim 2017 Table 3, row 'Absorption rate constant for erlotinib': ka = 1.14 1/h
    ltlag <- log(0.155)
    label("Erlotinib absorption lag time; Tlag (h)") # Kim 2017 Table 3, row 'Absorption lag time for erlotinib': Tlag = 0.155 h

    # ---- Erlotinib disposition (apparent, /F) ----
    # Kim 2017 equations 2-3. The full CLerlotinib is removed from the
    # erlotinib central compartment; Figure 3 shows this clearance splitting
    # into CLerlotinib*Fmet to each metabolite and CLerlotinib*(1 - 2*Fmet)
    # to non-metabolic elimination, so the system is mass-conserving.
    lcl <- log(1.5)
    label("Erlotinib apparent clearance; CLerlotinib/F (L/h/kg)") # Kim 2017 Table 3, row 'Clearance for erlotinib': CLerlotinib/F = 1.5 L/h/kg
    lq <- log(2.68)
    label("Erlotinib apparent distribution clearance; CLDerlotinib/F (L/h/kg)") # Kim 2017 Table 3, row 'Distribution clearance for erlotinib': CLDerlotinib/F = 2.68 L/h/kg
    lvc <- log(3.97)
    label("Erlotinib apparent central volume; V1,erlotinib/F (L/kg)") # Kim 2017 Table 3, row 'Central volume of distribution for erlotinib': V1,erlotinib/F = 3.97 L/kg
    lvp <- log(3.91)
    label("Erlotinib apparent peripheral volume; V2,erlotinib/F (L/kg)") # Kim 2017 Table 3, row 'Peripheral volume of distribution for erlotinib': V2,erlotinib/F = 3.91 L/kg

    # ---- Fraction of erlotinib clearance forming each metabolite ----
    # Kim 2017 Section 4.5: Fmet was assumed to be 0.1 for both metabolite
    # formation routes; reported with no BSV in Table 3, so carried fixed.
    fm <- fixed(0.1)
    label("Fraction of erlotinib clearance forming each metabolite; Fmet (unitless)") # Kim 2017 Table 3, row 'Fraction of erlotinib clearance for metabolite formation': Fmet = 0.1 (fixed)

    # ---- OSI-420 disposition (apparent, /F) ----
    # Systemic clearance is the only disposition parameter estimated
    # separately by arm (Kim 2017 Table 3). Both arms carry a suffix, so
    # neither keeps the bare canonical name.
    lcl_osi420_ctl <- log(0.182)
    label("OSI-420 apparent systemic clearance, vehicle control arm; CLOSI420/F (L/h/kg)") # Kim 2017 Table 3, row 'Clearance for OSI-420 in control group': CLOSI420,con/F = 0.182 L/h/kg
    lcl_osi420_hyt <- log(0.35)
    label("OSI-420 apparent systemic clearance, HYT-pretreated arm; CLOSI420/F (L/h/kg)") # Kim 2017 Table 3, row 'Clearance for OSI-420 in HYT pretreatment group': CLOSI420,HYT/F = 0.35 L/h/kg
    lq_osi420 <- log(4.51)
    label("OSI-420 apparent distribution clearance; CLDOSI420/F (L/h/kg)") # Kim 2017 Table 3, row 'Distribution clearance for OSI-420': CLDOSI420/F = 4.51 L/h/kg
    lvc_osi420 <- log(0.0278)
    label("OSI-420 apparent central volume; V1,OSI420/F (L/kg)") # Kim 2017 Table 3, row 'Central volume of distribution for OSI-420': V1,OSI420/F = 0.0278 L/kg
    lvp_osi420 <- log(1.88)
    label("OSI-420 apparent peripheral volume; V2,OSI420/F (L/kg)") # Kim 2017 Table 3, row 'Peripheral volume of distribution for OSI-420': V2,OSI420/F = 1.88 L/kg

    # ---- OSI-413 disposition (apparent, /F) ----
    lcl_osi413_ctl <- log(1.18)
    label("OSI-413 apparent systemic clearance, vehicle control arm; CLOSI413/F (L/h/kg)") # Kim 2017 Table 3, row 'Clearance for OSI-413 in control group': CLOSI413,con/F = 1.18 L/h/kg
    lcl_osi413_hyt <- log(2.22)
    label("OSI-413 apparent systemic clearance, HYT-pretreated arm; CLOSI413/F (L/h/kg)") # Kim 2017 Table 3, row 'Clearance for OSI-413 in HYT pretreatment group': CLOSI413,HYT/F = 2.22 L/h/kg
    lq_osi413 <- log(0.943)
    label("OSI-413 apparent distribution clearance; CLDOSI413/F (L/h/kg)") # Kim 2017 Table 3, row 'Distribution clearance for OSI-413': CLDOSI413/F = 0.943 L/h/kg
    lvc_osi413 <- log(0.00235)
    label("OSI-413 apparent central volume; V1,OSI413/F (L/kg)") # Kim 2017 Table 3, row 'Central volume of distribution for OSI-413': V1,OSI413/F = 0.00235 L/kg
    lvp_osi413 <- log(0.4)
    label("OSI-413 apparent peripheral volume; V2,OSI413/F (L/kg)") # Kim 2017 Table 3, row 'Peripheral volume of distribution for OSI-413': V2,OSI413/F = 0.4 L/kg

    # ---- Between-subject variability ----
    # Kim 2017 Table 3 reports one BSV per parameter in the parenthesised
    # 'Population Mean (BSV)' column, with Section 4.5 stating a log-normal
    # BSV distribution. The column carries bare decimals with no percent
    # sign, so the values are read here as log-scale variances (omega^2)
    # rather than coefficients of variation -- the same reading as the
    # sister model Kim_2017_tegafur_rat.R from the same group and software;
    # see vignette Errata for what changes under the alternative reading.
    etalka ~ 0.81 # Kim 2017 Table 3, ka BSV = 0.81
    etaltlag ~ 0.777 # Kim 2017 Table 3, Tlag BSV = 0.777
    etalcl ~ 0.148 # Kim 2017 Table 3, CLerlotinib/F BSV = 0.148
    etalq ~ 0.655 # Kim 2017 Table 3, CLDerlotinib/F BSV = 0.655
    etalvc ~ 0.0473 # Kim 2017 Table 3, V1,erlotinib/F BSV = 0.0473
    etalvp ~ 0.554 # Kim 2017 Table 3, V2,erlotinib/F BSV = 0.554
    etalcl_osi420_ctl ~ 0.174 # Kim 2017 Table 3, CLOSI420,con/F BSV = 0.174
    etalcl_osi420_hyt ~ 0.122 # Kim 2017 Table 3, CLOSI420,HYT/F BSV = 0.122
    etalq_osi420 ~ 0.0598 # Kim 2017 Table 3, CLDOSI420/F BSV = 0.0598
    etalvc_osi420 ~ 0.316 # Kim 2017 Table 3, V1,OSI420/F BSV = 0.316
    etalvp_osi420 ~ 0.047 # Kim 2017 Table 3, V2,OSI420/F BSV = 0.047
    etalcl_osi413_ctl ~ 0.257 # Kim 2017 Table 3, CLOSI413,con/F BSV = 0.257
    etalcl_osi413_hyt ~ 0.163 # Kim 2017 Table 3, CLOSI413,HYT/F BSV = 0.163
    etalq_osi413 ~ 0.0244 # Kim 2017 Table 3, CLDOSI413/F BSV = 0.0244
    etalvc_osi413 ~ 0.359 # Kim 2017 Table 3, V1,OSI413/F BSV = 0.359
    etalvp_osi413 ~ 0.0394 # Kim 2017 Table 3, V2,OSI413/F BSV = 0.0394

    # ---- Residual unexplained variability ----
    # Kim 2017 does not report a residual-error model form or magnitudes for
    # erlotinib or either metabolite (Table 3 lists only structural
    # parameters and their BSV). A proportional residual is carried as
    # fixed(0) for each analyte so the output structure is preserved without
    # inventing magnitudes -- see vignette Errata.
    propSd <- fixed(0)
    label("Erlotinib proportional residual SD; not published (unitless)") # Kim 2017: residual-error magnitudes not reported
    propSd_osi420 <- fixed(0)
    label("OSI-420 proportional residual SD; not published (unitless)") # Kim 2017: residual-error magnitudes not reported
    propSd_osi413 <- fixed(0)
    label("OSI-413 proportional residual SD; not published (unitless)") # Kim 2017: residual-error magnitudes not reported
  })

  model({
    # 1. Arm-specific metabolite systemic clearances. CONMED_HYT switches
    # between the control and HYT-pretreated estimates of Kim 2017 Table 3.
    # Each individual log-clearance is formed on its own simple line so
    # rxode2 recognises the mu-referencing; the arm switch is applied
    # afterwards on the log scale.
    ilcl_osi420_ctl <- lcl_osi420_ctl + etalcl_osi420_ctl
    ilcl_osi420_hyt <- lcl_osi420_hyt + etalcl_osi420_hyt
    ilcl_osi413_ctl <- lcl_osi413_ctl + etalcl_osi413_ctl
    ilcl_osi413_hyt <- lcl_osi413_hyt + etalcl_osi413_hyt

    cl_osi420 <- exp(ilcl_osi420_ctl * (1 - CONMED_HYT) + ilcl_osi420_hyt * CONMED_HYT)
    cl_osi413 <- exp(ilcl_osi413_ctl * (1 - CONMED_HYT) + ilcl_osi413_hyt * CONMED_HYT)

    # 2. Shared parameters.
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag + etaltlag)
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    fmet <- fm
    q_osi420 <- exp(lq_osi420 + etalq_osi420)
    vc_osi420 <- exp(lvc_osi420 + etalvc_osi420)
    vp_osi420 <- exp(lvp_osi420 + etalvp_osi420)
    q_osi413 <- exp(lq_osi413 + etalq_osi413)
    vc_osi413 <- exp(lvc_osi413 + etalvc_osi413)
    vp_osi413 <- exp(lvp_osi413 + etalvp_osi413)

    # 3. Concentrations entering the clearance-parameterised ODEs
    # (Kim 2017 equations 2-7 are written in terms of C1 and C2).
    Cc <- central / vc
    Cp <- peripheral1 / vp
    Cc_osi420 <- central_osi420 / vc_osi420
    Cp_osi420 <- peripheral1_osi420 / vp_osi420
    Cc_osi413 <- central_osi413 / vc_osi413
    Cp_osi413 <- peripheral1_osi413 / vp_osi413

    # 4. ODE system, Kim 2017 Section 4.5 equations 1-7 with Figure 3.
    # Eq 1: erlotinib absorption site.
    d/dt(depot) <- -ka * depot
    # Eq 2: erlotinib central. The full CLerlotinib is removed here; Figure 3
    # routes CLerlotinib*Fmet to each metabolite below and the remaining
    # CLerlotinib*(1 - 2*Fmet) to non-metabolic elimination.
    d/dt(central) <- ka * depot - (cl + q) * Cc + q * Cp
    # Eq 3: erlotinib peripheral.
    d/dt(peripheral1) <- q * Cc - q * Cp
    # Eq 4: OSI-420 central, fed by CLerlotinib*Fmet from erlotinib central.
    d/dt(central_osi420) <- fmet * cl * Cc - (cl_osi420 + q_osi420) * Cc_osi420 +
      q_osi420 * Cp_osi420
    # Eq 5: OSI-420 peripheral.
    d/dt(peripheral1_osi420) <- q_osi420 * Cc_osi420 - q_osi420 * Cp_osi420
    # Eq 6: OSI-413 central, fed by CLerlotinib*Fmet from erlotinib central.
    d/dt(central_osi413) <- fmet * cl * Cc - (cl_osi413 + q_osi413) * Cc_osi413 +
      q_osi413 * Cp_osi413
    # Eq 7: OSI-413 peripheral.
    d/dt(peripheral1_osi413) <- q_osi413 * Cc_osi413 - q_osi413 * Cp_osi413

    # 5. Absorption lag on the oral erlotinib dose (Kim 2017 Section 4.5).
    alag(depot) <- tlag

    # 6. Observations. Kim 2017 reports no residual-error magnitudes; the
    # proportional SDs are fixed(0) (see ini()).
    Cc ~ prop(propSd)
    Cc_osi420 ~ prop(propSd_osi420)
    Cc_osi413 ~ prop(propSd_osi413)
  })
}
