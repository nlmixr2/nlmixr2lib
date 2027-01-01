Ouerdani_2025_ibrutinib <- function() {
  description <- paste(
    "Two-compartment population PK model for oral ibrutinib (sequential",
    "zero-order input into the depot over a duration D, then first-order",
    "absorption, after a lag time; allometric body weight on both volumes;",
    "fed/fasted and antacid effects on absorption) taken from Marostica 2015,",
    "coupled to a three-state covalent Bruton's tyrosine kinase (BTK) binding",
    "model: free BTK with zero-order synthesis and first-order degradation",
    "binds unbound ibrutinib reversibly (kon, koff) and the reversible complex",
    "is inactivated into a covalent complex (kinact) that is degraded at the",
    "free-BTK rate. The output is percent BTK occupancy in adults with",
    "chronic lymphocytic leukemia (Ouerdani 2025)."
  )
  reference <- paste(
    "Ouerdani A, Valenzuela B, Treijtel N, Haddish-Berhane N, Desphande S,",
    "Srinivasan S, Smith E, Perez Ruixo JJ. Evaluation of Bruton's Tyrosine",
    "Kinase (BTK) inhibition with alternative doses of ibrutinib in subjects",
    "with Chronic Lymphocytic Leukemia (CLL). Cancer Chemother Pharmacol.",
    "2025;95(1):38. doi:10.1007/s00280-025-04753-0.",
    "Population PK layer: Marostica E, Sukbuntherng J, Loury D, de Jong J,",
    "Woot de Trixhe X, Vermeulen A, De Nicolao G, O'Brien S, Byrd JC, Advani R,",
    "McGreivy J, Poggesi I. Population pharmacokinetic model of ibrutinib, a",
    "Bruton tyrosine kinase inhibitor, in patients with B cell malignancies.",
    "Cancer Chemother Pharmacol. 2015;75(1):111-121.",
    "doi:10.1007/s00280-014-2617-3 (parameter values as reprinted in",
    "Ouerdani 2025 Table 1)."
  )
  vignette <- "Ouerdani_2025_ibrutinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on the apparent central and peripheral volumes,",
        "(WT/80.4)^0.641 (Ouerdani 2025 Table 1 'WT_V' = 0.641; footnote",
        "'implemented as (WT/median body weight)power'; Methods: 80.4 kg is",
        "the 'median body weight of the data used to build the popPK model').",
        "'Allometric relationship was kept on volumes only', so CL/F and Q/F",
        "carry no weight effect."
      ),
      source_name = "WT"
    ),
    FED = list(
      description = "Fed-state dose-record indicator (1 = dosed with food)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (fed; the state Ouerdani 2025 Table 1 reports and simulates)",
      notes = paste(
        "Per-dose-record indicator acting on the zero-order input duration D.",
        "Ouerdani 2025 Methods: 'High-fat meal increased the duration of the",
        "zero-order absorption phase from 1.10 to 3.29 h'; Table 1 gives",
        "'D (h)' = 3.29, footnoted 'duration of zero-order input on fed",
        "conditions'. FED = 1 therefore uses D = 3.29 h and FED = 0 uses",
        "1.10 h. The general FED column is used rather than FED_HIGHFAT",
        "because the published model has a single fed level. All published",
        "simulations are fed (Methods: 'under fed condition and without",
        "coadministration of antacids'), so set FED = 1 to reproduce them."
      ),
      source_name = "fed / fasted condition"
    ),
    FASTED_STRICT = list(
      description = "Overnight-fast dose-record indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (moderate fast or fed)",
      notes = paste(
        "Per-dose-record indicator acting on relative bioavailability F1.",
        "Ouerdani 2025 Table 1 footnote defines F1 as 'relative",
        "bioavailability after a moderate fast or fed conditions' (= 1 FIX),",
        "and Methods states F1 'was estimated to be approximately 67% when the",
        "compound was given after an overnight fast'. FASTED_STRICT = 1 is the",
        "overnight-fast state (it implies FED = 0); FASTED_STRICT = 0 covers",
        "moderate fasting and fed dosing. The same decomposition is used for",
        "the Marostica-derived prandial factor in OlssonGisleskog_2025_ibrutinib."
      ),
      source_name = "overnight fast"
    ),
    CONMED_ANTACID = list(
      description = "Concomitant antacid coadministration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no antacid)",
      notes = paste(
        "Multiplies the zero-order input duration D by 1.61 (Ouerdani 2025",
        "Table 1 'Antiacids on D (factor)' = 1.61; Methods: 'Coadministration",
        "of antacids increased D by 61%'). Published simulations use no",
        "antacids (CONMED_ANTACID = 0)."
      ),
      source_name = "Antiacids"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ibrutinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ibrutinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ibrutinib", units = "mg", specimen = "plasma", verified = TRUE),
    target = list(analyte = "Bruton's tyrosine kinase, free", units = "nM", specimen = "blood cell", verified = TRUE),
    complex = list(
      analyte = "ibrutinib-BTK reversible (non-covalent) complex",
      units = "nM",
      specimen = "blood cell",
      verified = TRUE
    ),
    complex_covalent = list(
      analyte = "ibrutinib-BTK covalent (inactivated) complex",
      units = "nM",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 2L,
    age_range = "adults (not reported)",
    weight_range = "not reported; reference (median) body weight 80.4 kg",
    sex_female_pct = NA_real_,
    disease_state = "chronic lymphocytic leukemia and other B-cell malignancies",
    dose_range = paste(
      "Evaluation data: 80-1400 mg once daily (21 dose levels, 320 predose",
      "BTK occupancy observations); simulations: 1-1100 mg once daily for 7",
      "days and a 420 -> 280 -> 140 mg QD 28-day-cycle dose-reduction scheme"
    ),
    regions = "not reported",
    notes = paste(
      "Simulation-based paper: no parameter was estimated in Ouerdani 2025.",
      "The PK layer is the previously developed popPK model of Marostica 2015",
      "(reprinted in Ouerdani 2025 Table 1); kon and kinact come from Kaptein",
      "2018 (in vitro); BTK baseline, koff and the residual variance are 'data",
      "on file'. Predictive performance was checked against 320 predose BTK",
      "occupancy observations from the Phase 1/2 study PCYC-04753 and the",
      "Phase 2 study PCYC-1102 (Table 2; five tumour-type categories). The",
      "number of subjects and their demographics are not reported."
    )
  )

  ini({
    # Population PK (Marostica 2015, reprinted in Ouerdani 2025 Table 1). All
    # values are held fixed: Ouerdani 2025 simulates from them without
    # re-estimation.
    lcl <- fixed(log(1060)); label("Apparent clearance CL/F (L/h)") # Table 1 'CL/F (L/h)' = 1060
    lvc <- fixed(log(246)); label("Apparent central volume V2/F at 80.4 kg (L)") # Table 1 'V2/F (L)' = 246
    lq <- fixed(log(865)); label("Apparent intercompartmental clearance Q/F (L/h)") # Table 1 'Q/F (L/h)' = 865
    lvp <- fixed(log(9620)); label("Apparent peripheral volume V3/F at 80.4 kg (L)") # Table 1 'V3/F (L)' = 9620
    lka <- fixed(log(0.463)); label("First-order absorption rate constant ka (1/h)") # Table 1 'ka (h-1)' = 0.463
    ltlag <- fixed(log(0.283)); label("Absorption lag time Tlag (h)") # Table 1 'Tlag (h)' = 0.283
    ld1 <- fixed(log(3.29)); label("Duration of zero-order input into the depot D, fed (h)") # Table 1 'D (h)' = 3.29 ('duration of zero-order input on fed conditions')
    lfdepot <- fixed(log(1)); label("Relative bioavailability F1, moderate fast or fed (unitless)") # Table 1 'F1 for fed patients' = 1 FIX

    cov_fasted_d1 <- fixed(1.10 / 3.29); label("Ratio of the not-fed to the fed zero-order input duration (unitless)") # Methods 'High-fat meal increased the duration of the zero-order absorption phase from 1.10 to 3.29 h'
    cov_fasted_strict_fdepot <- fixed(0.67); label("Multiplicative effect of an overnight fast on F1 (unitless)") # Methods F1 'estimated to be approximately 67% when the compound was given after an overnight fast'
    cov_conmed_antacid_d1 <- fixed(1.61); label("Multiplicative effect of antacids on D (unitless)") # Table 1 'Antiacids on D (factor)' = 1.61
    cov_wt_vc <- fixed(0.641); label("Power exponent of body weight on V2/F and V3/F (unitless)") # Table 1 'WT_V' = 0.641, '(WT/median body weight)power', median 80.4 kg

    # Between-subject variability, exponential model ('IIV on all the PK
    # parameters, except on ka'); omega^2 = log(1 + CV^2).
    etalcl ~ fixed(log(1 + 0.219^2)) # Table 1 'CL/F' BSV 21.9 %CV
    etalvc ~ fixed(log(1 + 1.53^2)) # Table 1 'V2/F' BSV 153 %CV
    etalq ~ fixed(log(1 + 0.607^2)) # Table 1 'Q/F' BSV 60.7 %CV
    etalvp ~ fixed(log(1 + 0.473^2)) # Table 1 'V3/F' BSV 47.3 %CV
    etaltlag ~ fixed(log(1 + 0.278^2)) # Table 1 'Tlag' BSV 27.8 %CV
    etald1 ~ fixed(log(1 + 0.209^2)) # Table 1 'D' BSV 20.9 %CV
    etalfdepot ~ fixed(log(1 + 0.628^2)) # Table 1 'F1 for fed patients' BSV 62.8 %CV

    # Unbound fraction of ibrutinib in plasma
    fu <- fixed(0.03); label("Unbound fraction of ibrutinib in plasma (fraction)") # Table 1 'FU' = 3% (Methods: 'unbound fraction of 3%')

    # Free BTK dynamics (Ouerdani 2025 Table 1 and Eqs. 1-2)
    lrbase_target <- fixed(log(1.04)); label("Baseline free BTK concentration BTK0 (nM)") # Table 1 'BTKf0 (nM)' = 1.04 (data on file); Methods 'BTK0 was 1.04 nM'
    lkdeg <- fixed(log(log(2) / 60)); label("First-order BTK degradation rate constant, ln(2)/t1/2 with t1/2 = 60 h (1/h)") # Table 1 'BTKf_HL (h)' = 60; Eq. 1 kdeg = ln(2)/t1/2

    etalrbase_target ~ fixed(log(1 + 0.789^2)) # Table 1 'BTKf0' BSV 78.9 %CV (data on file)
    etalkdeg ~ fixed(log(1 + 0.25^2)) # Table 1 'BTKf_HL' BSV 25.0 %CV (on the half-life; the same log-normal variance on kdeg)

    # Ibrutinib-BTK covalent binding (Ouerdani 2025 Table 1 and Eqs. 6-8)
    lkon <- fixed(log(1.72)); label("Ibrutinib-BTK association rate constant kon (1/nM/h)") # Table 1 'kon (1/nM/h)' = 1.72 +/- 0.60 (Kaptein 2018; kon approximated by kinact/KI)
    lkoff <- fixed(log(0.205)); label("Ibrutinib-BTK dissociation rate constant koff (1/h)") # Table 1 'koff (1/h)' = 0.205 (data on file)
    lkinact <- fixed(log(95.76)); label("First-order covalent inactivation rate constant kinact (1/h)") # Table 1 'kinact (1/h)' = 95.76 +/- 88.56 (Kaptein 2018)

    # Residual error on BTK occupancy, percent scale
    addSd_ro <- fixed(sqrt(27.1)); label("Additive residual SD on BTK occupancy (%)") # Table 1 'RUV' = 27.1 'expressed as variance'; Eq. 9 epsilon variance 27.1 (data on file)
  })

  model({
    # Individual PK parameters (exponential IIV; WT centred on 80.4 kg)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc) * (WT / 80.4)^cov_wt_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp) * (WT / 80.4)^cov_wt_vc
    ka <- exp(lka)
    tlag <- exp(ltlag + etaltlag)
    d1 <- exp(ld1 + etald1) * cov_fasted_d1^(1 - FED) * cov_conmed_antacid_d1^CONMED_ANTACID
    fdepot <- exp(lfdepot + etalfdepot) * cov_fasted_strict_fdepot^FASTED_STRICT

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Free BTK turnover: ksyn = BTK0 * kdeg (Eq. 2); the covalent complex is
    # degraded at the free-BTK rate (kdegc = kdeg), so total BTK stays at BTK0.
    rbase_target <- exp(lrbase_target + etalrbase_target)
    kdeg <- exp(lkdeg + etalkdeg)
    ksyn <- rbase_target * kdeg
    kon <- exp(lkon)
    koff <- exp(lkoff)
    kinact <- exp(lkinact)

    # Total plasma ibrutinib (mg/L x 1000 = ng/mL) and unbound concentration
    # in nM: C2 = 1000 * fu * (A2/V2) / MW with A2/V2 in ug/L and the
    # molecular weight 440.5 g/mol (Ouerdani 2025 equation following Eq. 8).
    Cc <- 1000 * central / vc
    Cc_unbound <- fu * Cc
    Cc_unbound_nM <- 1000 * Cc_unbound / 440.5

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(target) <- ksyn - kon * target * Cc_unbound_nM + koff * complex - kdeg * target
    d/dt(complex) <- kon * target * Cc_unbound_nM - koff * complex - kinact * complex
    d/dt(complex_covalent) <- kinact * complex - kdeg * complex_covalent

    target(0) <- rbase_target
    f(depot) <- fdepot
    alag(depot) <- tlag
    dur(depot) <- d1

    # Percent BTK occupancy (Eq. 9, on the 0-100 scale of the residual variance)
    ro <- 100 * (complex + complex_covalent) / (target + complex + complex_covalent)
    ro ~ add(addSd_ro)
  })
}
