Tucker_2018_rifampicin_brain <- function() {
  description <- paste(
    "Preclinical (rabbit, New Zealand White), allometrically",
    "standardized to 70 kg and scaled to children.",
    "Semimechanistic plasma PK + brain-biodistribution model for",
    "11C-rifampin (and therapeutic rifampin) in tuberculous",
    "meningitis (Tucker 2018), fit to serial dynamic 11C-rifampin",
    "PET of infected rabbit brain lesions (BL) and contralateral",
    "unaffected brain (UB) plus plasma. The plasma layer is the",
    "one-compartment semi-mechanistic enzyme-turnover autoinduction",
    "model inherited from Smythe 2012 (MTT, N, Emax/Smax, EC50/SC50,",
    "kENZ fixed from that work; CL fixed and V re-estimated on the",
    "rabbit IV data) -- see modellib('Smythe_2012_rifampicin').",
    "Two perfusion-limited brain compartments (brain_lesion,",
    "brain_unaffected) each receive only the unbound plasma fraction",
    "(fu = 0.25 FIX) scaled by a penetration/partition coefficient",
    "kp_brain and equilibrate with plasma through the distribution",
    "clearance Q; their fixed unit volumes (VUB = VBL = 1) make each",
    "compartment hold its concentration directly. Brain penetration",
    "falls after 2 weeks of treatment, encoded as two stratum-",
    "suffixed coefficients lkp_brain_week0 (start of treatment) and",
    "lkp_brain_week2 (>= 2 weeks on treatment) selected inline by the",
    "elapsed-treatment clock T_FIRSTDOSE at a 2-week (336 h) cut.",
    "IIV is on CL and V; residual error is proportional per output",
    "(plasma, BL, UB). Supports the paper's pediatric intralesional",
    "exposure projections (allometric scaling on CL/V/Q to 70 kg)."
  )
  reference <- paste(
    "Tucker EW, Guglieri-Lopez B, Ordonez AA, Ritchie B, Klunk MH,",
    "Sharma R, Chang YS, Sanchez-Bautista J, Frey S, Lodge MA,",
    "Rowe SP, Holt DP, Gobburu JVS, Peloquin CA, Mathews WB,",
    "Dannals RF, Pardo CA, Kannan S, Ivaturi VD, Jain SK.",
    "Noninvasive 11C-rifampin positron emission tomography reveals",
    "drug biodistribution in tuberculous meningitis.",
    "Sci Transl Med. 2018;10(470):eaau0965.",
    "doi:10.1126/scitranslmed.aau0965.",
    sep = " "
  )
  vignette <- "Tucker_2018_rifampicin_brain"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Issue #482: what each ODE state holds, its amount units, its matrix.
  # The two brain states hold CONCENTRATION directly: Table S5 fixes both
  # brain compartment volumes to 1 (VUB = VBL = 1 FIX), a normalization that
  # makes the compartment value equal its concentration (see model()).
  compartmentData <- list(
    depot = list(analyte = "Rifampin", units = "mg", specimen = "administration site", verified = FALSE),
    transit1 = list(analyte = "Rifampin", units = "mg", specimen = "administration site", verified = FALSE),
    central = list(analyte = "Rifampin / 11C-rifampin", units = "mg", specimen = "plasma", verified = FALSE),
    enz_pool = list(
      analyte = "Enzyme (unitary-baseline)",
      units = "fraction",
      specimen = "not applicable",
      verified = FALSE
    ),
    brain_unaffected = list(analyte = "11C-rifampin / rifampin", units = "mg/L", specimen = "tissue", verified = FALSE),
    brain_lesion = list(analyte = "11C-rifampin / rifampin", units = "mg/L", specimen = "tissue", verified = FALSE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight, used for allometric standardization to 70 kg.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "All Table S5 parameters are reported standardized to 70 kg; the",
        "rabbit fits and human/pediatric projections use allometric scaling",
        "CL, Q proportional to (WT/70)^0.75 and V to (WT/70)^1. The paper",
        "inherits the plasma-PK scaling from the oral rifampin model of",
        "ref 12 (Smythe 2012, which used Anderson-Holford normal-fat-mass",
        "scaling); the brain paper restates it only as 'allometric scaling",
        "of CL/F and V/F', so the standard 0.75 / 1 weight exponents are",
        "used here. Pediatric projections (Table S6) were for 2-year-old",
        "children weighing 15 kg. Default WT = 70 reproduces the Table S5",
        "standardized values exactly."
      ),
      source_name = "WT"
    ),
    T_FIRSTDOSE = list(
      description = paste(
        "Elapsed time since initiation of antituberculosis treatment,",
        "used only to select the treatment-phase penetration coefficient",
        "at a 2-week cut (336 h)."
      ),
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplement: 'two different PC were estimated: PC0 ... at the start",
        "of treatment (week 0) and PC>=2 ... at 2 weeks after treatment",
        "initiation and onwards.' Here T_FIRSTDOSE is the per-session",
        "treatment clock (0 for a week-0 PET session, >= 336 h for a session",
        "at or beyond 2 weeks); model() applies kp_brain = kp_brain_week0",
        "when T_FIRSTDOSE < 336 and kp_brain_week2 when T_FIRSTDOSE >= 336.",
        "It is distinct from the within-session solver time that drives the",
        "fresh 11C-rifampin / rifampin dose; set it as a constant covariate",
        "column per simulated PET session."
      ),
      source_name = "T_FIRSTDOSE"
    )
  )

  population <- list(
    species = "rabbit (New Zealand White) with experimental tuberculous meningitis; allometrically scaled to human/pediatric",
    n_subjects = 9L,
    n_studies = 1L,
    disease_state = paste(
      "Rabbits with Mycobacterium tuberculosis-induced tuberculous",
      "meningitis imaged by serial dynamic 11C-rifampin PET over 6 weeks",
      "of multidrug treatment; infected brain lesions (BL) and contralateral",
      "unaffected brain (UB) sampled by volume-of-interest analysis and",
      "confirmed postmortem by mass spectrometry. One first-in-human",
      "11C-rifampin PET was performed in a patient with TBM."
    ),
    dose_range = paste(
      "Rabbit: 30 mg/kg rifampin by 30-min intravenous infusion (therapeutic",
      "dose) plus a microdose of 11C-rifampin for PET. Pediatric projections:",
      "600-900 mg oral rifampin (assumed 50% bioavailability) in 2-11 year",
      "old children."
    ),
    notes = paste(
      "Brain/plasma AUC0-30 penetration fell from ~32% (BL) / ~29% (UB) at",
      "week 0 to ~11% / ~9% at 2 weeks of treatment (main text; figs S3/S6).",
      "Plasma-PK structural parameters inherited from Smythe 2012 (ref 12);",
      "brain-distribution parameters (Q, PC0, PC>=2) and their IIV estimated",
      "on the rabbit PET data. Parameter estimates and 1000-run bootstrap CIs",
      "from Table S5; pediatric projections from Table S6."
    )
  )

  ini({
    # =========================================================================
    # Plasma layer -- one-compartment enzyme-turnover autoinduction model
    # inherited from Smythe 2012 (ref 12). Time unit HOURS; CL/Q in L/h, V in
    # L, concentrations in mg/L. Table S5 reports CL, Q in mL/min/70kg and V in
    # mL/70kg; converted here: 167 mL/min = 10.02 L/h, 39500 mL = 39.5 L,
    # 1920 mL/min = 115.2 L/h, 70.5 ng/mL = 0.0705 mg/L, 6.2e-5/min = 0.00372/h.
    # =========================================================================
    lcl <- fixed(log(10.02)) ; label("Plasma clearance CL, standardized to 70 kg (L/h)") # Table S5: CL = 167 mL/min 70kg FIX (from ref 12) = 10.02 L/h
    lvc <- fixed(log(39.5)) ; label("Plasma volume of distribution V, standardized to 70 kg (L)") # Table S5: V = 39500 mL 70kg FIX (re-estimated on rabbit IV data) = 39.5 L
    lq <- log(115.2) ; label("Plasma-to-brain distribution clearance Q, standardized to 70 kg (L/h)") # Table S5: Q = 1920 mL/min 70kg (RSE 13%) = 115.2 L/h

    # --- Transit absorption (oral route; inherited, fixed from ref 12) -------
    lmtt <- fixed(log(0.713)) ; label("Mean transit time MTT (h)") # Table S3 / ref 12: MTT = 0.713 h (oral absorption; unused for IV dosing)
    ntr <- fixed(1) ; label("Number of transit compartments N (unitless)") # ref 12: N = 1 FIX

    # --- Autoinduction enzyme pool (inherited, fixed from ref 12) ------------
    lemax <- fixed(log(1.04)) ; label("Maximal fractional increase in enzyme production rate Smax (unitless)") # Table S5: Smax = 1.04 FIX (from ref 12)
    lec50 <- fixed(log(0.0705)) ; label("Plasma concentration at half Smax, SC50 (mg/L)") # Table S5: SC50 = 70.5 ng/mL FIX (from ref 12) = 0.0705 mg/L
    lkenz <- fixed(log(0.00372)) ; label("First-order enzyme-pool degradation rate constant kENZ (1/h)") # Table S5: kENZ = 0.000062/min FIX (from ref 12) = 0.00372/h
    lfdepot <- fixed(log(1)) ; label("Oral bioavailability F; 1 because CL and V are F-relative (fraction)") # IV infusion in rabbits bypasses F; pediatric oral projection assumes F = 0.5 (Table S6)

    # =========================================================================
    # Brain biodistribution layer (the novel contribution; Table S5).
    # fu is the unbound plasma fraction that reaches brain tissue; kp_brain is
    # the penetration/partition coefficient scaling that unbound influx, so the
    # equilibrium tissue:plasma ratio is fu * kp_brain. Two phase-specific
    # coefficients capture the drop in penetration after 2 weeks of treatment.
    # =========================================================================
    fu <- fixed(0.25) ; label("Unbound fraction of rifampin in plasma available to penetrate brain (fraction)") # Supplement: 0.25 FIX (ref 35)
    lkp_brain_week0 <- log(1.55) ; label("Brain penetration/partition coefficient at treatment start, week 0 (unitless)") # Table S5: PC0 = 1.55 (RSE 8%, bootstrap 1.31-1.89)
    lkp_brain_week2 <- log(0.71) ; label("Brain penetration/partition coefficient at or beyond 2 weeks of treatment (unitless)") # Table S5: PC>=2 = 0.71 (RSE 15%, bootstrap 0.43-0.90)

    # =========================================================================
    # IIV -- log-normal; omega^2 = log(1 + CV^2). CL and V typical values are
    # fixed (inherited / re-estimated) but their IIV was estimated on the
    # rabbit data.
    # =========================================================================
    etalcl ~ log(1 + 1.77^2) # Table S5: IIV on CL = 177% CV (RSE 25%); omega^2 = log(1 + 1.77^2) = 1.419
    etalvc ~ log(1 + 1.32^2) # Table S5: IIV on V = 132% CV (RSE 33%); omega^2 = log(1 + 1.32^2) = 1.009

    # =========================================================================
    # Residual error -- one proportional term per output (Table S5).
    # =========================================================================
    propSd <- 0.54 ; label("Proportional residual error, plasma (fraction)") # Table S5: plasma proportional error = 54% CV
    propSd_Cbrain_lesion <- 0.37 ; label("Proportional residual error, brain lesion (fraction)") # Table S5: brain lesion proportional error = 37% CV
    propSd_Cbrain_unaffected <- 0.33 ; label("Proportional residual error, unaffected brain (fraction)") # Table S5: unaffected brain proportional error = 33% CV
  })

  model({
    # --- Allometric standardization to 70 kg (default WT = 70 -> no effect) --
    cl_base <- exp(lcl + etalcl) * (WT / 70)^0.75
    vc <- exp(lvc + etalvc) * (WT / 70)^1.0
    q <- exp(lq) * (WT / 70)^0.75

    # --- Autoinduction / absorption individual parameters --------------------
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    kenz <- exp(lkenz)
    mtt <- exp(lmtt)
    nn <- ntr
    ktr <- (nn + 1) / mtt

    # --- Treatment-phase penetration coefficient -----------------------------
    # PC0 at the start of treatment (week 0), PC>=2 at or beyond 2 weeks
    # (supplement). The 2-week cut is 336 h of elapsed treatment time.
    kp_brain <- exp(lkp_brain_week0) * (T_FIRSTDOSE < 336) +
      exp(lkp_brain_week2) * (T_FIRSTDOSE >= 336)

    # --- Plasma concentration and effective (autoinduced) clearance ----------
    Cc <- central / vc
    cl <- cl_base * enz_pool

    # --- Brain compartment concentrations ------------------------------------
    # VUB = VBL = 1 FIX (Table S5): each brain state holds its concentration
    # directly, so the efflux rate constant is q / 1 = q.
    Cbrain_unaffected <- brain_unaffected
    Cbrain_lesion <- brain_lesion

    # --- ODE system ----------------------------------------------------------
    # Plasma: oral transit chain -> central, with concentration-driven
    # autoinduction of the enzyme pool (pool starts at unity; effective
    # clearance = cl_base * enz_pool). IV doses enter central directly.
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(central) <- ktr * transit1 - cl * Cc
    d/dt(enz_pool) <- kenz * (1 + emax * Cc / (ec50 + Cc)) - kenz * enz_pool
    enz_pool(0) <- 1.0

    # Perfusion-limited brain distribution. Only the unbound plasma fraction
    # (fu * Cc) penetrates, scaled by kp_brain; the same receiving volume
    # appears in the influx and efflux so the pseudo-equilibrium tissue:plasma
    # ratio is fu * kp_brain (the paper's reported brain/plasma AUC ratio).
    # The supplement prints the influx denominator as the plasma V, which
    # cannot reproduce the paper's own ~0.3-0.4 AUC ratios (it gives ~1e-5);
    # the perfusion form with the receiving volume does -- see the vignette.
    d/dt(brain_unaffected) <-
      q * (kp_brain * fu * Cc - Cbrain_unaffected)
    d/dt(brain_lesion) <-
      q * (kp_brain * fu * Cc - Cbrain_lesion)

    # --- Bioavailability (oral route only) -----------------------------------
    f(depot) <- exp(lfdepot)

    # --- Observations: plasma + two brain outputs, proportional error each ---
    Cc ~ prop(propSd)
    Cbrain_lesion ~ prop(propSd_Cbrain_lesion)
    Cbrain_unaffected ~ prop(propSd_Cbrain_unaffected)
  })
}
