Fukamatsu_2026_warfarin_diphacinone_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (rat, bat). Fukamatsu 2026 integrated ODE-based",
    "pharmacokinetic-pharmacodynamic model of the anticoagulant response to",
    "the first-generation anticoagulant rodenticides warfarin and diphacinone,",
    "built to compare interspecies sensitivity across Sprague-Dawley rats,",
    "FGAR-sensitive and FGAR-resistant black rats and the Egyptian rousette",
    "bat. Three coupled layers: (i) a two-compartment drug-disposition model",
    "with first-order oral absorption into a central compartment and a",
    "well-stirred hepatic compartment that carries both the hepatic metabolic",
    "clearance and the VKOR-inhibiting drug exposure; (ii) a turnover model of",
    "vitamin K epoxide reductase activity (VKORa) whose loss is driven by",
    "hepatic drug concentration through a Hill-type inhibition term; and (iii)",
    "a VKORa-dependent coagulation-factor pool (Cf) converted to prothrombin",
    "time international normalized ratio (PT-INR) by a steep nonlinear Emax",
    "observation. Drug disposition is tracked in molar units (nmol / nM), so",
    "hepatic concentration is directly comparable to the nM IC50; the dose",
    "amount is dose x body weight / molecular weight (see the vignette). The",
    "default parameter set reproduces the Sprague-Dawley-rat warfarin baseline",
    "fit (Vh, CLh from Table 4; IC50 from Table 2); the vignette reparameterizes",
    "it for every species-compound combination. Deterministic: the source",
    "calibrates by grid search against group-level time courses and reports no",
    "between-subject or residual-error variability.",
    sep = " "
  )
  reference <- paste(
    "Fukamatsu M, Miyamae M, Kamata R, Takeda K (2026). An ordinary",
    "differential equation-based integrated pharmacokinetic-pharmacodynamic",
    "model for predicting anticoagulant responses to warfarin and diphacinone",
    "across rodent and bat species. J Vet Med Sci 88(7):1072-1085.",
    "doi:10.1292/jvms.26-0177. PMID: 42178279. PMCID: PMC13370085.",
    "Structural parameters from Table 1; species-specific IC50 from Table 2;",
    "grid-search-optimized hepatic Vh and CLh from Table 4; model equations",
    "from Equations 1-6.",
    sep = " "
  )
  vignette <- "Fukamatsu_2026_warfarin_diphacinone_qsp"

  # Drug disposition uses canonical compartment roles (depot = oral dosing
  # site; central = systemic; liver = hepatic). Unlike the usual amount
  # formulation, central and liver hold drug CONCENTRATIONS (nM): the source
  # writes Equations 2-3 directly in concentration, so d/dt(central) and
  # d/dt(liver) are concentration ODEs and Cc <- central with no /vc. VKORa
  # and Cf are paper-mechanistic PD states with no canonical role.
  paper_specific_compartments <- c("vkora", "cf")
  paper_specific_parameters <- c("ptinr_base")

  units <- list(
    time = "h",
    dosing = "nmol (initial drug amount Ac0 = dose[mg/kg] * body weight[kg] / molecular weight[g/mol] * 1e6; see the vignette)",
    concentration = "nM (drug: central, liver) and ug/mL (coagulation factor Cf); PT-INR and VKORa are unitless"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "anticoagulant rodenticide (warfarin or diphacinone)",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "anticoagulant rodenticide",
      units = "nM",
      specimen = "plasma",
      verified = TRUE
    ),
    liver = list(
      analyte = "anticoagulant rodenticide",
      units = "nM",
      specimen = "tissue",
      verified = TRUE
    ),
    vkora = list(
      analyte = "vitamin K epoxide reductase activity (fraction of baseline)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    cf = list(
      analyte = "vitamin K-dependent coagulation factor pool",
      units = "ug/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = paste(
      "rat (Sprague-Dawley; black rat Rattus rattus, FGAR-sensitive and",
      "FGAR-resistant colonies) and Egyptian rousette bat (Rousettus",
      "aegyptiacus)",
      sep = " "
    ),
    n_subjects = NA_integer_,
    n_studies = 4L,
    disease_state = "none (toxicology / wildlife risk assessment)",
    dose_range = paste(
      "Single oral doses from the four source studies: diphacinone 0.5 mg/kg",
      "(black rats, Study I) and 4 mg/kg (SD rat and bat, Study II); warfarin",
      "2 mg/kg (SD rat and bat, Study II) and 10 mg/kg oral or IV (black rats,",
      "Study III). VKOR inhibition assays provided the in vitro IC50 values.",
      sep = " "
    ),
    notes = paste(
      "Group-level time courses aggregated from four previously published",
      "studies (Studies I-IV, references 23-26); no individual-level data, so",
      "n_subjects is not reported. Approximate body weights: SD rat ~195 g",
      "(warfarin), FGAR-sensitive black rat 134 g, FGAR-resistant black rat",
      "113-129 g, Egyptian rousette bat 124 g. PT-INR observations were",
      "right-censored at 8 (CoaguChek XS upper measurement limit), so the",
      "model's simulated peaks above 8 are mechanistic extrapolations not",
      "directly validated by the source data.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # All parameters are FIXED point values: Fukamatsu 2026 calibrates the two
    # adjustable hepatic parameters (Vh, CLh) by grid search and assigns every
    # other value from Table 1 (physiological baseline), Table 2 (species IC50)
    # or the literature. There is no between-subject or residual-error model.
    # Time is in HOURS. Structural drug-disposition parameters are carried on
    # the log scale (nlmixr2lib convention); mechanistic / PD constants are on
    # their natural scale.
    #
    # DEFAULT PARAMETERISATION = Sprague-Dawley rat, warfarin, baseline fit
    # (Table 4 Vh = 0.40, CLh = 0.01; Table 2 IC50 = 262 nM). The vignette
    # swaps Vh, CLh and IC50 (and the dose, body weight and molecular weight)
    # for every other species-compound combination.
    # =====================================================================

    # --- Drug disposition (Table 1; Vh, CLh default = SD-rat warfarin Table 4)
    lcl  <- fixed(log(0.005)) ; label("Total body clearance (L/h)")          # Table 1 CL = 0.005 L/hr
    lvc  <- fixed(log(0.05))  ; label("Central volume of distribution (L)")   # Table 1 Vc = 0.05 L
    lka  <- fixed(log(0.50))  ; label("First-order absorption rate constant (1/h)") # Table 1 ka = 0.50 1/hr
    lq_liver  <- fixed(log(0.50))  ; label("Hepatic blood flow (L/h)")            # Table 1 Qh = 0.50 L/hr
    lv_liver  <- fixed(log(0.40))  ; label("Hepatic distribution volume (L)")      # Table 4 Vh = 0.40 L (warfarin, SD rat; grid-search optimized)
    lcl_hepatic <- fixed(log(0.01))  ; label("Hepatic clearance (L/h)")             # Table 4 CLh = 0.01 L/hr (warfarin, SD rat; grid-search optimized)

    # --- VKOR turnover and Hill-type inhibition by hepatic drug concentration
    ksyn <- fixed(0.10)   ; label("VKOR activity synthesis rate constant (1/h)")   # Table 1 ksyn = 0.10 1/hr
    kdeg <- fixed(0.05)   ; label("VKOR activity degradation rate constant (1/h)") # Table 1 kdeg = 0.05 1/hr
    ic50 <- fixed(262)    ; label("Hepatic drug concentration inhibiting 50% of VKOR activity (nM)") # Table 2 IC50 = 262 nM (warfarin, SD rat)
    hill <- fixed(1.0)    ; label("Hill coefficient for VKOR inhibition (unitless)") # Table 1 'gamma' = 1.00

    # --- Coagulation-factor pool (synthesized in proportion to VKOR activity)
    c0_coagulation_factor      <- fixed(100) ; label("Baseline coagulation factor concentration (ug/mL)") # Table 1 Cf0 = 100.00 ug/mL
    thalf_cf <- fixed(8)   ; label("Physiological half-life of coagulation factors (h)") # Table 1 t_half_f = 8.00 hr; ksyn_f = kdeg_f = ln2 / t_half_f

    # --- PT-INR observation (nonlinear Emax on the depleted coagulation pool)
    emax       <- fixed(10.0) ; label("Maximum increase in PT-INR (unitless)")                    # Table 1 Emax = 10.00
    ec50       <- fixed(80.0) ; label("Coagulation factor concentration at 50% of max PT-INR effect (ug/mL)") # Table 1 EC50 = 80.00 ug/mL
    hill_ptinr <- fixed(15.0) ; label("Hill coefficient for the PT-INR response (unitless)")      # Table 1 'gamma_PT_INR' = 15.00
    ptinr_base <- fixed(1.0)  ; label("Baseline PT-INR (unitless)")                               # Table 1 PT_INRbase = 1.00
  })

  model({
    # --- Back-transform structural drug-disposition parameters ----------
    cl  <- exp(lcl)
    vc  <- exp(lvc)
    ka  <- exp(lka)
    q_liver  <- exp(lq_liver)
    v_liver  <- exp(lv_liver)
    cl_hepatic <- exp(lcl_hepatic)

    # Coagulation-factor synthesis and degradation rate constants share the
    # physiological half-life: ksyn_f = kdeg_f = ln2 / t_half_f (Table 1).
    ksyn_cf <- log(2) / thalf_cf
    kdeg_cf <- log(2) / thalf_cf

    # --- PK: two-compartment disposition, concentration states (Eq. 1-3) ---
    # depot holds a molar AMOUNT (nmol); central and liver hold drug
    # CONCENTRATIONS (nM). The hepatic compartment is well-stirred: inflow
    # qh * central, outflow qh * liver (back to central) plus clh * liver
    # (metabolism); the central compartment also loses cl * central.
    d/dt(depot)   <- -ka * depot                                             # Eq. 1
    d/dt(central) <- ka * depot / vc - (q_liver / vc + cl / vc) * central +
      q_liver / vc * liver                                                        # Eq. 2
    d/dt(liver)   <- q_liver / v_liver * central - (q_liver / v_liver + cl_hepatic / v_liver) * liver        # Eq. 3

    # --- PD: VKOR activity turnover with Hill-type inhibition (Eq. 4) -------
    # Drug-free steady state is vkora = 1; hepatic drug drives the loss term.
    d/dt(vkora) <- ksyn * (1 - vkora) -
      kdeg * vkora * (liver^hill / (ic50^hill + liver^hill))                 # Eq. 4

    # --- PD: coagulation-factor pool, synthesized in proportion to VKORa ----
    # Drug-free steady state is cf = cf0 (ksyn_cf = kdeg_cf).
    d/dt(cf) <- ksyn_cf * vkora * c0_coagulation_factor - kdeg_cf * cf                         # Eq. 5

    vkora(0) <- 1
    cf(0)    <- c0_coagulation_factor

    # --- Observations ------------------------------------------------------
    # Drug central concentration (nM) and the PT-INR response (Eq. 6): PT-INR
    # rises as the coagulation pool is depleted below EC50.
    Cc <- central
    PT_INR <- ptinr_base +
      emax * (1 - cf^hill_ptinr / (ec50^hill_ptinr + cf^hill_ptinr))        # Eq. 6

    # No residual-error model: Fukamatsu 2026 calibrates by grid search
    # against group-level PT-INR time courses and reports no between-subject
    # or residual variability.
  })
}
