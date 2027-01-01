Muliaditan_2022_mab_tmdd_qss <- function() {
  description <- "Early-discovery target-engagement framework for a monoclonal antibody (mAb) against a soluble plasma target (Muliaditan 2022): a two-compartment mAb PK model with quasi-steady-state (QSS) target-mediated drug disposition and intravenous or subcutaneous dosing, in which the target's baseline plasma concentration is predicted from its PaxDb mass-spectrometric abundance (TARGET_PPM, sigmoidal ppm-to-molarity calibration, Eq. 2 / Table 1) and its turnover from its molecular weight (TARGET_MW, glomerular-sieving plus macropinocytosis elimination, Eqs. 6-9). The mAb disposition and absorption parameters are generic human typical values (per kg, Table S1); the antibody affinity is the hypothetical 100 pM of the paper's C5 and PCSK9 examples. All amounts are per kg body weight; concentrations are nmol/L."
  reference <- "Muliaditan M, Sepp A. Application of quantitative protein mass spectrometric data in the early predictive analysis of target engagement by monoclonal antibodies. Clin Transl Sci. 2022;15(7):1634-1643. doi:10.1111/cts.13278"
  vignette <- "Muliaditan_2022_mab_target_engagement"
  units <- list(time = "h", dosing = "mg/kg", concentration = "nmol/L")

  compartmentData <- list(
    depot = list(
      analyte = "monoclonal antibody (generic), free",
      units = "nmol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "monoclonal antibody (generic), total (free plus target-bound)",
      units = "nmol/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "monoclonal antibody (generic), free",
      units = "nmol/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    total_target = list(
      analyte = "soluble target protein, total (free plus antibody-bound), e.g. complement C5 or PCSK9",
      units = "nmol/L",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    TARGET_PPM = list(
      description = "Plasma abundance of the soluble target protein from quantitative mass spectrometry, in parts per million of total plasma protein (PaxDb integrated human plasma data set)",
      units = "ppm",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed property of the target, not of a subject. Drives the predicted baseline total-target concentration through the sigmoidal calibration of Eq. 2 (Table 1). Paper examples: complement C5 867 ppm, PCSK9 25.1 ppm (Supplement 2). Source: PaxDb (Wang et al.).",
      source_name = "ppm"
    ),
    TARGET_MW = list(
      description = "Molecular weight of the circulating soluble target protein, including dimerisation and glycosylation where known",
      units = "kDa",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed property of the target. Drives the target's elimination (degradation) rate constant through the hydrodynamic-radius and glomerular-sieving relations of Eqs. 6-8. Paper examples: C5 190 kDa, PCSK9 74 kDa.",
      source_name = "MW"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "No clinical study population. The ppm-to-molarity calibration (Eq. 2) was fitted to 555 plasma concentrations of 274 secreted human plasma proteins (PaxDb ppm versus immunochemical / mass-spectrometric molar concentrations from four public data sets); the turnover relation (Eqs. 6-9) was checked against literature half-lives of human plasma proteins; the mAb PK parameters are generic human typical values.",
    dose_range = "Simulated 1-30 mg/kg intravenous (1-h infusion; anti-C5 example) and 0.1-6 mg/kg subcutaneous (anti-PCSK9 example) every 7, 14 or 28 days (Figure 5).",
    n_observations = "Calibration data: 555 concentrations from 274 secreted proteins (training); the remaining non-intracellular plasma proteins of the 2457-protein data set were used for external validation (Supplement 2).",
    notes = "A translational / early-discovery simulation framework rather than a fit to patient data. Body weight enters only through the per-kg dosing and per-kg PK parameters."
  )

  paper_specific_parameters <- c("base_ppm", "maxdv_ppm", "ppm50")

  ini({
    # ----- Sigmoidal ppm-to-molarity calibration (Eq. 2; Table 1 'Sigmoidal model') -----
    # log10(nM) = (Base + MaxDV) * ppm^hill / (ppm50^hill + ppm^hill) - Base.
    # Estimated by the authors in NONMEM 7.5 on the natural scale printed here.
    base_ppm <- 2.533; label("Offset of the ppm-to-molarity sigmoid; the predicted log10 concentration tends to -base_ppm as ppm tends to 0 (log10 nmol/L)") # Table 1 'Base, log10 nM' = 2.533 [14.0% RSE]
    maxdv_ppm <- 5.60; label("Upper asymptote of the ppm-to-molarity sigmoid (log10 nmol/L)") # Table 1 'MaxDV, log10 nM' = 5.60 [15.0% RSE]
    ppm50 <- 267.55; label("Mass-spectrometric abundance at the sigmoid midpoint (ppm)") # Table 1 'ppm50' = 267.55 [64.4% RSE]
    hill <- 0.275; label("Hill coefficient of the ppm-to-molarity sigmoid (unitless)") # Table 1 'Hill' = 0.275 [15.8% RSE]

    # ----- Target turnover from molecular weight (Eqs. 6-9; Methods) -----
    lgfr <- fixed(log(8400)); label("Human glomerular filtration rate (mL/h)") # Methods: 'human glomerular filtration rate (GFR) value of 8400 ml/h'
    lvss_target <- fixed(log(6000)); label("Assumed steady-state volume of distribution of the soluble target, typical of therapeutic antibodies (mL)") # Methods: 'postulating the volume of distribution (Vss) as 6000 ml'
    lkelim0_target <- fixed(log(0.00693)); label("Size-independent (macropinocytosis) elimination rate constant of the target (1/h)") # Methods: 'intrinsic elimination rate constant (kelim,0) of 0.00693 1/h'

    # ----- Generic human mAb disposition and absorption (Table S1, per kg) -----
    # Table S1 prints mL/h/kg and mL/kg; the /1000 converts to L so that
    # nmol/kg divided by L/kg is nmol/L.
    lcl <- fixed(log(0.15 / 1000)); label("Linear clearance of free mAb (L/h/kg)") # Table S1 'Clearance, CL (mL/h/kg)' = 0.15
    lvc <- fixed(log(46.31 / 1000)); label("Central volume of distribution (L/kg)") # Table S1 'Central volume of distribution, Vc (mL/kg)' = 46.31
    lq <- fixed(log(0.27 / 1000)); label("Inter-compartmental clearance (L/h/kg)") # Table S1 'Inter-compartmental clearance, Q (mL/h/kg)' = 0.27
    lvp <- fixed(log(31.47 / 1000)); label("Peripheral volume of distribution (L/kg)") # Table S1 'Peripheral volume of distribution, Vp (mL/kg)' = 31.47
    lka <- fixed(log(0.009)); label("Subcutaneous absorption rate constant (1/h)") # Table S1 'Subcutaneous absorption rate, Ka (1/h)' = 0.009
    lfdepot <- fixed(log(0.7)); label("Subcutaneous bioavailability (fraction)") # Table S1 'Subcutaneous bioavailability' = 0.7

    # ----- Hypothetical antibody -----
    lkss <- fixed(log(0.1)); label("Quasi-steady-state binding constant of the mAb-target complex, taken equal to the hypothetical KD (nmol/L)") # Results: 'anti-C5 mAb with KD of 100 pM' and 'anti-PCSK9 mAb with KD of 100 pM'
    mw <- fixed(150000); label("Molecular weight of the mAb used to convert the mg/kg dose to nmol/kg (g/mol)") # Not printed in the paper; nominal IgG molecular weight, needed because doses are mg/kg and the binding model is molar (see vignette)

    # ----- Residual error of the calibration (Eq. 3; Table 1) -----
    # Additive on log10(nM) with sigma^2 = 0.549. An additive error on the
    # log10 scale is a log-normal error on the concentration scale with
    # SD = sqrt(0.549) * ln(10) on the natural-log scale. It applies to an
    # observed baseline (pre-dose) total-target concentration.
    expSd_total_target <- sqrt(0.549) * log(10); label("Residual error of a measured baseline target concentration about its ppm-predicted value, natural-log scale SD (unitless)") # Table 1 'Additive residual error on log10 scale, sigma2' = 0.549 [7.75% RSE]
  })

  model({
    # ----- Baseline target concentration from ppm (Eq. 2) -----
    log10_ltot_base <- (base_ppm + maxdv_ppm) * TARGET_PPM^hill / (ppm50^hill + TARGET_PPM^hill) - base_ppm
    ltot_base <- 10^log10_ltot_base

    # ----- Target elimination rate constant from molecular weight (Eqs. 6-8) -----
    # Eq. 6, hydrodynamic radius (nm) with TARGET_MW in kDa. The XML of the
    # article typesets the second term as the (2/3)-th root of MW; the
    # paper's own numbers (PCSK9 74 kDa -> 97.5 h; C5 190 kDa -> ~100 h) and
    # Figure 4 are reproduced only by MW^(2/3), the form used here.
    ae_target <- 0.5614 * TARGET_MW^(1 / 3) + 0.09611 * TARGET_MW^(2 / 3)
    # Eq. 7, glomerular sieving coefficient (unitless)
    sieving_target <- 1 / (1 + (ae_target / 2.95)^7.11)^3.8
    gfr <- exp(lgfr)
    vss_target <- exp(lvss_target)
    kelim0_target <- exp(lkelim0_target)
    # Eq. 8; the paper's kelim is the target degradation rate constant
    # kdeg of Eq. S3 (Eq. 9: t1/2 = ln 2 / kelim)
    kdeg <- sieving_target * gfr / vss_target + kelim0_target
    # Eq. S3: drug-free steady state, ksyn = kdeg * Lbase
    ksyn <- kdeg * ltot_base

    # ----- mAb disposition (Table S1) -----
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ka <- exp(lka)
    kss <- exp(lkss)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    # Methods: complex elimination taken equal to mAb elimination (kint = kel)
    kint <- kel

    # ----- QSS algebra (Eqs. S4-S6) -----
    # ctot: total mAb concentration in plasma (nmol/L); ltot: total target.
    # The free mAb is the positive root of Eq. S4, computed from the
    # complex as the smaller root of the mass-balance quadratic, whose
    # discriminant (ctot - ltot)^2 + 2 (ctot + ltot) kss + kss^2 is >= 0.
    ctot <- central / vc
    ltot <- total_target
    qss_disc <- (ctot - ltot)^2 + 2 * (ctot + ltot) * kss + kss^2
    complex <- ((ctot + ltot + kss) - sqrt(qss_disc)) / 2
    Cc_unbound <- ctot - complex
    target_unbound <- ltot - complex

    # ----- ODEs (Eqs. S1-S3, S7-S8), drug states as amounts per kg -----
    # Eq. S1 / S8: total mAb loses free drug by kel and k12 and complex by kint.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * Cc_unbound * vc - kint * complex * vc + k21 * peripheral1
    # Eq. S2
    d/dt(peripheral1) <- k12 * Cc_unbound * vc - k21 * peripheral1
    # Eq. S3: dLtot/dt = ksyn - kdeg * Ltot - (kint - kdeg) * LC
    d/dt(total_target) <- ksyn - kdeg * ltot - (kint - kdeg) * complex
    total_target(0) <- ltot_base

    # mg/kg dose -> nmol/kg (1 mg = 1e6 / mw nmol); Eq. S7 applies F to the
    # subcutaneous dose only.
    f(depot) <- exp(lfdepot) * 1e6 / mw
    f(central) <- 1e6 / mw

    # ----- Outputs -----
    Cc <- Cc_unbound
    total_target ~ lnorm(expSd_total_target)
  })
}
