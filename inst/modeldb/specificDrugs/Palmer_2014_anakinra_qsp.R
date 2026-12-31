Palmer_2014_anakinra_qsp <- function() {
  description <- paste(
    "QSP. Quantitative systems pharmacology model of interleukin-1beta (IL-1beta)",
    "blockade with subcutaneous anakinra in adults with type 2 diabetes mellitus",
    "(Palmer 2014). Extends the de Gaetano et al. (2008) long-term glucose-insulin-",
    "beta-cell disease progression model with competitive IL-1 receptor (IL-1R)",
    "modulation by local IL-1beta, endogenous IL-1Ra, and plasma anakinra, driving",
    "bell-shaped IL-1R effects on beta-cell replication and apoptosis, saturable",
    "inhibition of insulin secretion capacity, IL-1R and glucose stimulation of",
    "the proinsulin-to-insulin (PI/I) secretion ratio, and a 12-transit-compartment",
    "red blood cell glycation sub-model for HbA1c (Hamren 2008 / Lledo-Garcia 2012,",
    "100-day RBC lifespan). Anakinra follows a one-compartment first-order SC",
    "absorption PK model (ka = 3.94 1/day, CL = 432 L/day, Vc = 48 L). The fast",
    "quasi-steady-state glucose-insulin-proinsulin algebraic subsystem (Eqs 1-3)",
    "is solved at every step via unrolled Newton-Raphson iterations inside model().",
    "Deterministic QSP model (no IIV or residual error); all parameters are held",
    "constant from literature, steady-state balance, or piecewise ex vivo / clinical",
    "calibration. Defaults reproduce the diseased T2DM baseline of Larsen et al.",
    "(2007, 2009); covariates PLACEBO and TRT_PHASE switch between placebo",
    "progression, active anakinra suppression of local IL-1beta, and post-treatment",
    "rebound. Published Mathematica code (Supplement 5) uses 100 mg SC daily",
    "anakinra for 13 weeks (matching Larsen 2007 and Figure 3a).",
    sep = " "
  )
  reference <- paste(
    "Palmer R, Nyman E, Penney M, Marley A, Cedersund G, Agoram B (2014).",
    "Effects of IL-1beta-Blocking Therapies in Type 2 Diabetes Mellitus: A",
    "Quantitative Systems Pharmacology Modeling Approach to Explore Underlying",
    "Mechanisms. CPT Pharmacometrics Syst Pharmacol 3(6):e118.",
    "doi:10.1038/psp.2014.16. PMID: 24918743. PMCID: PMC4076803.",
    "Equations and full-precision parameters from Supplementary Information PDF",
    "(Supplement 4), Supplementary Tables S1-S2 (Supplements 2-3), and the",
    "authors' Mathematica 10.0 notebook (Supplement 5).",
    sep = " "
  )
  vignette <- "Palmer_2014_anakinra_qsp"

  paper_specific_compartments <- c(
    "beta_cell",
    "isc",
    "f_pi",
    "il1b",
    "il1ra",
    "rbc1",
    "rbc2",
    "rbc3",
    "rbc4",
    "rbc5",
    "rbc6",
    "rbc7",
    "rbc8",
    "rbc9",
    "rbc10",
    "rbc11",
    "rbc12",
    "a1c1",
    "a1c2",
    "a1c3",
    "a1c4",
    "a1c5",
    "a1c6",
    "a1c7",
    "a1c8",
    "a1c9",
    "a1c10",
    "a1c11",
    "a1c12"
  )

  paper_specific_parameters <- c(
    "il1b_healthy",
    "k_rep",
    "sf_proinsulin_secretion_basal",
    "kglucose",
    "ki_il1ra",
    "kmf_pi",
    "kmfg_pi",
    "kms_isc",
    "k_uptake_glucose_insulin_independent",
    "k_uptake_glucose_insulin_dependent",
    "pow_glucose_glycation",
    "vf_pi",
    "vfg_pi",
    "vs_isc",
    "xfg_pi",
    "kequil_isc",
    "kequil_pi",
    "sf_insulin_secretion_max",
    "ksuppression_il1b",
    "krebound_il1b"
  )
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "mg/L"
  )

  rbc_entry <- list(
    analyte = "non-glycated red blood cell hemoglobin",
    units = "not stated",
    specimen = "blood cell",
    verified = TRUE
  )
  a1c_entry <- list(
    analyte = "glycated hemoglobin (HbA1c)",
    units = "not stated",
    specimen = "blood cell",
    verified = TRUE
  )

  compartmentData <- list(
    depot = list(
      analyte = "anakinra",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "anakinra",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    beta_cell = list(
      analyte = "pancreatic beta-cell mass",
      units = "%",
      specimen = "tissue",
      verified = TRUE
    ),
    isc = list(
      analyte = "beta-cell maximum insulin secretion capacity (TigB)",
      units = "pM/(min*%)",
      specimen = "not applicable",
      verified = TRUE
    ),
    f_pi = list(
      analyte = "proinsulin-to-insulin secretion factor (f)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    il1b = list(
      analyte = "interleukin-1beta (local islet concentration)",
      units = "ng/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    il1ra = list(
      analyte = "endogenous interleukin-1 receptor antagonist (local islet concentration)",
      units = "ng/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    rbc1 = rbc_entry,
    rbc2 = rbc_entry,
    rbc3 = rbc_entry,
    rbc4 = rbc_entry,
    rbc5 = rbc_entry,
    rbc6 = rbc_entry,
    rbc7 = rbc_entry,
    rbc8 = rbc_entry,
    rbc9 = rbc_entry,
    rbc10 = rbc_entry,
    rbc11 = rbc_entry,
    rbc12 = rbc_entry,
    a1c1 = a1c_entry,
    a1c2 = a1c_entry,
    a1c3 = a1c_entry,
    a1c4 = a1c_entry,
    a1c5 = a1c_entry,
    a1c6 = a1c_entry,
    a1c7 = a1c_entry,
    a1c8 = a1c_entry,
    a1c9 = a1c_entry,
    a1c10 = a1c_entry,
    a1c11 = a1c_entry,
    a1c12 = a1c_entry
  )

  covariateData <- list(
    PLACEBO = list(
      description = "Placebo-arm indicator (1 = standard-of-care placebo progression, 0 = active anakinra treatment arm)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (active anakinra treatment arm)",
      notes = paste(
        "Time-fixed per subject. Selects between Supplement 4 Eq. 13 / Supplement 5",
        "eqIl1bPlacebo (PLACEBO = 1: d(il1b)/dt = k_placebo with no anakinra dosing)",
        "and Eq. 12 / eqIl1bTreatment (PLACEBO = 0: piecewise suppression during",
        "TRT_PHASE = 1 and rebound toward il1b0 + k_placebo * t when TRT_PHASE = 0).",
        sep = " "
      ),
      source_name = "eqsSysPlacebo vs eqsSysTreatment (Supplement 5)"
    ),
    TRT_PHASE = list(
      description = "Active anakinra treatment-phase indicator (1 = during active dosing, 0 = off-treatment follow-up)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (off-treatment / follow-up phase)",
      notes = paste(
        "Time-varying under LOCF interpolation. Used when PLACEBO = 0 to switch",
        "Supplement 4 Eq. 12 / Supplement 5 eqIl1bTreatment between active local",
        "IL-1beta suppression (TRT_PHASE = 1, 0 <= t < 91 days in the 13-week trial",
        "and 365 <= t < 456 days in the repeated-treatment scenario of Fig 5b-c)",
        "and post-treatment rebound (TRT_PHASE = 0). Ignored when PLACEBO = 1.",
        sep = " "
      ),
      source_name = "If[0 < t <= 91, ...] in eqIl1bTreatment (Supplement 5)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 70L,
    n_studies = 1L,
    disease_state = "Type 2 diabetes mellitus (T2DM); average patient calibrated to Larsen et al. (2007, 2009)",
    dose_range = paste(
      "Anakinra 100 mg SC once daily for 13 weeks (91 days) followed by 39-week",
      "follow-up (Supplement 5 Mathematica code, Figure 3a, and Larsen et al. 2007;",
      "main text prose erroneously states 200 mg daily).",
      sep = " "
    ),
    baseline_diseased = paste(
      "FPG 10.8 mM, plasma insulin 100 pM, proinsulin 42.8 pM (PI/I ratio 0.428),",
      "HbA1c 8.68%, insulin sensitivity 22% of normal (Kxgi = 2.2405e-5 1/(pM*min)),",
      "beta-cell mass 40% of normal, insulin secretion capacity 63.7% of max",
      "(64% of normal), local IL-1beta 4.834 ng/mL (~5 ng/mL), local IL-1Ra 40 ng/mL",
      "(Supplementary Table S1 and Supplement 5 Output).",
      sep = " "
    ),
    baseline_nondiseased = paste(
      "FPG 5.0 mM, plasma insulin 50 pM, proinsulin 6.5 pM (PI/I ratio 0.13),",
      "HbA1c 5.0%, insulin sensitivity 100% (Kxgi = 0.0001 1/(pM*min)),",
      "beta-cell mass 100%, local IL-1beta 0.05 ng/mL, local IL-1Ra 25 ng/mL",
      "(Supplementary Table S1).",
      sep = " "
    ),
    notes = paste(
      "Piecewise mechanistic QSP model without whole-model estimation. Ex vivo",
      "IL-1beta/IL-1Ra beta-cell relationships derived from human pancreatic islets",
      "(Maedler et al. 2002, 2006; Hostens et al. 1999) and rodent islets (Spinas",
      "et al. 1988; Borjesson and Carlsson 2007); anakinra PK calibrated to Yang",
      "et al. (2003) and Chang et al. (2004); clinical baseline and follow-up",
      "calibrated to Larsen et al. (2007, 2009; n = 70 overt T2DM patients).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Deterministic QSP model: no whole-model estimation, no IIV, and no
    # residual error (Methods: 'no whole-model parameter estimation was
    # performed'). All parameters are held constant from Supplementary Table
    # S2 (Supplement 3) and the authors' Mathematica notebook (Supplement 5).
    # =====================================================================

    # --- Anakinra PK (1-compartment SC; Supplement 4 Eqs 10-11, Table S2, Supplement 5) ---
    lka <- fixed(log(3.94)); label("Anakinra SC absorption rate constant kab (1/day)")  # Table S2 kab = 3.94 day^-1; Supplement 5 paramsAnakinra
    lcl <- fixed(log(432));  label("Anakinra apparent plasma clearance CL (L/day)")    # Table S2 CL = 432 L/day; Supplement 5 paramsAnakinra
    lvc <- fixed(log(48));   label("Anakinra central volume of distribution Vp (L)")   # Table S2 Vp = 48 L; Supplement 5 paramsAnakinra

    # --- Glucose-insulin-proinsulin algebraic QSS (Supplement 4 Eqs 1-3, Table S2, Supplement 5) ---
    # Internal min^-1 time units cancel in the algebraic steady-state ratios.
    kprod_glucose  <- fixed(0.025405);              label("Basal insulin-independent glucose output Tgl (mM/min)")             # Table S2 Tgl = 0.0254 mM/min; Supplement 5 exact SS = 0.025405
    k_uptake_glucose_insulin_independent  <- fixed(0.000016);              label("Insulin-independent glucose uptake rate constant Kxg (1/min)")      # Table S2 Kxg = 0.000016 min^-1 (Topp 2000); Supplement 5
    k_uptake_glucose_insulin_dependent <- fixed(0.0000224047285936624); label("Diseased insulin sensitivity Kxgi; healthy is 0.0001 (1/(pM*min))") # Table S2 Kxgi (diseased) = 0.0000224; Supplement 5 dParamsCalc = 2.2404728593662437e-5
    kel_insulin  <- fixed(0.05);                  label("Plasma insulin clearance rate constant Kxi (1/min)")                # Table S2 Kxi = 0.05 min^-1 (de Gaetano 2008); Supplement 5
    ec50_glucose_insulin_secretion   <- fixed(9);                     label("Glucose half-maximal concentration for insulin secretion Gh (mM)")  # Table S2 Gh = 9 mM (de Gaetano 2008); Supplement 5
    hill_insulin_secretion   <- fixed(4);                     label("Hill exponent for glucose-stimulated insulin secretion vh (unitless)") # Table S2 vh = 4 (de Gaetano 2008); Supplement 5

    # --- HbA1c 12-transit RBC sub-model (Supplement 4 Step 1, Supplement 5 paramsHbA1C) ---
    ktr_rbc    <- fixed(12 / 100);  label("RBC transit rate constant Ktr; 12 compartments over 100-day lifespan (1/day)") # Supplement 5 paramsHbA1C Ktr -> 12/100 (Lledo-Garcia 2012, 2013)
    kin_rbc    <- fixed(1.05);      label("RBC hemoglobin synthesis rate Kin; cancels in HbA1c percentage (not stated)")  # Supplement 5 paramsHbA1C Kin -> 1.05 (Hamren 2008)
    pow_glucose_glycation <- fixed(0.743);     label("Power exponent of glucose on hemoglobin glycation lambda (unitless)")          # Supplement 5 paramsHbA1C lambda -> 0.743 (Hamren 2008)
    kglucose   <- fixed(0.000292);  label("Glucose-dependent glycation rate constant Kglucose (1/(mM^0.743*day))")        # Supplement 5 paramsHbA1C Kglucose -> 0.000292 (Hamren 2008)

    # --- IL-1R competitive modulation (Supplement 4 Eq 4, Table S2, Supplement 5 paramsModulation) ---
    km_il1b  <- fixed(8.5); label("IL-1beta binding affinity kmi for IL-1R (ng/mL)")               # Table S2 kmi = 8.5 ng/mL (Dinarello 1996); Supplement 5 km -> 8.5
    ki_il1ra <- fixed(1.7); label("IL-1Ra and anakinra inhibition constant kii for IL-1R (ng/mL)") # Table S2 kii = 1.7 ng/mL (Dinarello 1996); Supplement 5 ki -> 1.7

    # --- Beta-cell insulin secretion capacity (Supplement 4 Eq 5, Table S2, Supplement 5 paramsFunction) ---
    sf_insulin_secretion_max  <- fixed(0.291008087106099); label("Maximal insulin secretion scaling factor ks (pM/(min*%))")        # Table S2 ks = 0.291; Supplement 5 exact SS = 0.2910080871060985
    vs_isc  <- fixed(0.7);               label("Maximal fractional inhibition of insulin secretion vs (unitless)") # Table S2 vs = 0.7 (Maedler 2002, 2006); Supplement 5
    kms_isc <- fixed(0.021);             label("Half-maximal IL-1R modulation for secretion inhibition kms (unitless)") # Table S2 kms = 0.021; Supplement 5
    kequil_isc <- fixed(0.5);               label("Equilibration rate constant for insulin secretion capacity taus (1/day)") # Table S2 tau_s = 0.5 day^-1; Supplement 5 taus -> 0.5

    # --- Proinsulin-to-insulin secretion factor (Supplement 4 Eq 9, Table S2, Supplement 5 paramsFunction) ---
    sf_proinsulin_secretion_basal   <- fixed(0.00957753808779191); label("Basal proinsulin secretion scaling factor kf (unitless)")              # Table S2 kf = 0.00958; Supplement 5 exact SS = 0.009577538087791911
    vf_pi   <- fixed(0.4);                 label("Maximal IL-1R fractional increase in PI/I secretion vf (unitless)")    # Table S2 vf = 0.4 (Hostens 1999); Supplement 5
    kmf_pi  <- fixed(0.021);               label("Half-maximal IL-1R modulation for PI/I factor kmf; assumed equal to kms (unitless)") # Table S2 kmf = 0.021; Supplement 5
    vfg_pi  <- fixed(4);                   label("Maximal glucose-driven fold increase in PI/I secretion vfg (unitless)") # Table S2 vfg = 4 (Borjesson 2007); Supplement 5
    kmfg_pi <- fixed(9);                   label("Glucose EC50 for PI/I secretion factor kmfg; assumed equal to Gh (mM)") # Table S2 kmfg = 9 mM; Supplement 5
    xfg_pi  <- fixed(4);                   label("Hill exponent for glucose effect on PI/I factor xfg; assumed equal to vh (unitless)") # Table S2 xfg = 4; Supplement 5
    kequil_pi  <- fixed(0.5);                 label("Equilibration rate constant for PI/I secretion factor tauf (1/day)")   # Table S2 tau_f = 0.5 day^-1; Supplement 5 tauf -> 0.5

    # --- Beta-cell turnover: apoptosis and replication (Supplement 4 Eqs 6-8, Table S2, Supplement 5 paramsTurnover) ---
    k_apop_beta_cell <- fixed(0.000552021517102881); label("Basal beta-cell apoptosis rate scaling factor ka (1/day)")       # Table S2 ka = 0.000552 day^-1; Supplement 5 exact SS = 0.000552021517102881
    emax_il1r_antiapoptotic    <- fixed(0.65);                 label("Low-IL-1R anti-apoptotic effect magnitude vla (unitless)")       # Table S2 vla = 0.65 (Maedler 2006); Supplement 5
    ec50_il1r_antiapoptotic   <- fixed(0.00018);              label("Half-maximal IL-1R modulation for anti-apoptotic effect kmla (unitless)") # Table S2 kmla = 0.00018; Supplement 5
    hill_il1r_antiapoptotic    <- fixed(3);                    label("Hill exponent for anti-apoptotic effect xla (unitless)")         # Table S2 xla = 3; Supplement 5
    emax_il1r_proapoptotic    <- fixed(4.6);                  label("High-IL-1R pro-apoptotic effect magnitude vha (unitless)")       # Table S2 vha = 4.6 (Supplement 5: 4 + 0.6)
    ec50_il1r_proapoptotic   <- fixed(0.155);                label("Half-maximal IL-1R modulation for pro-apoptotic effect kmha (unitless)") # Table S2 kmha = 0.155; Supplement 5
    hill_il1r_proapoptotic    <- fixed(2 / 3);                label("Hill exponent for pro-apoptotic effect xha (unitless)")          # Table S2 xha = 0.66; Supplement 5 exact rational 2/3

    k_rep  <- fixed(0.000376392848101598); label("Basal beta-cell replication rate scaling factor kr (1/day)")     # Table S2 kr = 0.000376 day^-1; Supplement 5 exact SS = 0.0003763928481015982
    emax_il1r_proreplicative    <- fixed(1.8);                  label("Low-IL-1R pro-replicative effect magnitude vlr (unitless)")      # Table S2 vlr = 1.8 (Maedler 2006); Supplement 5
    ec50_il1r_proreplicative   <- fixed(0.0011);               label("Half-maximal IL-1R modulation for pro-replicative effect kmlr (unitless)") # Table S2 kmlr = 0.0011; Supplement 5
    hill_il1r_proreplicative    <- fixed(3);                    label("Hill exponent for pro-replicative effect xlr (unitless)")        # Table S2 xlr = 3; Supplement 5
    emax_il1r_antireplicative    <- fixed(2.7);                  label("High-IL-1R anti-replicative effect magnitude vhr (unitless)")    # Table S2 vhr = 2.7 (Supplement 5: 0.9 + 1.8)
    ec50_il1r_antireplicative   <- fixed(0.018);                label("Half-maximal IL-1R modulation for anti-replicative effect kmhr (unitless)") # Table S2 kmhr = 0.018; Supplement 5
    hill_il1r_antireplicative    <- fixed(0.5);                  label("Hill exponent for anti-replicative effect xhr (unitless)")       # Table S2 xhr = 0.5; Supplement 5

    # --- Local IL-1beta and IL-1Ra dynamics (Supplement 4 Eqs 12-14, Table S2, Supplement 5 paramsIl1b) ---
    il1b_healthy <- fixed(0.05);              label("Non-diseased local islet IL-1beta concentration IL1bH (ng/mL)") # Supplement 4 p. 6 (50 pg/mL); Supplement 5 il1bH -> 0.0005*100
    bl_il1b      <- fixed(4.834255667607401); label("Baseline diseased local IL-1beta concentration il1b0 (ng/mL)")  # Table S1 ~5 ng/mL; Supplement 5 il1b0 -> 4.834255667607401
    bl_il1ra     <- fixed(40);                label("Baseline diseased local IL-1Ra concentration il1ra0; healthy is 25 (ng/mL)") # Table S1 40 ng/mL; Supplement 5 dState 0.25*100*1.6
    slope_placebo    <- fixed(0.00137);           label("Zero-order placebo local IL-1beta progression rate kplacebo (ng/mL/day)") # Table S2 kplacebo = 0.00137 ng/mL/day; Supplement 5
    ksuppression_il1b      <- fixed(0.2);               label("First-order IL-1beta suppression rate during anakinra treatment k1 (1/day)") # Table S2 k1 = 0.2 day^-1 (Lachmann 2009); Supplement 5
    krebound_il1b      <- fixed(0.0025);            label("First-order IL-1beta rebound rate after treatment cessation k2 (1/day)") # Table S2 k2 = 0.0025 day^-1 (Larsen 2007, 2009); Supplement 5

    # --- Baseline diseased state initial conditions (Table S1, Supplement 5 initConds) ---
    bl_beta_cell <- fixed(40);                  label("Baseline diseased beta-cell mass b(0); healthy is 100 (%)")       # Table S1 40%; Supplement 5 dState b[0] == 40
    bl_isc       <- fixed(0.18528163580246915); label("Baseline diseased insulin secretion capacity isc(0) (pM/(min*%))") # Supplement 5 initConds isc[0] == 0.18528163580246915
    bl_f_pi      <- fixed(0.04277755700003506); label("Baseline diseased proinsulin secretion factor f(0) (unitless)")   # Supplement 5 initConds f[0] == 0.042777557000035056
    bl_glucose   <- fixed(10.8);                label("Baseline diseased fasting plasma glucose for HbA1c initialization (mM)") # Table S1 10.8 mM; Supplement 5 glucose[0] == 10.8
  })

  model({
    # 1. Anakinra PK parameters (time in day, dose in mg, volume in L -> Cc in mg/L = ug/mL)
    ka  <- exp(lka)
    cl  <- exp(lcl)
    vc  <- exp(lvc)
    kel <- cl / vc

    # 2. Initial conditions (diseased T2DM baseline by default; override via ini() for healthy SS)
    depot(0)     <- 0
    central(0)   <- 0
    beta_cell(0) <- bl_beta_cell
    isc(0)       <- bl_isc
    f_pi(0)      <- bl_f_pi
    il1b(0)      <- bl_il1b
    il1ra(0)     <- bl_il1ra

    # Analytical steady-state initialization of the 12 non-glycated and 12 glycated RBC transit pools
    kg0   <- kglucose * bl_glucose^pow_glucose_glycation
    r_rbc <- ktr_rbc / (ktr_rbc + kg0)
    tot0  <- kin_rbc / ktr_rbc
    rbc1(0)  <- tot0 * r_rbc
    rbc2(0)  <- tot0 * r_rbc^2
    rbc3(0)  <- tot0 * r_rbc^3
    rbc4(0)  <- tot0 * r_rbc^4
    rbc5(0)  <- tot0 * r_rbc^5
    rbc6(0)  <- tot0 * r_rbc^6
    rbc7(0)  <- tot0 * r_rbc^7
    rbc8(0)  <- tot0 * r_rbc^8
    rbc9(0)  <- tot0 * r_rbc^9
    rbc10(0) <- tot0 * r_rbc^10
    rbc11(0) <- tot0 * r_rbc^11
    rbc12(0) <- tot0 * r_rbc^12
    a1c1(0)  <- tot0 - tot0 * r_rbc
    a1c2(0)  <- tot0 - tot0 * r_rbc^2
    a1c3(0)  <- tot0 - tot0 * r_rbc^3
    a1c4(0)  <- tot0 - tot0 * r_rbc^4
    a1c5(0)  <- tot0 - tot0 * r_rbc^5
    a1c6(0)  <- tot0 - tot0 * r_rbc^6
    a1c7(0)  <- tot0 - tot0 * r_rbc^7
    a1c8(0)  <- tot0 - tot0 * r_rbc^8
    a1c9(0)  <- tot0 - tot0 * r_rbc^9
    a1c10(0) <- tot0 - tot0 * r_rbc^10
    a1c11(0) <- tot0 - tot0 * r_rbc^11
    a1c12(0) <- tot0 - tot0 * r_rbc^12

    # 3. Anakinra concentration and competitive IL-1R modulation (Supplement 4 Eq 4, Supplement 5)
    # 1000 * Cc converts mg/L (= ug/mL) to ng/mL to match il1ra, km_il1b, and ki_il1ra.
    Cc       <- central / vc
    Cc_ng_mL <- 1000 * Cc
    il1r     <- il1b / (il1b + km_il1b * (1 + (il1ra + Cc_ng_mL) / ki_il1ra))
    il1r_pct <- 100 * il1r

    # 4. Quasi-steady-state glucose-insulin-proinsulin algebraic subsystem (Supplement 4 Eqs 1-3)
    # Substituting insulin and proinsulin (= 10 * f_pi * insulin) into Eq 2 gives the strictly
    # monotone scalar equation: g * (kxg + A_gi * (g/gh)^vh / (1 + (g/gh)^vh)) - tgl = 0.
    # Eight unrolled Newton-Raphson steps converge to < 1e-13 mM across the physiological domain.
    A_gi <- k_uptake_glucose_insulin_dependent * (1 + f_pi) * (beta_cell * isc / kel_insulin)
    g <- bl_glucose
    r1 <- (g / ec50_glucose_insulin_secretion)^hill_insulin_secretion; h1 <- r1 / (1 + r1); dh1 <- hill_insulin_secretion * r1 / (g * (1 + r1)^2)
    g <- g - (g * (k_uptake_glucose_insulin_independent + A_gi * h1) - kprod_glucose) / (k_uptake_glucose_insulin_independent + A_gi * (h1 + g * dh1))
    if (g < 0.01) g <- 0.01
    r2 <- (g / ec50_glucose_insulin_secretion)^hill_insulin_secretion; h2 <- r2 / (1 + r2); dh2 <- hill_insulin_secretion * r2 / (g * (1 + r2)^2)
    g <- g - (g * (k_uptake_glucose_insulin_independent + A_gi * h2) - kprod_glucose) / (k_uptake_glucose_insulin_independent + A_gi * (h2 + g * dh2))
    if (g < 0.01) g <- 0.01
    r3 <- (g / ec50_glucose_insulin_secretion)^hill_insulin_secretion; h3 <- r3 / (1 + r3); dh3 <- hill_insulin_secretion * r3 / (g * (1 + r3)^2)
    g <- g - (g * (k_uptake_glucose_insulin_independent + A_gi * h3) - kprod_glucose) / (k_uptake_glucose_insulin_independent + A_gi * (h3 + g * dh3))
    if (g < 0.01) g <- 0.01
    r4 <- (g / ec50_glucose_insulin_secretion)^hill_insulin_secretion; h4 <- r4 / (1 + r4); dh4 <- hill_insulin_secretion * r4 / (g * (1 + r4)^2)
    g <- g - (g * (k_uptake_glucose_insulin_independent + A_gi * h4) - kprod_glucose) / (k_uptake_glucose_insulin_independent + A_gi * (h4 + g * dh4))
    if (g < 0.01) g <- 0.01
    r5 <- (g / ec50_glucose_insulin_secretion)^hill_insulin_secretion; h5 <- r5 / (1 + r5); dh5 <- hill_insulin_secretion * r5 / (g * (1 + r5)^2)
    g <- g - (g * (k_uptake_glucose_insulin_independent + A_gi * h5) - kprod_glucose) / (k_uptake_glucose_insulin_independent + A_gi * (h5 + g * dh5))
    if (g < 0.01) g <- 0.01
    r6 <- (g / ec50_glucose_insulin_secretion)^hill_insulin_secretion; h6 <- r6 / (1 + r6); dh6 <- hill_insulin_secretion * r6 / (g * (1 + r6)^2)
    g <- g - (g * (k_uptake_glucose_insulin_independent + A_gi * h6) - kprod_glucose) / (k_uptake_glucose_insulin_independent + A_gi * (h6 + g * dh6))
    if (g < 0.01) g <- 0.01
    r7 <- (g / ec50_glucose_insulin_secretion)^hill_insulin_secretion; h7 <- r7 / (1 + r7); dh7 <- hill_insulin_secretion * r7 / (g * (1 + r7)^2)
    g <- g - (g * (k_uptake_glucose_insulin_independent + A_gi * h7) - kprod_glucose) / (k_uptake_glucose_insulin_independent + A_gi * (h7 + g * dh7))
    if (g < 0.01) g <- 0.01
    r8 <- (g / ec50_glucose_insulin_secretion)^hill_insulin_secretion; h8 <- r8 / (1 + r8); dh8 <- hill_insulin_secretion * r8 / (g * (1 + r8)^2)
    g <- g - (g * (k_uptake_glucose_insulin_independent + A_gi * h8) - kprod_glucose) / (k_uptake_glucose_insulin_independent + A_gi * (h8 + g * dh8))
    if (g < 0.01) g <- 0.01

    glucose    <- g
    hill_g     <- (glucose / ec50_glucose_insulin_secretion)^hill_insulin_secretion / (1 + (glucose / ec50_glucose_insulin_secretion)^hill_insulin_secretion)
    insulin    <- (beta_cell * isc / kel_insulin) * hill_g
    proinsulin <- 10 * f_pi * insulin
    pi_i_ratio <- 10 * f_pi

    # 5. Beta-cell apoptosis and replication rates (Supplement 4 Eqs 7-8, 1/day)
    apoptosis <- k_apop_beta_cell * (
      1 - emax_il1r_antiapoptotic * il1r^hill_il1r_antiapoptotic / (ec50_il1r_antiapoptotic^hill_il1r_antiapoptotic + il1r^hill_il1r_antiapoptotic) +
        emax_il1r_proapoptotic * il1r^hill_il1r_proapoptotic / (ec50_il1r_proapoptotic^hill_il1r_proapoptotic + il1r^hill_il1r_proapoptotic)
    )
    replication <- k_rep * (
      1 + emax_il1r_proreplicative * il1r^hill_il1r_proreplicative / (ec50_il1r_proreplicative^hill_il1r_proreplicative + il1r^hill_il1r_proreplicative) -
        emax_il1r_antireplicative * il1r^hill_il1r_antireplicative / (ec50_il1r_antireplicative^hill_il1r_antireplicative + il1r^hill_il1r_antireplicative)
    )

    # 6. Anakinra PK ODEs (Supplement 4 Eqs 10-11)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 7. Beta-cell mass, insulin secretion capacity, and PI/I factor ODEs (Eqs 5, 6, 9)
    d/dt(beta_cell) <- (replication - apoptosis) * beta_cell
    d/dt(isc)       <- kequil_isc * (sf_insulin_secretion_max * (1 - vs_isc * il1r / (kms_isc + il1r)) - isc)
    d/dt(f_pi)      <- kequil_pi * (
      sf_proinsulin_secretion_basal *
        (1 + vf_pi * il1r / (kmf_pi + il1r)) *
        (1 + vfg_pi * glucose^xfg_pi / (kmfg_pi^xfg_pi + glucose^xfg_pi)) -
        f_pi
    )

    # 8. Local IL-1beta and IL-1Ra ODEs (Supplement 4 Eqs 12-14, Supplement 5)
    d_il1b <- slope_placebo
    if (PLACEBO == 0) {
      if (TRT_PHASE == 1) {
        d_il1b <- ksuppression_il1b * (il1b_healthy - il1b)
      } else {
        d_il1b <- krebound_il1b * ((bl_il1b + slope_placebo * t) - il1b)
      }
    }
    d/dt(il1b)  <- d_il1b
    d/dt(il1ra) <- 0

    # 9. HbA1c 12-transit RBC glycation chain (Supplement 5 eqsHbA1C)
    kg <- kglucose * glucose^pow_glucose_glycation
    d/dt(rbc1)  <- kin_rbc - ktr_rbc * rbc1 - kg * rbc1
    d/dt(rbc2)  <- ktr_rbc * rbc1  - ktr_rbc * rbc2  - kg * rbc2
    d/dt(rbc3)  <- ktr_rbc * rbc2  - ktr_rbc * rbc3  - kg * rbc3
    d/dt(rbc4)  <- ktr_rbc * rbc3  - ktr_rbc * rbc4  - kg * rbc4
    d/dt(rbc5)  <- ktr_rbc * rbc4  - ktr_rbc * rbc5  - kg * rbc5
    d/dt(rbc6)  <- ktr_rbc * rbc5  - ktr_rbc * rbc6  - kg * rbc6
    d/dt(rbc7)  <- ktr_rbc * rbc6  - ktr_rbc * rbc7  - kg * rbc7
    d/dt(rbc8)  <- ktr_rbc * rbc7  - ktr_rbc * rbc8  - kg * rbc8
    d/dt(rbc9)  <- ktr_rbc * rbc8  - ktr_rbc * rbc9  - kg * rbc9
    d/dt(rbc10) <- ktr_rbc * rbc9  - ktr_rbc * rbc10 - kg * rbc10
    d/dt(rbc11) <- ktr_rbc * rbc10 - ktr_rbc * rbc11 - kg * rbc11
    d/dt(rbc12) <- ktr_rbc * rbc11 - ktr_rbc * rbc12 - kg * rbc12

    d/dt(a1c1)  <- kg * rbc1  - ktr_rbc * a1c1
    d/dt(a1c2)  <- kg * rbc2  + ktr_rbc * a1c1  - ktr_rbc * a1c2
    d/dt(a1c3)  <- kg * rbc3  + ktr_rbc * a1c2  - ktr_rbc * a1c3
    d/dt(a1c4)  <- kg * rbc4  + ktr_rbc * a1c3  - ktr_rbc * a1c4
    d/dt(a1c5)  <- kg * rbc5  + ktr_rbc * a1c4  - ktr_rbc * a1c5
    d/dt(a1c6)  <- kg * rbc6  + ktr_rbc * a1c5  - ktr_rbc * a1c6
    d/dt(a1c7)  <- kg * rbc7  + ktr_rbc * a1c6  - ktr_rbc * a1c7
    d/dt(a1c8)  <- kg * rbc8  + ktr_rbc * a1c7  - ktr_rbc * a1c8
    d/dt(a1c9)  <- kg * rbc9  + ktr_rbc * a1c8  - ktr_rbc * a1c9
    d/dt(a1c10) <- kg * rbc10 + ktr_rbc * a1c9  - ktr_rbc * a1c10
    d/dt(a1c11) <- kg * rbc11 + ktr_rbc * a1c10 - ktr_rbc * a1c11
    d/dt(a1c12) <- kg * rbc12 + ktr_rbc * a1c11 - ktr_rbc * a1c12

    # 10. Derived clinical outputs
    sum_a1c <- a1c1 + a1c2 + a1c3 + a1c4 + a1c5 + a1c6 +
      a1c7 + a1c8 + a1c9 + a1c10 + a1c11 + a1c12
    sum_rbc <- rbc1 + rbc2 + rbc3 + rbc4 + rbc5 + rbc6 +
      rbc7 + rbc8 + rbc9 + rbc10 + rbc11 + rbc12
    hba1c   <- 100 * sum_a1c / (sum_a1c + sum_rbc)
    isc_pct <- 100 * isc / sf_insulin_secretion_max
  })
}
