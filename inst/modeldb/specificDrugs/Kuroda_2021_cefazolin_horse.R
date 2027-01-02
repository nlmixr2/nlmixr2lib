Kuroda_2021_cefazolin_horse <- function() {
  description <- paste(
    "Veterinary (Thoroughbred horse). Three-compartment population PK model for",
    "the first-generation cephalosporin cefazolin (CEZ) in 6 healthy",
    "Thoroughbred horses after a single 10 mg/kg intravenous bolus (< 30 s),",
    "fitted by nonlinear mixed-effects modelling in Phoenix WinNonlin 6.4.",
    "Disposition comprises a central compartment (V1) connected to rapidly",
    "(V2, CL2) and slowly (V3, CL3) equilibrating peripheral compartments, with",
    "linear elimination (CL) from V1. Every structural volume and clearance is",
    "reported per kilogram of body weight in Kuroda 2021 Table 1 (L/kg, L/kg/h),",
    "so the model scales each linearly with WT (exponent 1); doses are given in",
    "mg into central and concentrations are in ug/mL (= mg/L). Unbound plasma",
    "concentration Cu = fu * Cc (fu = 0.848 from the measured 15.2% serum",
    "protein binding) drives the 40% fT > MIC PK/PD target. Methods declares",
    "exponential between-subject variability on V1, CL and V3 only (omitted on",
    "other parameters due to shrinkage > 0.3 / non-identifiability), but reports",
    "no omega variance or BSV CV% values anywhere in the paper (Table 1 CV% is",
    "bootstrap precision of typical values); those three etas are therefore",
    "encoded as fixed(0). Residual error is combined proportional plus additive.",
    "Companion cephalothin model: Kuroda_2021_cephalothin_horse."
  )
  reference <- paste(
    "Kuroda T, Minamijima Y, Niwa H, Tamura N, Mita H, Fukuda K, Kaimachi M,",
    "Suzuki Y, Enoki Y, Taguchi K, Matsumoto K, Toutain P-L, Bousquet-Melou A,",
    "Kasashima Y. (2021). Rational dosage regimens for cephalothin and cefazolin",
    "using pharmacokinetics and pharmacodynamics analysis in healthy horses.",
    "Equine Veterinary Journal 53(6):1239-1249.",
    "doi:10.1111/evj.13406. PMID: 33341979. PMCID: PMC8518962.",
    sep = " "
  )
  vignette <- "Kuroda_2021_cephalothin_cefazolin_horse"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )

  compartmentData <- list(
    central = list(analyte = "cefazolin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cefazolin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "cefazolin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed adult-horse body weight. Kuroda 2021 Table 1 reports every",
        "primary structural parameter normalized to body weight (L/kg for V1,",
        "V2 and V3; L/kg/h for CL, CL2 and CL3), so WT enters as a linear",
        "multiplier (exponent 1) on cl, vc, q, vp, q2 and vp2 rather than as an",
        "estimated allometric covariate. Study horses in the CEZ cohort weighed",
        "425-530 kg (Methods)."
      ),
      source_name = "bwt (bodyweight; Kuroda 2021 Materials and Methods)"
    )
  )

  population <- list(
    species = "horse (Thoroughbred)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "3-5 years",
    weight_range = "425-530 kg",
    sex_female_pct = 33.3,
    disease_state = "healthy experimental Thoroughbred horses",
    dose_range = "10 mg/kg bwt cefazolin (Cefazolin sodium injection 1 g, veterinary formulation approved in Japan) dissolved in 30 mL sterile physiological saline, single IV bolus (< 30 s) into the right jugular vein",
    sampling = paste(
      "Heparinised plasma from the left jugular vein (14G catheter) at 0 (pre-dose),",
      "5, 10, 20, 30 and 45 min and 1, 2, 3, 4, 6, 8 and 12 h post-dose;",
      "LC-MS/MS (Nexera X2 / QTRAP4500, oxacillin internal standard), calibration",
      "0.03-100.0 ug/mL, LOQ 0.03 ug/mL. Protein binding assayed by ultrafiltration",
      "on 1, 2 and 3 h plasma samples (15.2% +/- 8.5% bound, fu = 0.848)."
    ),
    regions = "Japan (Equine Research Institute, Japan Racing Association, Shimotsuke; MIC isolates from Ritto and Miho training centres)",
    organism = "Equine clinical isolates: Streptococcus equi subsp. zooepidemicus (n = 98, MIC90 = 0.12 mg/L), Staphylococcus aureus excluding MRSA (n = 51, MIC90 = 0.5 mg/L), Escherichia coli (n = 54, MIC90 = 2.0 mg/L), Klebsiella spp. (n = 26, MIC90 = 4.0 mg/L)",
    notes = paste(
      "Four stallions and two mares, all also enrolled in the 12-horse CET study",
      "via a randomised 2 x 2 crossover with a 2-week washout",
      "(Kuroda_2021_cephalothin_horse). Fitted in Phoenix WinNonlin v6.4 with",
      "50-replicate bootstrap precision. Approved by the Animal Care and Use",
      "Committee of Equine Research Institute, Japan Racing Association."
    )
  )

  ini({
    # =====================================================================
    # Structural disposition parameters -- Kuroda 2021 Table 1 (CEZ)
    # =====================================================================
    # Table 1 reports bootstrap medians (n = 50 replicates) normalized to
    # body weight (L/kg for volumes, L/kg/h for clearances); multiplied by
    # WT (exponent 1) in model(). The Table 1 CV% column is bootstrap
    # precision of the typical value, NOT between-subject variability.
    # Naming map (Kuroda 2021 Table 1 -> nlmixr2lib canonical):
    #   tvV   -> vc   (central volume, V1)
    #   tvV2  -> vp   (first peripheral volume, V2)
    #   tvV3  -> vp2  (second peripheral volume, V3)
    #   tvCL  -> cl   (elimination clearance from V1)
    #   tvCL2 -> q    (inter-compartmental clearance V1 <-> V2)
    #   tvCL3 -> q2   (inter-compartmental clearance V1 <-> V3)
    lvc <- log(0.094); label("Weight-normalized central volume of distribution V1 (L/kg)")                       # Table 1 CEZ: tvV = 0.094 L/kg (bootstrap CV% 4.41; 2.5-97.5% 0.086-0.101)
    lvp <- log(0.034); label("Weight-normalized rapidly equilibrating peripheral volume V2 (L/kg)")              # Table 1 CEZ: tvV2 = 0.034 L/kg (bootstrap CV% 9.38; 2.5-97.5% 0.029-0.040)
    lvp2 <- log(0.040); label("Weight-normalized slowly equilibrating peripheral volume V3 (L/kg)")              # Table 1 CEZ: tvV3 = 0.040 L/kg (bootstrap CV% 8.35; 2.5-97.5% 0.034-0.046)
    lcl <- log(0.195); label("Weight-normalized plasma clearance CL (L/kg/h)")                                   # Table 1 CEZ: tvCL = 0.195 L/kg/h (bootstrap CV% 4.25; 2.5-97.5% 0.182-0.212)
    lq <- log(0.067); label("Weight-normalized distribution clearance to peripheral1 CL2 (L/kg/h)")              # Table 1 CEZ: tvCL2 = 0.067 L/kg/h (bootstrap CV% 21.99; 2.5-97.5% 0.050-0.107)
    lq2 <- log(0.012); label("Weight-normalized distribution clearance to peripheral2 CL3 (L/kg/h)")             # Table 1 CEZ: tvCL3 = 0.012 L/kg/h (bootstrap CV% 7.43; 2.5-97.5% 0.010-0.013)

    # =====================================================================
    # Plasma protein binding -- Kuroda 2021 Results and Methods
    # =====================================================================
    # Measured independently by ultrafiltration on 1, 2 and 3 h plasma
    # samples (not estimated in the NLME fit) and held constant to compute
    # free plasma concentration Cu = fu * Cc for PK/PD target attainment.
    fu <- fixed(0.848); label("Fraction unbound in serum; measured by ultrafiltration (fraction)")               # Results: CEZ serum protein binding = 15.2% +/- 8.5%, so average free fraction = 1 - 0.152 = 0.848

    # =====================================================================
    # Between-subject variability -- Kuroda 2021 Methods
    # =====================================================================
    # Methods 'Pharmacokinetic data analysis' states: 'a random component
    # was added only for V, CL, and V3 for CEZ' (exponential model, Eq. 1)
    # after dropping etas with shrinkage > 0.3 / non-identifiability.
    # However, NO numerical omega^2 or BSV CV% values are reported anywhere
    # in the paper, tables, figures or any supplement (Table 1 CV% is the
    # 50-replicate bootstrap precision of the typical value). Per the
    # standing policy for unreported IIV with structural values present,
    # the three declared etas are encoded as fixed(0) rather than invented;
    # the packaged model therefore simulates typical-value profiles unless
    # variances are supplied. See vignette Errata.
    etalvc ~ fixed(0)   # Methods 'Pharmacokinetic data analysis': exponential BSV on V declared for CEZ; omega^2 not reported
    etalvp2 ~ fixed(0)  # Methods 'Pharmacokinetic data analysis': exponential BSV on V3 declared for CEZ; omega^2 not reported
    etalcl ~ fixed(0)   # Methods 'Pharmacokinetic data analysis': exponential BSV on CL declared for CEZ; omega^2 not reported

    # =====================================================================
    # Residual unexplained variability -- Kuroda 2021 Table 1 (CEZ)
    # =====================================================================
    # Methods Eq. 4: C(t) = f(theta, Time) * (1 + eps1) + eps2 (combined
    # proportional plus additive model in Phoenix WinNonlin).
    # UNITS: Table 1 prints 'ug/L' for stdev0, whereas Methods explicitly
    # states 'The additive sigma was reported as its standard deviation
    # noted with the same units as plasma concentration (ug/mL)', matching
    # the LC-MS/MS assay (LOQ 0.03 ug/mL) and Phoenix's concentration scale.
    # The value 0.0000012 is therefore carried in ug/mL (= mg/L), identical
    # to the resolution of the same group's typo in Kuroda_2023_cephalothin
    # and Kuroda_2024_quinidine_horse; either way the additive term is
    # negligible relative to propSd * Cc even at the 0.03 ug/mL LOQ.
    propSd <- 0.088; label("Proportional residual error (fraction)")                                             # Table 1 CEZ: tvCMultStdev = 0.088 Scalar (bootstrap CV% 9.21; 2.5-97.5% printed swapped as 0.102-0.073)
    addSd <- 0.0000012; label("Additive residual error (ug/mL)")                                                 # Table 1 CEZ: stdev0 = 0.0000012 (bootstrap CV% 27.20; 2.5-97.5% 0.0000006-0.0000018; units read as ug/mL per Methods)
  })

  model({
    # 1. Individual parameters. Table 1 is reported per kg body weight, so
    #    volumes and clearances scale linearly with WT (exponent 1).
    #    Declared BSV terms sit on V1 (vc), V3 (vp2) and CL (cl) only.
    vc <- exp(lvc + etalvc) * WT
    vp <- exp(lvp) * WT
    vp2 <- exp(lvp2 + etalvp2) * WT
    cl <- exp(lcl + etalcl) * WT
    q <- exp(lq) * WT
    q2 <- exp(lq2) * WT

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 3. Three-compartment IV ODE system (Kuroda 2021 Methods).
    #    Intravenous bolus doses enter `central` directly (amt in mg).
    d/dt(central) <- -kel * central -
      k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # 4. Observations. Cc is total plasma cefazolin in ug/mL (= mg/L:
    #    dose in mg, volume in L). Cu is the unbound concentration driving
    #    the 40% fT > MIC PK/PD target (deterministic transform, no error).
    Cc <- central / vc
    Cc_unbound <- fu * Cc

    Cc ~ prop(propSd) + add(addSd)
  })
}
