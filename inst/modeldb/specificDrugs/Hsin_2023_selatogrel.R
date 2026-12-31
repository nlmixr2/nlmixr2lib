Hsin_2023_selatogrel <- function() {
  description <- paste(
    "Semi-mechanistic PK/PD model of subcutaneous selatogrel with the oral P2Y12",
    "antagonists clopidogrel, prasugrel and ticagrelor, used to simulate switching",
    "from selatogrel to oral maintenance therapy after acute myocardial infarction",
    "(Hsin 2023). It is the Henrich 2021 model (selatogrel depot-transit-three-",
    "compartment PK, literature PK of the oral drugs, receptor turnover with",
    "competitive selatogrel, irreversible clopidogrel and prasugrel active",
    "metabolites, allosteric ticagrelor, a cumulative-effect state and a sigmoid PRU",
    "signal) extended with three ternary receptor complexes in which ticagrelor and",
    "a competitive antagonist are bound together (Figure A1). The selatogrel/",
    "ticagrelor complex dissociates at rates proportional to the binary-complex",
    "rates; the proportionality factor is not printed and was back-solved from the",
    "paper's Table 2.",
    sep = " "
  )
  reference <- paste(
    "Hsin CH, Dingemanse J, Henrich A, Bernaud C, Gehin M, Krause A. Mind the Gap:",
    "Model-Based Switching from Selatogrel to Maintenance Therapy with Oral P2Y12",
    "Receptor Antagonists. Biomolecules. 2023;13(9):1365. doi:10.3390/biom13091365.",
    "Base model and all parameter values from Henrich A, Claussen CH, Dingemanse J,",
    "Krause A. CPT Pharmacometrics Syst Pharmacol. 2021;10(7):735-747",
    "(doi:10.1002/psp4.12641), including its Supplementary Material Monolix code;",
    "oral-drug PK structure from Ernest CS et al. J Pharmacokinet Pharmacodyn.",
    "2008;35:593-618 and the FDA Clinical Pharmacology Review of NDA 022433 (2010).",
    sep = " "
  )
  vignette <- "Hsin_2023_selatogrel"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "depot_clopidogrel", "depot_prasugrel", "depot_ticagrelor")

  # States that are not in the canonical compartment register: the three oral
  # comparator depots, the prasugrel and ticagrelor species (no registered
  # suffix), the receptor complexes of prasugrel and ticagrelor, and the
  # empirical cumulative-effect state of Henrich 2021 Figure 2, and the three
  # ternary receptor complexes of Hsin 2023 Figure A1.
  paper_specific_compartments <- c(
    "depot_clopidogrel",
    "depot_prasugrel",
    "central_prasam",
    "central_prasint",
    "peripheral1_prasint",
    "depot_ticagrelor",
    "central_ticagrelor",
    "complex_prasam",
    "complex_ticagrelor",
    "cumeffect",
    "complex_sel_ticagrelor",
    "complex_h4_ticagrelor",
    "complex_prasam_ticagrelor"
  )
  paper_specific_parameters <- c(
    "ldur_clopidogrel",
    "ldur_prasugrel",
    "lk_clopidogrel_oxoclop_ld",
    "lk_clopidogrel_oxoclop_md",
    "lk_oxoclop_h4",
    "lk_prasugrel_prasam_direct",
    "k_prasugrel_prasint"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effects centred at 70 kg on selatogrel CL, Vc, Q, Vp and Q2",
        "(Supplementary Material PK mlxtran, WTtrans = log(WT/70)); exponential",
        "effect centred at 85 kg on prasugrel active-metabolite clearance",
        "(Supplementary Material PK/PD code, PrCL20 = PrCL20X * exp((WTreg - 85) * 0.0140))."
      ),
      source_name = "WT / WTreg"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects centred at 60 years on selatogrel ka, CL, Vc, Q and Vp2 (Supplementary Material PK mlxtran, AGEtrans = log(AGE/60)).",
      source_name = "AGE"
    ),
    BL_PRU = list(
      description = "Naive baseline platelet reactivity, P2Y12 reaction units measured before any P2Y12 antagonist",
      units = "PRU",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters as the individual PRU baseline, PRU0 = BL_PRU * exp(etalrbase)",
        "(Supplementary Material PK/PD code, PRU0 = BSLN * exp(PRU0eta); Methods 'PD model",
        "development'). Subjects on background oral P2Y12 therapy had no naive baseline and",
        "were imputed 200 PRU (Methods 'Data'). Table S1: median 200, range 6-339 PRU."
      ),
      source_name = "BSLN"
    ),
    DIS_ACS = list(
      description = "1 = patient with acute myocardial infarction (STEMI or NSTEMI), 0 = healthy subject or patient with stable coronary artery disease",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Multiplies the selatogrel dissociation constant KdSel by exp(1.60) (Table 2,",
        "betaKdSel_AMI; PK/PD mlxtran tDISshort = {NSTEMI, STEMI} vs reference {CAD,",
        "Healthy}). The same indicator drives the ticagrelor literature terms on",
        "ticagrelor bioavailability and active-metabolite clearance (PK/PD code",
        "regressor ACUTEreg). The analysis' only acute-coronary-syndrome cohort was the",
        "47 AMI patients of study ID-076A202 (Table 1, Table S1)."
      ),
      source_name = "DISname (NSTEMI/STEMI) / ACUTEreg"
    ),
    SEXF = list(
      description = "1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Used only by the literature PK of the oral comparators: prasugrel conversion",
        "clearance PrCL32 = 36.9 * (1 - 0.263 * SEX) and ticagrelor active-metabolite",
        "clearance TiCL20X = 9.06 * exp(-0.374 * SEX) (Supplementary Material PK/PD",
        "code, regressor SEXreg). The code does not state the SEXreg coding; 1 = female is",
        "assumed because it gives the higher ticagrelor active-metabolite exposure in women",
        "reported for ticagrelor."
      ),
      source_name = "SEXreg"
    ),
    RACE_BLACK = list(
      description = "1 = Black or African American, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Ticagrelor bioavailability factor exp(-0.195 * black) (Supplementary Material PK/PD code; black = 1 when RACEreg == 1).",
      source_name = "RACEreg == 1"
    ),
    RACE_ASIAN = list(
      description = "1 = Asian, 0 = otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Ticagrelor bioavailability factor exp(0.330 * asian) (Supplementary Material PK/PD code; asian = 1 when RACEreg == 2).",
      source_name = "RACEreg == 2"
    ),
    CONMED_CYP3A4_INH = list(
      description = "1 = concomitant CYP3A inhibitor, 0 = none",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Ticagrelor literature terms only: total ticagrelor clearance x exp(-0.439) and",
        "active-metabolite clearance x exp(0.688) (Supplementary Material PK/PD code,",
        "regressor INHIBreg). Inhibitor strengths pooled into the indicator are not stated."
      ),
      source_name = "INHIBreg"
    ),
    CONMED_CYP3A4_IND = list(
      description = "1 = concomitant CYP3A inducer, 0 = none",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Ticagrelor literature term only: total ticagrelor clearance x exp(0.742)",
        "(Supplementary Material PK/PD code, regressor INDUCreg). Inducer strengths",
        "pooled into the indicator are not stated."
      ),
      source_name = "INDUCreg"
    ),
    DOSE_CLOPIDOGREL_MG = list(
      description = "Clopidogrel amount of the current administration",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Selects the clopidogrel literature parameter set: a loading dose (> 75 mg; 300",
        "or 600 mg) uses F = 0.491 and k13 = 1.86 1/h, a 75 mg maintenance dose F = 1 and",
        "k13 = 3.93 1/h (Supplementary Material PK/PD code, DFLCO == 2 branch; Methods",
        "'PK model development for other P2Y12 antagonists': 300 mg doses take the 600 mg",
        "values). Per-administration covariate; 0 when no clopidogrel is given."
      ),
      source_name = "DFLCO / DOSECO / MDCO"
    ),
    DOSE_PRASUGREL_MG = list(
      description = "Prasugrel amount of the current administration",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear dose terms of the prasugrel literature PK: PrCL20X = 169 - 0.334 * dose and",
        "Prk13 = 3.86 - 0.0123 * dose (Supplementary Material PK/PD code, PrDose = DOSEPR",
        "for a loading dose or MDPR for a maintenance dose). Per-administration covariate;",
        "0 when no prasugrel is given."
      ),
      source_name = "DOSEPR / MDPR"
    )
  )

  covariatesDataExcluded <- list(
    TBILI = list(
      description = "Total bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Statistically significant on selatogrel CL in the covariate search but below the 20% clinical-relevance criterion; not in the final model (Results 'Selatogrel PK model development')."
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = "Screened on selatogrel CL; not retained (Methods 'Selatogrel PK model development'; Results)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "selatogrel", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "selatogrel", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "selatogrel", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "selatogrel", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "selatogrel", units = "mg", specimen = "tissue", verified = TRUE),
    depot_clopidogrel = list(analyte = "clopidogrel", units = "mg", specimen = "administration site", verified = TRUE),
    central_oxoclop = list(
      analyte = "2-oxo-clopidogrel",
      units = "mg clopidogrel-equivalent",
      specimen = "not applicable",
      verified = TRUE
    ),
    peripheral1_oxoclop = list(
      analyte = "2-oxo-clopidogrel",
      units = "mg clopidogrel-equivalent",
      specimen = "not applicable",
      verified = TRUE
    ),
    central_h4 = list(
      analyte = "clopidogrel active metabolite",
      units = "mg clopidogrel-equivalent",
      specimen = "plasma",
      verified = TRUE
    ),
    depot_prasugrel = list(analyte = "prasugrel", units = "mg", specimen = "administration site", verified = TRUE),
    central_prasint = list(
      analyte = "prasugrel precursor of the active metabolite",
      units = "mg prasugrel-equivalent",
      specimen = "plasma",
      verified = FALSE
    ),
    peripheral1_prasint = list(
      analyte = "prasugrel precursor of the active metabolite",
      units = "mg prasugrel-equivalent",
      specimen = "tissue",
      verified = FALSE
    ),
    central_prasam = list(
      analyte = "prasugrel active metabolite R-138727",
      units = "mg prasugrel-equivalent",
      specimen = "plasma",
      verified = TRUE
    ),
    depot_ticagrelor = list(analyte = "ticagrelor", units = "mg", specimen = "administration site", verified = TRUE),
    central_ticagrelor = list(analyte = "ticagrelor", units = "mg", specimen = "plasma", verified = TRUE),
    central_tam = list(
      analyte = "ticagrelor active metabolite AR-C124910XX",
      units = "mg ticagrelor-equivalent",
      specimen = "plasma",
      verified = TRUE
    ),
    cumeffect = list(
      analyte = "cumulative bound-receptor effect",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    complex = list(
      analyte = "selatogrel-P2Y12 receptor complex",
      units = "nmol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    complex_h4 = list(
      analyte = "clopidogrel active metabolite-P2Y12 receptor complex",
      units = "nmol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    complex_prasam = list(
      analyte = "prasugrel active metabolite-P2Y12 receptor complex",
      units = "nmol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    complex_ticagrelor = list(
      analyte = "ticagrelor or AR-C124910XX-P2Y12 receptor complex",
      units = "nmol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    complex_sel_ticagrelor = list(
      analyte = "P2Y12 receptor with selatogrel and ticagrelor (or AR-C124910XX) bound",
      units = "nmol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    complex_h4_ticagrelor = list(
      analyte = "P2Y12 receptor with the clopidogrel active metabolite and ticagrelor (or AR-C124910XX) bound",
      units = "nmol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    complex_prasam_ticagrelor = list(
      analyte = "P2Y12 receptor with the prasugrel active metabolite and ticagrelor (or AR-C124910XX) bound",
      units = "nmol/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    target = list(analyte = "free P2Y12 receptor", units = "nmol/L", specimen = "blood cell", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 545L,
    n_studies = 6L,
    age_range = "18-85 years",
    age_median = "59 years",
    weight_range = "49.4-160 kg",
    weight_median = "83.0 kg",
    sex_female_pct = 20.4,
    race_ethnicity = c(White = 70.3, Black = 20.9, Asian = 4.0, Hispanic = 3.5, Other = 1.3),
    disease_state = paste(
      "Fit (Henrich 2021): healthy subjects, patients with stable coronary artery",
      "disease and patients with acute myocardial infarction. Simulated (Hsin 2023):",
      "a reference patient with acute myocardial infarction symptoms and no background",
      "P2Y12 therapy"
    ),
    dose_range = paste(
      "Hsin 2023 scenarios: selatogrel 16 mg s.c. or placebo at 0 h; clopidogrel",
      "600 mg at 4 or 12 h; then ticagrelor 90 mg b.i.d. (with or without a 180 mg",
      "loading dose), prasugrel 10 mg o.d. (with or without a 60 mg loading dose) or",
      "clopidogrel 75 mg o.d."
    ),
    regions = "Not stated",
    notes = paste(
      "Hsin 2023 fitted no data: it simulated typical-subject scenarios with the",
      "Henrich 2021 model, extended with ternary complexes, for a 70 kg reference",
      "subject with a naive baseline of 200 PRU (Methods). The counts and",
      "demographics here are those of the Henrich 2021 analysis dataset (4 phase I",
      "and 2 phase II studies; Table 1 and Table S1 of that paper)."
    )
  )

  ini({
    # ---------------------------------------------------------------
    # Selatogrel PK (Table 2, final PK model; reference 70 kg, 60 years)
    # ---------------------------------------------------------------
    lka <- log(5.95)
    label("Absorption rate constant, shared by depot and transit compartment (1/h)") # Table 2, ka = 5.95 1/h (RSE 2.11%)
    lcl <- log(8.51)
    label("Selatogrel clearance (L/h)") # Table 2, CL = 8.51 L/h (RSE 2.15%)
    lvc <- log(17.0)
    label("Selatogrel central volume (L)") # Table 2, Vcent = 17.0 L (RSE 2.33%)
    lq <- log(3.19)
    label("Intercompartmental clearance central to first peripheral (L/h)") # Table 2, Qp1 = 3.19 L/h (RSE 2.92%)
    lvp <- log(51.4)
    label("First peripheral volume (L)") # Table 2, Vp1 = 51.4 L (RSE 2.28%)
    lq2 <- log(4.18)
    label("Intercompartmental clearance first to second peripheral (L/h)") # Table 2, Qp2 = 4.18 L/h (RSE 1.87%)
    lvp2 <- log(448)
    label("Second peripheral volume (L)") # Table 2, Vp2 = 448 L (RSE 25.9%)

    cov_age_ka <- -0.280
    label("Power exponent of age on ka (unitless)") # Table 2, betaka_age = -0.280
    cov_age_cl <- -0.437
    label("Power exponent of age on CL (unitless)") # Table 2, betaCL_age = -0.437
    cov_wt_cl <- 0.678
    label("Power exponent of body weight on CL (unitless)") # Table 2, betaCL_WT = 0.678
    cov_age_vc <- -0.293
    label("Power exponent of age on Vc (unitless)") # Table 2, betaVcent_age = -0.293
    cov_wt_vc <- 0.990
    label("Power exponent of body weight on Vc (unitless)") # Table 2, betaVcent_WT = 0.990
    cov_age_q <- -0.137
    label("Power exponent of age on Q (unitless)") # Table 2, betaQp1_age = -0.137
    cov_wt_q <- 1.00
    label("Power exponent of body weight on Q (unitless)") # Table 2, betaQp1_WT = 1.00
    cov_wt_vp <- 1.58
    label("Power exponent of body weight on Vp (unitless)") # Table 2, betaVp1_WT = 1.58
    cov_wt_q2 <- 1.43
    label("Power exponent of body weight on Q2 (unitless)") # Table 2, betaQp2_WT = 1.43
    cov_age_vp2 <- 1.95
    label("Power exponent of age on Vp2 (unitless)") # Table 2, betaVp2_age = 1.95

    # ---------------------------------------------------------------
    # PD: receptor binding and PRU signal (Table 2, final PK/PD model)
    # ---------------------------------------------------------------
    logitf_receptor50 <- log(0.278 / (1 - 0.278))
    label("Free-receptor fraction giving half-maximal PRU signal, PD50 (fraction)") # Table 2, PD50 = 0.278 (RSE 1.44%); logit-normal in the PK/PD mlxtran
    lhill <- log(2.49)
    label("Hill coefficient of the PRU signal (unitless)") # Table 2, gamma = 2.49 (RSE 3.89%)
    lrbase_target <- fixed(log(1))
    label("Baseline free P2Y12 receptor on an arbitrary scale (nmol/L)") # Table 2, R0 = 1 'Fix'; Results 'baseline of 1 nmol/L'
    lkout <- log(0.00641)
    label("Receptor (platelet) elimination rate constant (1/h)") # Table 2, kout = 0.00641 1/h (RSE 7.94%)
    lec50_cum <- log(0.0473)
    label("Cumulative effect at half-maximal binding enhancement, E50 (unitless)") # Table 2, E50 = 0.0473 (RSE 1.90%)
    lhill_cum <- log(3.63)
    label("Hill coefficient of the cumulative effect (unitless)") # Table 2, gammac = 3.63 (RSE 2.19%)
    lk_cumulative <- log(0.00820)
    label("Rate constant of the cumulative-effect state (1/h)") # Table 2, kCum = 0.00820 1/h (RSE 1.70%)
    lkon <- log(6.57)
    label("Selatogrel binding rate constant to free receptor, kSel (L/nmol/h)") # Table 2, kSel = 6.57 L/nmol/h (RSE 3.49%)
    lkd <- log(11.0)
    label("Selatogrel dissociation constant, KdSel (nmol/L)") # Table 2, KdSel = 11.0 nmol/L (RSE 4.10%)
    cov_dis_acs_kd <- 1.60
    label("Log-scale shift of KdSel in acute myocardial infarction (unitless)") # Table 2, betaKdSel_AMI = 1.60 (RSE 10.7%)
    lemax_kon <- log(2.22)
    label("Maximal cumulative-effect enhancement of selatogrel binding, MkSel (unitless)") # Table 2, MkSel = 2.22 (RSE 1.81%)
    lkon_prasam <- log(0.0071)
    label("Prasugrel active-metabolite binding rate constant, kPr (L/nmol/h)") # Table 2, kPr = 0.0071 L/nmol/h (RSE 12.6%)
    lemax_kon_prasam <- log(1.32)
    label("Maximal cumulative-effect enhancement of prasugrel binding, MkPr (unitless)") # Table 2, MkPr = 1.32 (RSE 1.92%)
    lkon_h4 <- fixed(log(0.00773))
    label("Clopidogrel active-metabolite binding rate constant, kClo (L/nmol/h)") # Table 2, kClo = 0.00773 'Fix' (estimated on phase I data only, Results)
    lkon_ticagrelor <- fixed(log(2.21))
    label("Ticagrelor allosteric binding rate constant, kTi (L/nmol/h)") # Table 2, kTi = 2.21 'Fix' (estimated on phase I data only, Results)
    lkd_ticagrelor <- fixed(log(193))
    label("Ticagrelor dissociation constant, KdTi (nmol/L)") # Table 2, KdTi = 193 nmol/L 'Fix'

    # ---------------------------------------------------------------
    # Hsin 2023 extension: ternary receptor complexes (Figure A1)
    # ---------------------------------------------------------------
    lkoff_ternary_ratio <- fixed(log(5))
    label("Ratio of the selatogrel/ticagrelor-complex dissociation rate constants to the binary ones, koffSel2/koffSel = koffTi2/koffTi (unitless)") # Not printed in Hsin 2023 (Discussion: proportional); back-solved by the maintainers from Table 2 scenarios 1A-4A, least-squares optimum 5.03

    # ---------------------------------------------------------------
    # Clopidogrel literature PK (Ernest 2008), Supplementary Material
    # PK/PD Monolix code; dose in mg of clopidogrel
    # ---------------------------------------------------------------
    ldur_clopidogrel <- fixed(log(0.479))
    label("Duration of zero-order input into the clopidogrel depot, CoD (h)") # Supplementary PK/PD code: CoD = 0.479
    lfdepot_clopidogrel_ld <- fixed(log(0.491))
    label("Clopidogrel loading-dose bioavailability relative to maintenance, CoF (fraction)") # Supplementary PK/PD code: CoF = 0.491 if DFLCO == 2
    lk_clopidogrel_oxoclop_ld <- fixed(log(1.86))
    label("Formation rate constant of 2-oxo-clopidogrel after a loading dose, Cok13 (1/h)") # Supplementary PK/PD code: Cok13 = 1.86 if DFLCO == 2
    lk_clopidogrel_oxoclop_md <- fixed(log(3.93))
    label("Formation rate constant of 2-oxo-clopidogrel after a maintenance dose, Cok13 (1/h)") # Supplementary PK/PD code: Cok13 = 3.93 otherwise
    lk_oxoclop_h4 <- fixed(log(27.4))
    label("Formation rate constant of the clopidogrel active metabolite, Cok32 (1/h)") # Supplementary PK/PD code: Cok32 = 27.4
    lkel_h4 <- fixed(log(2.33))
    label("Elimination rate constant of the clopidogrel active metabolite, Cok20 (1/h)") # Supplementary PK/PD code: Cok20 = 2.33
    lvc_h4 <- fixed(log(1470))
    label("Volume of the clopidogrel active metabolite, CoV2 (L)") # Supplementary PK/PD code: CoV2 = 1470
    lk12_oxoclop <- fixed(log(12.1))
    label("2-oxo-clopidogrel distribution rate constant to its peripheral pool, Cok34 (1/h)") # Supplementary PK/PD code: Cok34 = 12.1
    lk21_oxoclop <- fixed(log(0.0331))
    label("2-oxo-clopidogrel return rate constant from its peripheral pool, Cok43 (1/h)") # Supplementary PK/PD code: Cok43 = 0.0331

    # ---------------------------------------------------------------
    # Prasugrel literature PK (Ernest 2008), Supplementary Material
    # PK/PD Monolix code; dose in mg of prasugrel
    # ---------------------------------------------------------------
    ldur_prasugrel <- fixed(log(0.473))
    label("Duration of zero-order input into the prasugrel depot, PrD (h)") # Supplementary PK/PD code: PrD = 0.473 (PrF = 1)
    lk_prasugrel_prasam_direct <- fixed(log(6.55))
    label("Direct formation rate constant of the prasugrel active metabolite from the depot, Prk12 (1/h)") # Supplementary PK/PD code: Prk12 = 6.55
    k_prasugrel_prasint <- fixed(3.86)
    label("Formation rate constant of the prasugrel precursor at zero dose, Prk13 intercept (1/h)") # Supplementary PK/PD code: Prk13 = 3.86 - 0.0123 * PrDose
    cov_dose_k_prasugrel_prasint <- fixed(-0.0123)
    label("Linear dose slope of the prasugrel precursor formation rate constant (1/h/mg)") # Supplementary PK/PD code: Prk13 = 3.86 - 0.0123 * PrDose
    cl_prasam <- fixed(169)
    label("Prasugrel active-metabolite clearance at zero dose and 85 kg, PrCL20X intercept (L/h)") # Supplementary PK/PD code: PrCL20X = 169 - 0.334 * PrDose
    cov_dose_cl_prasam <- fixed(-0.334)
    label("Linear dose slope of the prasugrel active-metabolite clearance (L/h/mg)") # Supplementary PK/PD code: PrCL20X = 169 - 0.334 * PrDose
    cov_wt_cl_prasam <- fixed(0.0140)
    label("Exponential body-weight coefficient on prasugrel active-metabolite clearance (1/kg)") # Supplementary PK/PD code: PrCL20 = PrCL20X * exp((WTreg - 85) * 0.0140)
    lvc_prasam <- fixed(log(66.4))
    label("Volume of the prasugrel active metabolite, PrV2 (L)") # Supplementary PK/PD code: PrV2 = 66.4
    lvc_prasint <- fixed(log(60.5))
    label("Volume of the prasugrel precursor, PrV3 (L)") # Supplementary PK/PD code: PrV3 = 60.5
    lcl_prasint <- fixed(log(36.9))
    label("Conversion clearance of the precursor to the prasugrel active metabolite in men, PrCL32 (L/h)") # Supplementary PK/PD code: PrCL32 = 36.9 * (1 + SEXreg * (-0.263))
    cov_sexf_cl_prasint <- fixed(-0.263)
    label("Fractional change of the precursor conversion clearance in women (fraction)") # Supplementary PK/PD code: PrCL32 = 36.9 * (1 + SEXreg * (-0.263))
    lk12_prasint <- fixed(log(0.562))
    label("Precursor distribution rate constant to its peripheral pool, Prk34 (1/h)") # Supplementary PK/PD code: Prk34 = 0.562
    lk21_prasint <- fixed(log(0.218))
    label("Precursor return rate constant from its peripheral pool, Prk43 (1/h)") # Supplementary PK/PD code: Prk43 = 0.218

    # ---------------------------------------------------------------
    # Ticagrelor literature PK (FDA review NDA 022433), Supplementary
    # Material PK/PD Monolix code; dose in mg of ticagrelor
    # ---------------------------------------------------------------
    lka_ticagrelor <- fixed(log(0.676))
    label("Ticagrelor absorption rate constant, Tika (1/h)") # Supplementary PK/PD code: Tika = 0.676
    lvc_ticagrelor <- fixed(log(221))
    label("Ticagrelor volume, TiV1 (L)") # Supplementary PK/PD code: TiV1 = 221
    lcl_ticagrelor <- fixed(log(14.9))
    label("Total ticagrelor clearance, TiCLtot (L/h)") # Supplementary PK/PD code: TiCLtot = 14.9 * exp(-0.439 * INHIBreg) * exp(0.742 * INDUCreg)
    fm_tam <- fixed(0.22)
    label("Fraction of ticagrelor clearance forming AR-C124910XX, TiFCL (fraction)") # Supplementary PK/PD code: TiFCL = 0.22
    lvc_tam <- fixed(log(13.1))
    label("AR-C124910XX volume, TiV2 (L)") # Supplementary PK/PD code: TiV2 = 13.1
    lcl_tam <- fixed(log(9.06))
    label("AR-C124910XX clearance in men, TiCL20X (L/h)") # Supplementary PK/PD code: TiCL20X = 9.06 * exp(-0.374 * SEXreg)
    cov_dis_acs_fdepot_ticagrelor <- fixed(-0.230)
    label("Log-scale acute-coronary-syndrome effect on ticagrelor bioavailability (unitless)") # Supplementary PK/PD code: TiF = exp(-0.230 * ACUTEreg) * ...
    cov_race_black_fdepot_ticagrelor <- fixed(-0.195)
    label("Log-scale Black-race effect on ticagrelor bioavailability (unitless)") # Supplementary PK/PD code: TiF = ... * exp(-0.195 * black) * ...
    cov_race_asian_fdepot_ticagrelor <- fixed(0.330)
    label("Log-scale Asian-race effect on ticagrelor bioavailability (unitless)") # Supplementary PK/PD code: TiF = ... * exp(0.330 * asian)
    cov_cyp3a4_inh_cl_ticagrelor <- fixed(-0.439)
    label("Log-scale CYP3A-inhibitor effect on total ticagrelor clearance (unitless)") # Supplementary PK/PD code: TiCLtot ... exp(-0.439 * INHIBreg)
    cov_cyp3a4_ind_cl_ticagrelor <- fixed(0.742)
    label("Log-scale CYP3A-inducer effect on total ticagrelor clearance (unitless)") # Supplementary PK/PD code: TiCLtot ... exp(0.742 * INDUCreg)
    cov_sexf_cl_tam <- fixed(-0.374)
    label("Log-scale female effect on AR-C124910XX clearance (unitless)") # Supplementary PK/PD code: TiCL20X = 9.06 * exp(-0.374 * SEXreg)
    cov_cyp3a4_inh_cl_tam <- fixed(0.688)
    label("Log-scale CYP3A-inhibitor effect on AR-C124910XX clearance (unitless)") # Supplementary PK/PD code: TiCL20 = TiCL20X * exp(0.688 * INHIBreg) * ...
    cov_dis_acs_cl_tam <- fixed(-0.200)
    label("Log-scale acute-coronary-syndrome effect on AR-C124910XX clearance (unitless)") # Supplementary PK/PD code: TiCL20 = ... * exp(-0.200 * ACUTEreg)

    # ---------------------------------------------------------------
    # IIV. Table 2 reports omega as a standard deviation (footnote:
    # CV = 100 * sqrt(exp(omega^2) - 1)); variances below are omega^2.
    # Covariances = corr * omega_i * omega_j.
    # ---------------------------------------------------------------
    etalka ~ 0.131044 # Table 2, omega ka = 0.362 (CV 37.4%)
    etalcl + etalvc + etalq ~ c(
      0.088209,
      0.0660136, 0.094249,
      0.0685945, 0.03525, 0.108241
    ) # Table 2, omega CL 0.297, Vcent 0.307, Qp1 0.329; corr CL-Vcent 0.724, CL-Qp1 0.702, Vcent-Qp1 0.349
    etalvp ~ 0.032761 # Table 2, omega Vp1 = 0.181 (CV 18.2%)
    etalvp2 ~ 1.3924 # Table 2, omega Vp2 = 1.18 (CV 174%)

    etalrbase ~ 0.00481636 # Table 2, omega PRU0 = 0.0694 (CV 6.95%); normal eta on log(PRU0)
    etalogitf_receptor50 ~ fixed(0.0025) # Table 2, omega PD50 = 0.05 'fix' (logit scale)
    etalhill ~ 0.410881 # Table 2, omega gamma = 0.641 (CV 71.3%)
    etalkout ~ 0.570025 # Table 2, omega kout = 0.755 (CV 87.7%)
    etalec50_cum ~ fixed(0.0025) # Table 2, omega E50 = 0.05 'fix'
    etalhill_cum ~ fixed(0.0025) # Table 2, omega gammac = 0.05 'fix'
    etalk_cumulative ~ fixed(0.0025) # Table 2, omega kCum = 0.05 'fix'
    etalkon ~ fixed(0.0025) # Table 2, omega kSel = 0.05 'fix'
    etalkd ~ 0.293764 # Table 2, omega KdSel = 0.542 (CV 58.4%)
    etalemax_kon ~ fixed(0.0025) # Table 2, omega MkSel = 0.05 'fix'
    etalkon_prasam ~ 0.524176 # Table 2, omega kPr = 0.724 (CV 83.0%)
    etalemax_kon_prasam ~ fixed(0.0025) # Table 2, omega MkPr = 0.05 'fix'
    etalkon_h4 ~ fixed(0.242064) # Table 2, omega kClo = 0.492 'fix' (CV 52.3%)
    etalkon_ticagrelor ~ fixed(0.0025) # Table 2, omega kTi = 0.05 'fix'
    etalkd_ticagrelor ~ fixed(0.239121) # Table 2, omega KdTi = 0.489 'fix' (CV 52.0%)

    # ---------------------------------------------------------------
    # Residual error (Table 2)
    # ---------------------------------------------------------------
    propSd <- 0.140
    label("Proportional residual error, selatogrel concentration (fraction)") # Table 2, b1 = 0.140
    addSd_PRU <- 3.65
    label("Additive residual error; PRU (unitless)") # Table 2, a2 = 3.65
    propSd_PRU <- 0.170
    label("Proportional residual error, PRU (fraction)") # Table 2, b2 = 0.170
  })

  model({
    # Molecular weights used by the authors' code to convert ng/mL to nmol/L
    # (Supplementary Material PK/PD Monolix code).
    mw_sel <- 655.07
    mw_h4 <- 337.818
    mw_prasam <- 409.47
    mw_ticagrelor <- 522.567
    mw_tam <- 522.567 - 44.052

    # Selatogrel individual PK parameters (power covariates, 70 kg / 60 years)
    ka <- exp(lka + etalka) * (AGE / 60)^cov_age_ka
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (AGE / 60)^cov_age_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc * (AGE / 60)^cov_age_vc
    q <- exp(lq + etalq) * (WT / 70)^cov_wt_q * (AGE / 60)^cov_age_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vp
    q2 <- exp(lq2) * (WT / 70)^cov_wt_q2
    vp2 <- exp(lvp2 + etalvp2) * (AGE / 60)^cov_age_vp2

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k23 <- q2 / vp
    k32 <- q2 / vp2

    # Clopidogrel: loading-dose (> 75 mg) versus maintenance parameter set
    ld_clo <- 0
    if (DOSE_CLOPIDOGREL_MG > 75) {
      ld_clo <- 1
    }
    f_clo <- ld_clo * exp(lfdepot_clopidogrel_ld) + (1 - ld_clo)
    k_oxoclop <- ld_clo * exp(lk_clopidogrel_oxoclop_ld) + (1 - ld_clo) * exp(lk_clopidogrel_oxoclop_md)
    k_oxoclop_h4 <- exp(lk_oxoclop_h4)
    kel_h4 <- exp(lkel_h4)
    vc_h4 <- exp(lvc_h4)
    k12_oxoclop <- exp(lk12_oxoclop)
    k21_oxoclop <- exp(lk21_oxoclop)

    # Prasugrel: dose-dependent precursor formation and active-metabolite clearance
    k_prasugrel_prasam_direct <- exp(lk_prasugrel_prasam_direct)
    k_prasint_form <- k_prasugrel_prasint + cov_dose_k_prasugrel_prasint * DOSE_PRASUGREL_MG
    cl_prasam_i <- (cl_prasam + cov_dose_cl_prasam * DOSE_PRASUGREL_MG) * exp((WT - 85) * cov_wt_cl_prasam)
    vc_prasam <- exp(lvc_prasam)
    vc_prasint <- exp(lvc_prasint)
    cl_prasint <- exp(lcl_prasint) * (1 + cov_sexf_cl_prasint * SEXF)
    kel_prasam <- cl_prasam_i / vc_prasam
    k_prasam <- cl_prasint / vc_prasint
    k12_prasint <- exp(lk12_prasint)
    k21_prasint <- exp(lk21_prasint)

    # Ticagrelor and AR-C124910XX
    ka_ticagrelor <- exp(lka_ticagrelor)
    f_ticagrelor <- exp(cov_dis_acs_fdepot_ticagrelor * DIS_ACS +
      cov_race_black_fdepot_ticagrelor * RACE_BLACK +
      cov_race_asian_fdepot_ticagrelor * RACE_ASIAN)
    vc_ticagrelor <- exp(lvc_ticagrelor)
    cl_ticagrelor <- exp(lcl_ticagrelor + cov_cyp3a4_inh_cl_ticagrelor * CONMED_CYP3A4_INH +
      cov_cyp3a4_ind_cl_ticagrelor * CONMED_CYP3A4_IND)
    vc_tam <- exp(lvc_tam)
    cl_tam <- exp(lcl_tam + cov_sexf_cl_tam * SEXF + cov_cyp3a4_inh_cl_tam * CONMED_CYP3A4_INH +
      cov_dis_acs_cl_tam * DIS_ACS)
    k_tam <- cl_ticagrelor / vc_ticagrelor * fm_tam
    kel_ticagrelor <- cl_ticagrelor / vc_ticagrelor * (1 - fm_tam)
    kel_tam <- cl_tam / vc_tam

    # PD individual parameters
    rbase <- BL_PRU * exp(etalrbase)
    f_receptor50 <- expit(logitf_receptor50 + etalogitf_receptor50)
    hill <- exp(lhill + etalhill)
    rbase_target <- exp(lrbase_target)
    kout <- exp(lkout + etalkout)
    kin <- rbase_target * kout
    ec50_cum <- exp(lec50_cum + etalec50_cum)
    hill_cum <- exp(lhill_cum + etalhill_cum)
    k_cumulative <- exp(lk_cumulative + etalk_cumulative)
    kon <- exp(lkon + etalkon)
    kd <- exp(lkd + etalkd + cov_dis_acs_kd * DIS_ACS)
    koff <- kon * kd
    emax_kon <- exp(lemax_kon + etalemax_kon)
    kon_prasam <- exp(lkon_prasam + etalkon_prasam)
    emax_kon_prasam <- exp(lemax_kon_prasam + etalemax_kon_prasam)
    kon_h4 <- exp(lkon_h4 + etalkon_h4)
    kon_ticagrelor <- exp(lkon_ticagrelor + etalkon_ticagrelor)
    kd_ticagrelor <- exp(lkd_ticagrelor + etalkd_ticagrelor)
    koff_ticagrelor <- kon_ticagrelor * kd_ticagrelor
    # Dissociation from the selatogrel/ticagrelor complex, proportional to the
    # binary-complex rates (Hsin 2023 Discussion): koffSel2 and koffTi2
    koff_ternary_ratio <- exp(lkoff_ternary_ratio)
    koff2 <- koff_ternary_ratio * koff
    koff_ticagrelor2 <- koff_ternary_ratio * koff_ticagrelor

    # Molar concentrations (nmol/L) driving receptor binding; amounts in mg,
    # volumes in L, so amount / volume * 1000 is ng/mL
    c_sel_nm <- central / vc * 1000 / mw_sel * 1000
    Cc_h4 <- central_h4 / vc_h4 * 1000
    c_h4_nm <- Cc_h4 / mw_h4 * 1000
    Cc_prasam <- central_prasam / vc_prasam * 1000
    c_prasam_nm <- Cc_prasam / mw_prasam * 1000
    Cc_ticagrelor <- central_ticagrelor / vc_ticagrelor * 1000
    Cc_tam <- central_tam / vc_tam * 1000
    c_tic_total_nm <- Cc_ticagrelor / mw_ticagrelor * 1000 + Cc_tam / mw_tam * 1000

    # Cumulative-effect modulation of selatogrel and prasugrel binding
    fcum <- cumeffect^hill_cum / (ec50_cum^hill_cum + cumeffect^hill_cum)
    fk_sel <- 1 + emax_kon * fcum
    fk_prasam <- 1 + emax_kon_prasam * fcum
    target_bound <- complex + complex_h4 + complex_prasam + complex_ticagrelor +
      complex_sel_ticagrelor + complex_prasam_ticagrelor

    # Selatogrel PK
    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - ka * transit1
    d/dt(central) <- ka * transit1 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1 - k23 * peripheral1 + k32 * peripheral2
    d/dt(peripheral2) <- k23 * peripheral1 - k32 * peripheral2

    # Clopidogrel PK
    d/dt(depot_clopidogrel) <- -k_oxoclop * depot_clopidogrel
    d/dt(central_oxoclop) <- k_oxoclop * depot_clopidogrel - k_oxoclop_h4 * central_oxoclop -
      k12_oxoclop * central_oxoclop + k21_oxoclop * peripheral1_oxoclop
    d/dt(peripheral1_oxoclop) <- k12_oxoclop * central_oxoclop - k21_oxoclop * peripheral1_oxoclop
    d/dt(central_h4) <- k_oxoclop_h4 * central_oxoclop - kel_h4 * central_h4

    # Prasugrel PK
    d/dt(depot_prasugrel) <- -k_prasint_form * depot_prasugrel - k_prasugrel_prasam_direct * depot_prasugrel
    d/dt(central_prasint) <- k_prasint_form * depot_prasugrel - k_prasam * central_prasint -
      k12_prasint * central_prasint + k21_prasint * peripheral1_prasint
    d/dt(peripheral1_prasint) <- k12_prasint * central_prasint - k21_prasint * peripheral1_prasint
    d/dt(central_prasam) <- k_prasugrel_prasam_direct * depot_prasugrel + k_prasam * central_prasint -
      kel_prasam * central_prasam

    # Ticagrelor PK
    d/dt(depot_ticagrelor) <- -ka_ticagrelor * depot_ticagrelor
    d/dt(central_ticagrelor) <- ka_ticagrelor * depot_ticagrelor - k_tam * central_ticagrelor -
      kel_ticagrelor * central_ticagrelor
    d/dt(central_tam) <- k_tam * central_ticagrelor - kel_tam * central_tam

    # Receptor binding PD: Henrich 2021 Supplementary Material 'Differential
    # equations', extended with the three ternary receptor complexes of Hsin
    # 2023 Figure A1. Ticagrelor binds allosterically to the free receptor and
    # to each competitive-antagonist complex (kTi); selatogrel, the clopidogrel
    # active metabolite and the prasugrel active metabolite bind the
    # ticagrelor complex (kSel, kClo, kPr). The selatogrel/ticagrelor complex
    # loses ticagrelor at koffTi2 and selatogrel at koffSel2; the
    # clopidogrel/ticagrelor and prasugrel/ticagrelor complexes lose ticagrelor
    # at koffTi. The cumulative-effect modulation (fkSel, fkPr) acts on binding
    # to the free receptor only, and the clopidogrel/ticagrelor complex has no
    # kCum input, as drawn in Figure A1.
    b_sel <- kon * c_sel_nm
    b_ticagrelor <- kon_ticagrelor * c_tic_total_nm
    b_h4 <- kon_h4 * c_h4_nm
    b_prasam <- kon_prasam * c_prasam_nm
    d/dt(cumeffect) <- k_cumulative * target_bound / rbase_target - k_cumulative * cumeffect
    d/dt(complex) <- b_sel * fk_sel * target - koff * complex -
      b_ticagrelor * complex + koff_ticagrelor2 * complex_sel_ticagrelor - kout * complex
    d/dt(complex_h4) <- b_h4 * target - b_ticagrelor * complex_h4 +
      koff_ticagrelor * complex_h4_ticagrelor - kout * complex_h4
    d/dt(complex_prasam) <- b_prasam * fk_prasam * target - b_ticagrelor * complex_prasam +
      koff_ticagrelor * complex_prasam_ticagrelor - kout * complex_prasam
    d/dt(complex_ticagrelor) <- b_ticagrelor * target - koff_ticagrelor * complex_ticagrelor -
      b_sel * complex_ticagrelor + koff2 * complex_sel_ticagrelor -
      b_h4 * complex_ticagrelor - b_prasam * complex_ticagrelor - kout * complex_ticagrelor
    d/dt(complex_sel_ticagrelor) <- b_ticagrelor * complex + b_sel * complex_ticagrelor -
      koff_ticagrelor2 * complex_sel_ticagrelor - koff2 * complex_sel_ticagrelor -
      kout * complex_sel_ticagrelor
    d/dt(complex_h4_ticagrelor) <- b_ticagrelor * complex_h4 + b_h4 * complex_ticagrelor -
      koff_ticagrelor * complex_h4_ticagrelor - kout * complex_h4_ticagrelor
    d/dt(complex_prasam_ticagrelor) <- b_ticagrelor * complex_prasam +
      b_prasam * complex_ticagrelor - koff_ticagrelor * complex_prasam_ticagrelor -
      kout * complex_prasam_ticagrelor
    d/dt(target) <- kin - b_sel * fk_sel * target + koff * complex -
      b_h4 * target - b_prasam * fk_prasam * target -
      b_ticagrelor * target + koff_ticagrelor * complex_ticagrelor -
      kout * target
    target(0) <- rbase_target

    # Oral comparators: zero-order input into their depots (rate = -2 on the
    # dose record) and bioavailability
    dur(depot_clopidogrel) <- exp(ldur_clopidogrel)
    f(depot_clopidogrel) <- f_clo
    dur(depot_prasugrel) <- exp(ldur_prasugrel)
    f(depot_ticagrelor) <- f_ticagrelor

    # Observations
    Cc <- central / vc * 1000
    frf <- target / rbase_target
    PRU <- rbase * (1 + f_receptor50^hill) * frf^hill / (f_receptor50^hill + frf^hill)
    IPA <- (rbase - PRU) / rbase * 100

    Cc ~ prop(propSd)
    PRU ~ add(addSd_PRU) + prop(propSd_PRU) + combined1()
  })
}
