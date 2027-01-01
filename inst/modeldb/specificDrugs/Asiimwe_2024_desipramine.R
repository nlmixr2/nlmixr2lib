Asiimwe_2024_desipramine <- function() {
  description <- paste(
    "Semi-mechanistic population PK model for oral desipramine in healthy adult",
    "CYP2D6 normal/extensive metabolizers (Asiimwe 2024): depot plus three",
    "first-order absorption transit compartments feeding a well-stirred liver",
    "compartment (body-weight-scaled hepatic blood flow QHB = 3.75 * WT^0.75 L/h,",
    "liver volume 1 L, plasma unbound fraction 0.2, blood-to-plasma ratio 0.96)",
    "coupled to two-compartment systemic disposition (central and peripheral).",
    "Correlated between-subject variability on intrinsic hepatic clearance,",
    "transit rate constant, and apparent central volume (CLint-Vc covariance",
    "fixed to zero), with combined proportional and additive residual error."
  )
  reference <- paste(
    "Asiimwe IG, Ndzamba BS, Mouksassi S, Pillai GC, Lombard A, Lang J.",
    "Machine-Learning Assisted Screening of Correlated Covariates: Application",
    "to Clinical Data of Desipramine. AAPS J. 2024;26(4):63.",
    "doi:10.1208/s12248-024-00934-6.",
    "Model structure and fixed physiological constants verified against",
    "Supplementary Information MOESM1 (Table S1, Fig. S2) and MOESM2",
    "(run12.mod, run12.lst, run12.ext, 0_helper_functions.R)."
  )
  vignette <- "Asiimwe_2024_desipramine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives hepatic blood flow (QHB = 3.75 * WT^0.75 L/h) and hepatic",
        "plasma flow (QH = QHB * 0.96 L/h) in the well-stirred liver",
        "compartment (MOESM2 run12.mod $PK). Cohort mean (SD) 74.6 (12.0) kg,",
        "median 76.4 kg (range 47.2-101 kg; MOESM1 Table S1)."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in ML/SCM covariate analysis (MOESM1 Table S1, Table S3; median 43.0, range 21.0-75.0 years); not included in the published structural model (Table I, run12.mod).",
      source_name = "AGE"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in ML/SCM covariate analysis (MOESM1 Table S1, Table S3; median 25.4, range 18.5-34.7 kg/m^2); not included in the published structural model.",
      source_name = "BMI"
    ),
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in ML/SCM covariate analysis (MOESM1 Table S1, Table S3; median 52.1, range 32.5-72.5 kg); selected on Vc in the authors' separate unpublished clinical covariate model, whose parameter estimates are not reported in Asiimwe 2024.",
      source_name = "FFM"
    ),
    SEXF = list(
      description = "Sex indicator (female)",
      units = "(binary)",
      type = "categorical",
      reference_category = "Male (0)",
      notes = "Screened in ML/SCM covariate analysis (MOESM1 Table S1, 50.0% female; source SEX coded 0 = female, 1 = male in Text S1); not included in the published structural model.",
      source_name = "SEX"
    ),
    RACE_OTHER = list(
      description = "Race indicator (non-Caucasian / Other)",
      units = "(binary)",
      type = "categorical",
      reference_category = "Caucasian (0)",
      notes = "Screened in ML/SCM covariate analysis (MOESM1 Table S1, 85.1% Caucasian, 14.9% Other); selected on CLint in the authors' separate unpublished clinical covariate model, whose parameter estimates are not reported in Asiimwe 2024.",
      source_name = "RACE"
    ),
    SMOKE = list(
      description = "Current smoker indicator",
      units = "(binary)",
      type = "categorical",
      reference_category = "Non-smoker (0)",
      notes = "Screened in ML/SCM covariate analysis (MOESM1 Table S1, 26.3% smokers); not included in the published structural model.",
      source_name = "SMK"
    ),
    ALCOHOL_USE = list(
      description = "Alcohol use indicator",
      units = "(binary)",
      type = "categorical",
      reference_category = "No alcohol use (0)",
      notes = "Screened in ML/SCM covariate analysis (MOESM1 Table S1, 40.4% alcohol users); not included in the published structural model.",
      source_name = "ALC"
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in ML/SCM covariate analysis (MOESM1 Table S1; median 13.1, range 8.2-33.1 U/L); not included in the published structural model.",
      source_name = "ALT"
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in ML/SCM covariate analysis (MOESM1 Table S1; median 16.6, range 11.7-35.7 U/L); not included in the published structural model.",
      source_name = "AST"
    ),
    GGT = list(
      description = "Gamma-glutamyl transferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in ML/SCM covariate analysis (MOESM1 Table S1; median 14.2, range 7.6-63.3 U/L); not included in the published structural model.",
      source_name = "GGT"
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in ML/SCM covariate analysis (MOESM1 Table S1; median 8.2, range 3.4-27.6 umol/L); selected on CLint in the authors' separate unpublished clinical covariate model, whose parameter estimates are not reported in Asiimwe 2024.",
      source_name = "BIL"
    ),
    TPRO = list(
      description = "Total serum protein",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in ML/SCM covariate analysis (MOESM1 Table S1; median 74.9, range 66.8-85.0 g/L); not included in the published structural model.",
      source_name = "TOT"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in ML/SCM simulation analysis (MOESM1 Table S1; median 77.5, range 66.0-107.3 umol/L); not included in the published structural model.",
      source_name = "CRE"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (CKD-EPI without race)",
      units = "mL/min/1.73m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in ML/SCM clinical covariate analysis (MOESM1 Table S3, Fig. S1 footnote f; derived from serum creatinine and sex via CKD-EPI without race); not included in the published structural model. Tablet formulation (FORM: 50-mg unspecified tablet, 2x25-mg Pertofran, or 75-mg Norpramin) was also screened and selected in the unpublished clinical covariate model.",
      source_name = "eGFR"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "desipramine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "desipramine", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "desipramine", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "desipramine", units = "mg", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "desipramine", units = "mg", specimen = "tissue", verified = TRUE),
    central = list(analyte = "desipramine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "desipramine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 114L,
    n_studies = 7L,
    age_range = "21.0-75.0 years",
    age_median = "43.0 years",
    weight_range = "47.2-101 kg",
    weight_median = "76.4 kg",
    sex_female_pct = 50.0,
    race_ethnicity = c(Caucasian = 85.1, Other = 14.9),
    disease_state = "Healthy adult volunteers (CYP2D6 normal/extensive metabolizers) in desipramine-only control arms of seven drug-drug interaction studies",
    dose_range = "50 mg (69 subjects on unspecified 50-mg tablet; 34 subjects on two 25-mg Pertofran tablets) or 75 mg (11 subjects on 75-mg Norpramin tablet) single oral dose",
    sampling = "1,121 plasma desipramine observations across 114 subjects (MOESM2 run12.lst); standard schedule 0, 0.5, 1, 2, 3, 4, 6, 8, 12, 24, 48, 72, 96, 120, 144 h (Methods)",
    notes = "Baseline demographics from MOESM1 Table S1: mean (SD) age 44.0 (12.7) years, weight 74.6 (12.0) kg, BMI 25.5 (3.39) kg/m^2, FFM 51.7 (10.5) kg; 57 female, 57 male; 97 Caucasian, 17 Other; 30 smokers (26.3%), 46 alcohol users (40.4%). Expanded from Gueorguieva et al. 2010 (Br J Clin Pharmacol 70:523-536)."
  )

  ini({
    # Structural PK parameters (Table I 'Pharmacokinetic Parameter Estimates
    # from the Structural Model'; cross-checked against MOESM2 run12.ext)
    lclint <- log(482.217); label("Intrinsic hepatic clearance, CLint (L/h)") # Table I 'CLint (L/h)' 482.217 (RSE 6.7%); MOESM2 run12.ext THETA1 = 482.233
    lktr <- log(1.265); label("Absorption transit rate constant across 3 transit compartments, KTR (1/h)") # Table I 'KTR (/h)' 1.265 (RSE 3.7%); MOESM2 run12.ext THETA2 = 1.26482
    lvc <- log(891.995); label("Apparent central volume of distribution, Vc (L)") # Table I 'Vc (L)' 891.995 (RSE 5.2%); MOESM2 run12.ext THETA3 = 892.036
    lvp <- log(368.922); label("Apparent peripheral volume of distribution, Vp (L)") # Table I 'Vp (L)' 368.922 (RSE 10.9%); MOESM2 run12.ext THETA4 = 368.922
    lq <- log(79.034); label("Inter-compartmental clearance, Q (L/h)") # Table I 'Q (L/h)' 79.034 (RSE 18.6%); MOESM2 run12.ext THETA6 = 79.0330
    lfdepot <- fixed(log(1)); label("Pre-hepatic oral bioavailability fraction, F1 (fraction)") # MOESM2 run12.mod $THETA(5) = (1) FIX ;BIO

    # Physiological constants of the well-stirred liver model (MOESM2 run12.mod $PK)
    lv_liver <- fixed(log(1)); label("Liver compartment volume, VH (L)") # MOESM2 run12.mod $PK VH = 1 (PMID: 30091858)
    fu <- fixed(0.2); label("Fraction of desipramine unbound in plasma, FU (fraction)") # MOESM2 run12.mod $PK FU = 0.2
    bpr <- fixed(0.96); label("Desipramine blood-to-plasma concentration ratio, BPR (unitless)") # MOESM2 run12.mod $PK BPR = 0.96

    # Between-subject variability (Table I & MOESM2 run12.mod $OMEGA BLOCK(3);
    # OMEGA(3,1) is held at 0 per NONMEM BLOCK(3) convention, verified in run12.ext)
    etalclint + etalktr + etalvc ~ c(
      0.626,
      0.046, 0.104,
      fixed(0), 0.037, 0.109
    ) # Table I 'BSV CLint' 0.626 (RSE 13.4%, shrinkage 0.9%), 'BSV CLint~BSV KTR' 0.046 (50.3%), 'BSV KTR' 0.104 (15.0%, shrinkage 3.7%), 'BSV KTR ~ BSV Vc' 0.037 (34.5%), 'BSV Vc' 0.109 (18.2%, shrinkage 9.9%)

    # Residual unexplained variability (MOESM2 run12.mod $ERROR Y = F + F*ERR(1) + ERR(2);
    # Table I prints NONMEM $SIGMA variances 0.024 and 0.139 -> SD = sqrt(variance))
    propSd <- 0.1549; label("Proportional residual error SD (fraction)") # sqrt(0.024) from Table I 'Proportional error' variance 0.024 (RSE 16.1%, shrinkage 14.6%); run12.ext SD = 0.1560
    addSd <- 0.3728; label("Additive residual error SD (ng/mL)") # sqrt(0.139) from Table I 'Additive error (ng/mL)' variance 0.139 (RSE 28.6%, shrinkage 14.6%); run12.ext SD = 0.3727
  })

  model({
    # 1. Individual PK parameters
    clint <- exp(lclint + etalclint)
    ktr <- exp(lktr + etalktr)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq)
    fdepot <- exp(lfdepot)
    v_liver <- exp(lv_liver)

    # 2. Well-stirred hepatic clearance model (MOESM2 run12.mod $PK & 0_helper_functions.R)
    qhb <- 3.75 * WT^0.75
    qh <- qhb * bpr
    fu_blood <- fu / bpr
    eh <- clint * fu_blood / (qh + clint * fu_blood)
    fh <- 1 - eh
    clh <- qh * eh

    # 3. Micro-rate constants (MOESM2 run12.mod $PK & MOESM1 Fig. S2)
    k42 <- fh * qh / v_liver
    k40 <- clh / v_liver
    k24 <- qh / vc
    k23 <- q / vc
    k32 <- q / vp

    # 4. ODE system: depot -> transit1..3 -> liver <-> central <-> peripheral1
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(liver) <- ktr * transit3 - (k40 + k42) * liver + k24 * central
    d/dt(central) <- k42 * liver - (k24 + k23) * central + k32 * peripheral1
    d/dt(peripheral1) <- k23 * central - k32 * peripheral1

    # 5. Pre-hepatic bioavailability
    f(depot) <- fdepot

    # 6. Plasma concentration (mg/L * 1000 = ng/mL) and combined residual error
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
