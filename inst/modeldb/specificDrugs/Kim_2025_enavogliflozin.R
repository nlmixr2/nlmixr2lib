Kim_2025_enavogliflozin <- function() {
  description <- paste(
    "Three-compartment population PK model for oral enavogliflozin (a selective",
    "SGLT2 inhibitor) in Korean healthy volunteers, patients with type 2",
    "diabetes mellitus, and patients with renal or hepatic impairment (Kim",
    "2025, PAGE 33 Abstr 11506). Zero-order absorption of duration D1 directly",
    "into the central compartment preceded by an absorption lag time ALAG1,",
    "with first-order linear elimination and two peripheral compartments;",
    "clearances and volumes are apparent (CL/F, V1/F, Q2/F, V2/F, Q3/F, V3/F).",
    "Food status increases D1 multiplicatively via 1 + 10.3 * FED (fixed from",
    "the prior-base full-PK model), and age affects CL/F as a power function",
    "referenced to 46.89 years. Correlated log-normal IIV on CL/F and V1/F",
    "(r = 0.67) plus fixed log-normal IIV on ALAG1, V2/F, and V3/F. Separate",
    "log-scale (additive on log-transformed concentrations) residual errors",
    "for intensive full-PK and sparse trough-PK datasets."
  )
  reference <- "Kim Y, Yang E, Nah J, Cho JM, Jeong Y, Lee S. Pharmacokinetic Modeling of Enavogliflozin, a Sodium Glucose Co-transporter 2 Inhibitor, in Korean Healthy Volunteers and Patients with Type 2 Diabetes Mellitus. PAGE 33 (2025) Abstr 11506 [www.page-meeting.org/?abstract=11506]."
  vignette <- "Kim_2025_enavogliflozin"
  # Oral doses are in mg and apparent volumes are in L, so central / vc is in
  # mg/L; model() multiplies by 1000 to report plasma concentrations in ng/mL
  # (= ug/L), consistent with the natural-log concentration range (-5 to +5) in
  # poster Figures 2 and 3.
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "enavogliflozin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "enavogliflozin", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "enavogliflozin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    AGE = list(
      description = "Subject age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power covariate on CL/F referenced to 46.89 years: CL/F = 7.11 * (AGE / 46.89)^(-0.0053) (poster Table 2 footnote **). Across the 11 studies, study-level mean ages ranged from 29.3 to 63.2 years (pooled weighted mean 46.97 years).",
      source_name = "AGE"
    ),
    FED = list(
      description = "Food status at dosing: 1 = fed, 0 = fasted",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = "Multiplicative covariate on zero-order absorption duration D1: D1 = 0.939 * (1 + 10.3 * FED) (poster Table 2 footnote *). Same 0/1 coding as the poster's FOOD variable (0 = fasted, 1 = fed). Informed by 8 participants in DW_DWP16001_001 who provided PK samples in both fasted and fed states (poster Table 1 footnote *).",
      source_name = "FOOD"
    ),
    SAMPLE_INTENSIVE = list(
      description = "Sampling design indicator: 1 = intensive full-PK study dataset, 0 = sparse trough-PK study dataset",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (sparse trough PK)",
      notes = "Selects between the two log-scale residual error SD estimates reported in poster Table 2: 0.272 for full PK data (7 studies, 6,507 samples) and 0.425 for trough PK data (4 T2DM studies, 711 samples).",
      source_name = "Data type (Full PK vs Sparse/trough PK)"
    )
  )

  covariatesDataExcluded <- list(
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a continuous candidate via stepwise forward selection (p < 0.05) and backward elimination (p < 0.01); not retained in the final model (abstract and poster Methods).",
      source_name = "height"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a continuous candidate via stepwise covariate modeling; not retained in the final model (abstract and poster Methods). Study-level mean weights ranged from 63.8 to 72.7 kg (poster Table 1).",
      source_name = "weight"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a continuous candidate via stepwise covariate modeling; not retained in the final model (abstract and poster Methods).",
      source_name = "body mass index"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (MDRD formula)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a continuous candidate ('eGFR', MDRD formula; study-level means 65.4 to 111.6 mL/min/1.73 m^2 in poster Table 1); not retained in the final model (abstract and poster Methods).",
      source_name = "eGFR"
    ),
    AST = list(
      description = "Aspartate transaminase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a continuous candidate via stepwise covariate modeling; not retained in the final model (abstract and poster Methods).",
      source_name = "aspartate transaminase"
    ),
    ALT = list(
      description = "Alanine transaminase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a continuous candidate via stepwise covariate modeling; not retained in the final model (abstract and poster Methods).",
      source_name = "alanine transaminase"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a continuous candidate via stepwise covariate modeling; not retained in the final model (abstract and poster Methods).",
      source_name = "albumin"
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a continuous candidate via stepwise covariate modeling; not retained in the final model (abstract and poster Methods).",
      source_name = "total bilirubin"
    ),
    TPRO = list(
      description = "Total serum protein",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as a continuous candidate via stepwise covariate modeling; not retained in the final model (abstract and poster Methods).",
      source_name = "total protein"
    ),
    SEXF = list(
      description = "Biological sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened as a categorical candidate via stepwise covariate modeling; not retained in the final model (abstract and poster Methods).",
      source_name = "sex"
    ),
    DIS_DIAB = list(
      description = "Type 2 diabetes mellitus status: 1 = T2DM patient, 0 = non-T2DM participant",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy / non-T2DM)",
      notes = "Screened as a categorical candidate (T2DM patient vs healthy participant; 223/446 participants had T2DM in poster Table 1); not retained in the final model (abstract and poster Methods).",
      source_name = "T2DM status"
    ),
    HEPIMP = list(
      description = "Hepatic impairment status (normal / Child-Pugh class A / Child-Pugh class B)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal hepatic function)",
      notes = "Screened as a categorical candidate (normal / Child-Pugh class A / Child-Pugh class B; study DW_DWP16001_110 enrolled 22 patients with hepatic impairment); not retained in the final model (abstract and poster Methods).",
      source_name = "hepatic function"
    ),
    RENALIMP = list(
      description = "Renal impairment status (normal / mild / moderate / severe)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal renal function)",
      notes = "Screened as a categorical candidate (normal / mild / moderate / severe; study DW_DWP16001_103 enrolled 22 patients with renal impairment); not retained in the final model (abstract and poster Methods).",
      source_name = "renal function"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 446L,
    n_studies = 11L,
    n_observations = 7218L,
    age_range = "Study means 29.3-63.2 years (pooled weighted mean 47.0 years; overall min-max not reported)",
    weight_range = "Study means 63.8-72.7 kg (pooled weighted mean 69.2 kg; overall min-max not reported)",
    egfr_range = "Study means 65.4-111.6 mL/min/1.73 m^2 (MDRD; pooled weighted mean 95.1 mL/min/1.73 m^2)",
    sex_female_pct = 23.5,
    race_ethnicity = c(Korean = 100),
    disease_state = "Korean healthy volunteers (5 studies, n = 203), patients with renal impairment (DW_DWP16001_103, n = 22, all T2DM), patients with hepatic impairment (DW_DWP16001_110, n = 22, 2 T2DM), and patients with T2DM (4 sparse-PK studies, n = 199); overall 223 T2DM and 223 non-T2DM participants.",
    dose_range = "Not reported in the PAGE 33 abstract or poster (oral enavogliflozin across 11 Phase 1-3 studies).",
    regions = "Republic of Korea",
    notes = "Poster Table 1 lists 7 full-PK studies used for the prior-base model (n = 247, 6,507 PK samples: DW_DWP16001_001, DW_DWP306001_101, DW_DWP16001_102, DW_DWP16001_103, DW_DWP16001_104, DW_DWP16001_105, DW_DWP16001_110) and 4 sparse trough-PK T2DM studies (n = 199, 711 PK samples: DW_DWP16001_201, DW_DWP16001_301, DW_DWP16001_302, DW_DWP16001_303). In DW_DWP16001_001, 8 of 80 participants provided PK samples in both fed and fasted states; all other participants were studied fasted. BLQ observations were excluded (M1 approach). Model fitted in NONMEM 7.4 on log-transformed plasma concentrations."
  )

  ini({
    # Structural PK parameters (Kim 2025 poster Table 2).
    # Parameters carried over from the full-PK prior-base model are marked FIX
    # in Table 2 and wrapped in fixed() below.
    ld1   <- fixed(log(0.939)); label("Duration of zero-order absorption D1 in fasted state (h)")  # Poster Table 2: D1 = 0.939 h FIX
    ltlag <- fixed(log(0.206)); label("Absorption lag time ALAG1 (h)")                             # Poster Table 2: ALAG1 = 0.206 h FIX
    lcl   <- log(7.11);         label("Apparent clearance CL/F at reference age 46.89 years (L/h)") # Poster Table 2: CL/F = 7.11 L/h (RSE 2%)
    lvc   <- log(46.4);         label("Apparent central volume of distribution V1/F (L)")          # Poster Table 2: V1/F = 46.4 L (RSE 23%)
    lq    <- fixed(log(1.3));   label("Apparent inter-compartmental clearance central-peripheral 1 Q2/F (L/h)") # Poster Table 2: Q2/F = 1.3 L/h FIX
    lvp   <- log(41.4);         label("Apparent peripheral 1 volume of distribution V2/F (L)")     # Poster Table 2: V2/F = 41.4 L (RSE 22%)
    lq2   <- fixed(log(7.35));  label("Apparent inter-compartmental clearance central-peripheral 2 Q3/F (L/h)") # Poster Table 2: Q3/F = 7.35 L/h FIX
    lvp2  <- fixed(log(44.4));  label("Apparent peripheral 2 volume of distribution V3/F (L)")     # Poster Table 2: V3/F = 44.4 L FIX

    # Covariate effects (Kim 2025 poster Table 2 and footnotes * and **).
    cov_fed_d1 <- fixed(10.3); label("Multiplicative food effect on zero-order absorption duration D1 (unitless)") # Poster Table 2: Food status on D1 = 10.3 FIX; D1 = 0.939 * (1 + 10.3 * FOOD)
    cov_age_cl <- -0.0053;     label("Power exponent of age normalized to 46.89 years on CL/F (unitless)")         # Poster Table 2: Age on CL/F = -0.0053 (RSE 4%); CL/F = 7.11 * (AGE / 46.89)^(-0.0053)

    # Inter-individual variability (Kim 2025 poster Table 2).
    # Table 2 reports exponential IIV as CV%; converted to log-normal variance
    # via omega^2 = log(1 + CV^2). Correlation between CL/F and V1/F is printed
    # as 67 (interpreted as 67%, r = 0.67); cov = 0.67 * sqrt(var_cl * var_vc).
    etalcl + etalvc ~ c(
      0.0759985,  # Poster Table 2 'CL/F' IIV = 28.1% (RSE 6%); log(1 + 0.281^2)
      0.0673334,  # Poster Table 2 'Correlation between CL/F and V1/F' = 67 (67%, r = 0.67); 0.67 * sqrt(0.0759985 * 0.1328941)
      0.1328941   # Poster Table 2 'V1/F' IIV = 37.7% (RSE 5%); log(1 + 0.377^2)
    )
    etaltlag ~ fixed(0.1682091)  # Poster Table 2 'ALAG1' IIV = 42.8% FIX; log(1 + 0.428^2)
    etalvp   ~ fixed(0.3351578)  # Poster Table 2 'V2/F' IIV = 63.1% FIX; log(1 + 0.631^2)
    etalvp2  ~ fixed(0.0992379)  # Poster Table 2 'V3/F' IIV = 32.3% FIX; log(1 + 0.323^2)

    # Residual error (Kim 2025 poster Table 2).
    # Additive error on natural-log-transformed plasma concentrations maps to
    # lnorm() residual SD on the linear concentration scale.
    expSd_Cc_intensive <- 0.272; label("Log-scale residual SD for full pharmacokinetic data (unitless)")   # Poster Table 2: Additive error for full PK data = 0.272 (RSE 9%)
    expSd_Cc_sparse    <- 0.425; label("Log-scale residual SD for trough pharmacokinetic data (unitless)") # Poster Table 2: Additive error for trough PK data = 0.425 (RSE 8%)
  })

  model({
    # 1. Individual PK parameters
    d1   <- exp(ld1) * (1 + cov_fed_d1 * FED)
    tlag <- exp(ltlag + etaltlag)
    cl   <- exp(lcl + etalcl) * (AGE / 46.89)^cov_age_cl
    vc   <- exp(lvc + etalvc)
    q    <- exp(lq)
    vp   <- exp(lvp + etalvp)
    q2   <- exp(lq2)
    vp2  <- exp(lvp2 + etalvp2)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 3. Three-compartment ODE system (poster Figure 1).
    # Oral dose enters the central compartment by zero-order input of duration
    # d1 after lag time tlag; dose records must carry cmt = "central" and
    # rate = -2 so rxode2 applies the modelled dur(central).
    d/dt(central)     <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(peripheral2) <-  k13 * central - k31 * peripheral2

    # 4. Zero-order absorption duration and lag time on central compartment
    dur(central)  <- d1
    alag(central) <- tlag

    # 5. Observation and log-normal residual error
    # central is in mg and vc is in L (mg/L); multiply by 1000 for ng/mL.
    Cc <- central / vc * 1000
    expSd <- expSd_Cc_intensive * SAMPLE_INTENSIVE + expSd_Cc_sparse * (1 - SAMPLE_INTENSIVE)
    Cc ~ lnorm(expSd)
  })
}
