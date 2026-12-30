Jiang_2016_clopidogrel <- function() {
  description <- paste(
    "Semi-physiological population PK/PD model for oral clopidogrel, its",
    "active thiol metabolite (clop-AM / H4), and maximal platelet aggregation",
    "(MPA) in healthy Amish Caucasian adults (Jiang 2016). Oral clopidogrel",
    "with absorbed fraction Fa enters a three-compartment absorption transit",
    "chain (depot -> transit1 -> transit2 -> transit3) at rate ktr into a",
    "well-stirred hepatic compartment (liver, volume VH = 1.5 L, plasma flow",
    "QH = 50 L/h). In the liver, clopidogrel undergoes competing linear CES1",
    "hydrolysis (CLint,CES1_CLOP) and saturable CYP-mediated bioactivation to",
    "clop-AM (Vmax,CYPs, Km,CYPs) governed by unbound fraction fu = 0.02;",
    "escaping parent enters the systemic compartment (central, V3 = 82.2 L).",
    "Formed clop-AM enters the hepatic metabolite pool (liver_h4), where it",
    "undergoes well-stirred CES1 clearance (CLint,CES1_AM, fu_h4 = 0.06) or",
    "enters the systemic pool (central_h4, V5 = 3 L). Unbound systemic",
    "clop-AM irreversibly inactivates the normalized platelet reactivity pool",
    "(effect, initial value 1, turnover kin = kout = 0.00724 1/h, second-order",
    "inactivation rate kirrev = 62.4 L/(umol*h)), yielding MPA = effect *",
    "MPA0. Retained covariates are CYP2C19 intermediate/poor metabolizer",
    "phenotypes and BMI on Vmax,CYPs, CES1 G143E (rs71647871) carrier status",
    "on CES1 intrinsic clearance, and age on baseline platelet reactivity",
    "MPA0. IIV is included on Fa, Vmax,CYPs, and MPA0; residual error SDs",
    "were not tabulated in the source and are fixed at zero."
  )
  reference <- paste(
    "Jiang XL, Samant S, Lewis JP, Horenstein RB, Shuldiner AR,",
    "Yerges-Armstrong LM, Peletier LA, Lesko LJ, Schmidt S.",
    "Development of a physiology-directed population pharmacokinetic and",
    "pharmacodynamic model for characterizing the impact of genetic and",
    "demographic factors on clopidogrel response in healthy adults.",
    "Eur J Pharm Sci. 2016;82:64-78. doi:10.1016/j.ejps.2015.10.024"
  )
  vignette <- "Jiang_2016_clopidogrel"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "clopidogrel",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "clopidogrel",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "clopidogrel",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "clopidogrel",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    liver = list(
      analyte = "clopidogrel",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    central = list(
      analyte = "clopidogrel",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    liver_h4 = list(
      analyte = "clopidogrel active metabolite (clop-AM, H4 thiol)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    central_h4 = list(
      analyte = "clopidogrel active metabolite (clop-AM, H4 thiol)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    effect = list(
      analyte = "normalized platelet reactivity",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CYP2C19_IM = list(
      description = "CYP2C19 intermediate-metabolizer phenotype indicator (1 = IM: *1/*2 or *2/*17; 0 = otherwise).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 together with CYP2C19_PM = 0 (extensive metabolizers: *1/*1, *1/*17, *17/*17).",
      notes = paste(
        "Time-fixed germline genotype-derived phenotype (Methods 2.2 and 2.5.4).",
        "Multiplies TVVmax-CYP by cov_cyp2c19_im_vmax = 0.738 (73.8% of EM,",
        "i.e. 26.2% reduction in clopidogrel bioactivation; Table 2, Eq. 23)."
      ),
      source_name = "CYP2C19-IM"
    ),
    CYP2C19_PM = list(
      description = "CYP2C19 poor-metabolizer phenotype indicator (1 = PM: *2/*2; 0 = otherwise).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 together with CYP2C19_IM = 0 (extensive metabolizers: *1/*1, *1/*17, *17/*17).",
      notes = paste(
        "Time-fixed germline genotype-derived phenotype (Methods 2.2 and 2.5.4).",
        "Multiplies TVVmax-CYP by cov_cyp2c19_pm_vmax = 0.605 (60.5% of EM,",
        "i.e. 39.5% reduction in clopidogrel bioactivation; Table 2, Eq. 23)."
      ),
      source_name = "CYP2C19-PM"
    ),
    SNP_CES1_RS71647871 = list(
      description = "CES1 G143E (rs71647871) loss-of-function variant carrier indicator (1 = TC carrier; 0 = CC wild-type).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CES1 CC wild-type homozygote).",
      notes = paste(
        "Time-fixed germline SNP rs71647871 (Methods 2.2 and 2.5.4; Table 1:",
        "n = 1 TC in PGXB2B, n = 7 TC in PAPI estimation, n = 0 TC in PAPI",
        "qualification). Multiplies CES1 intrinsic clearance (both clopidogrel",
        "and clop-AM hydrolysis) by cov_snp_ces1_rs71647871_clint = 0.829",
        "(82.9% of wild-type CES1 activity; Table 2, Eq. 23, Discussion)."
      ),
      source_name = "CES1-TC"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Normalized to BMIp = 25 kg/m^2 in a power function on Vmax,CYPs",
        "(Methods 2.5.4 Eq. 22): (BMI / 25)^cov_bmi_vmax with cov_bmi_vmax = -0.668.",
        "Table 2 prints the magnitude 0.668 without a minus sign, whereas the",
        "Abstract, Results, and Discussion explicitly state that higher BMI",
        "decreases clopidogrel bioactivation and increases on-treatment MPA."
      ),
      source_name = "BMI"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Normalized to agep = 65 years in a power function on baseline platelet",
        "reactivity MPA0 (Methods 2.5.4 Eq. 22; Table 2): (AGE / 65)^cov_age_rbase",
        "with cov_age_rbase = 0.117."
      ),
      source_name = "AGE"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tabulated in Table 1 (PGXB2B 79.8 +/- 12.9 kg; PAPI estimation 75.3 +/- 12.7 kg; PAPI qualification 74.9 +/- 13.8 kg) and screened during covariate building; BMI was retained instead."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Tabulated in Table 1 (PGXB2B 169 +/- 8 cm; PAPI estimation 167 +/- 8 cm; PAPI qualification 167 +/- 9 cm) and screened during covariate building; not retained."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Tabulated in Table 1 (male counts: 11/18 PGXB2B, 237/480 PAPI estimation, 64/125 PAPI qualification) and tested during covariate development; explicitly reported as uninfluential (Discussion)."
    ),
    CYP2C19_UM = list(
      description = "CYP2C19 ultrarapid-metabolizer / *17 gain-of-function phenotype indicator",
      units = "(binary)",
      type = "binary",
      notes = "CYP2C19 *1/*17 and *17/*17 genotypes were tested during covariate development and found uninfluential (< 5% increase in bioactivation; Discussion), so they remain pooled in the EM reference stratum."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 605L,
    n_studies = 2L,
    age_range = "mean 43 +/- 10 y (PGXB2B, n = 18), 44 +/- 13 y (PAPI estimation, n = 480), 44 +/- 14 y (PAPI qualification, n = 125) (Table 1)",
    weight_range = "mean 79.8 +/- 12.9 kg (PGXB2B), 75.3 +/- 12.7 kg (PAPI estimation), 74.9 +/- 13.8 kg (PAPI qualification) (Table 1)",
    height_range = "mean 169 +/- 8 cm (PGXB2B), 167 +/- 8 cm (PAPI estimation), 167 +/- 9 cm (PAPI qualification) (Table 1)",
    bmi_range = "mean 28.1 +/- 4.7 kg/m^2 (PGXB2B), 27.1 +/- 4.6 kg/m^2 (PAPI estimation), 26.8 +/- 4.9 kg/m^2 (PAPI qualification) (Table 1)",
    sex_female_pct = 50.2,
    race_ethnicity = c(White = 100),
    disease_state = "Healthy Amish Caucasian adults; all medications, vitamins, and supplements discontinued 1 week prior to study",
    dose_range = "PAPI: 300 mg oral loading dose + 75 mg QD x 6 days; PGXB2B: 75, 150, and 300 mg QD x 8 days in a 3-way crossover with 1-week washout",
    regions = "USA (Old Order Amish, Maryland / Pennsylvania)",
    genotype_distribution = paste(
      "PGXB2B (n = 18): CYP2C19 *1/*1 (4), *1/*2 (5), *2/*2 (6), *1/*17 (2),",
      "*2/*17 (1, excluded from structural step), *17/*17 (0); CES1 CC (17), TC (1);",
      "PON1 AA (8), AG (8), GG (2).",
      "PAPI estimation (n = 480): CYP2C19 *1/*1 (145), *1/*2 (103), *2/*2 (7),",
      "*1/*17 (147), *2/*17 (54), *17/*17 (24); CES1 CC (473), TC (7);",
      "PON1 AA (223), AG (201), GG (56).",
      "PAPI qualification (n = 125): CYP2C19 *1/*1 (45), *1/*2 (24), *2/*2 (7),",
      "*1/*17 (31), *2/*17 (5), *17/*17 (13); CES1 CC (125), TC (0);",
      "PON1 AA (61), AG (52), GG (12) (Table 1)."
    ),
    notes = paste(
      "PGXB2B (NCT01341600, n = 18) recruited healthy Amish volunteers who had",
      "previously participated in the Amish PAPI study (NCT0079936, expanded",
      "cohort n = 605). Structural model developed on n = 17 PGXB2B subjects",
      "(rich PK at 0.25, 0.5, 1, 2, 4 h on day 1; MPA at baseline and 4 h on",
      "days 1 and 8); full variance/covariate model fitted to pooled PGXB2B +",
      "PAPI estimation subset (n = 480, PK + MPA at 1 h post last dose on day 7",
      "and baseline MPA); qualified on PAPI subset without PK (n = 125).",
      "PON1 Q192R (rs662) was also genotyped and screened but found uninfluential",
      "(Discussion). Baseline demographics in Table 1."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # PHYSIOLOGICAL AND BIOAVAILABILITY CONSTANTS (FIXED FROM LITERATURE)
    # ------------------------------------------------------------------
    lq_liver <- fixed(log(50))
    label("Hepatic plasma flow QH; literature value (L/h)")                    # Jiang 2016 Table 2: QH = 50 L/h, SE 0 (fixed), citing Harrison & Gibaldi 1977

    lv_liver <- fixed(log(1.5))
    label("Hepatic compartment volume VH; literature value (L)")               # Jiang 2016 Table 2: VH = 1.5 L, SE 0 (fixed), citing Harrison & Gibaldi 1977

    lfdepot <- fixed(log(0.50))
    label("Fraction of oral clopidogrel dose absorbed Fa; literature value (fraction)")  # Jiang 2016 Table 2: Fa = 50% (0.50), SE 0 (fixed), citing Sanofi-Aventis 2011

    fu <- fixed(0.02)
    label("Unbound fraction of clopidogrel in plasma and liver fu,p_CLOP; literature value (fraction)")  # Jiang 2016 Table 2: fu,p_CLOP = 2% (0.02), SE 0 (fixed), citing Sanofi-Aventis 2011

    fu_h4 <- fixed(0.06)
    label("Unbound fraction of clop-AM in plasma and liver fu,p_AM; literature value (fraction)")  # Jiang 2016 Table 2: fu,p_AM = 6% (0.06), SE 0 (fixed), citing Sanofi-Aventis 2011

    # ------------------------------------------------------------------
    # STRUCTURAL PK PARAMETERS (CLOPIDOGREL AND CLOP-AM)
    # ------------------------------------------------------------------
    lktr <- log(11.0)
    label("First-order absorption transit rate constant tau (1/h)")            # Jiang 2016 Table 2: tau = 11.0 1/h (SE 6.6%)

    lvc <- log(82.2)
    label("Systemic volume of distribution of clopidogrel V3 (L)")             # Jiang 2016 Table 2: V3 = 82.2 L (SE 17.3%)

    lvmax <- log(680)
    label("Typical CYP-mediated clopidogrel bioactivation Vmax for EM, BMI 25 kg/m^2 (umol/h)")  # Jiang 2016 Table 2: TVVmax-CYP = 680 umol/h (SE 13.3%)

    lkm <- log(0.154)
    label("Michaelis-Menten constant for CYP-mediated clopidogrel bioactivation Km-CYP (uM)")  # Jiang 2016 Table 2: Km-CYP = 0.154 uM (SE 34%; estimated in PGXB2B structural step, held constant in pooled full step)

    lclint <- log(932000)
    label("Typical hepatic CES1 intrinsic clearance of clopidogrel CLint,CES1_CLOP (L/h)")  # Jiang 2016 Table 2: TV CLint,CES1_CLOP = 932,000 L/h (SE 6.9%)

    lclint_h4 <- log(93.1)
    label("Hepatic CES1 intrinsic clearance of clop-AM CLint,CES1_AM (L/h)")   # Jiang 2016 Table 2: CLint,CES1_AM = 93.1 L/h (SE 12.1%)

    lvc_h4 <- fixed(log(3))
    label("Systemic volume of distribution of clop-AM V5; literature value (L)")  # Jiang 2016 Table 2: V5 = 3 L, SE 0 (fixed), citing Frank & Gray 1953

    # ------------------------------------------------------------------
    # STRUCTURAL PD PARAMETERS (IRREVERSIBLE PLATELET INACTIVATION)
    # ------------------------------------------------------------------
    lrbase <- log(75.8)
    label("Typical baseline maximal platelet aggregation MPA0 at age 65 years (%)")  # Jiang 2016 Table 2: TVMPA0 = 75.8% (SE 2%)

    lkout <- log(0.00724)
    label("First-order natural platelet turnover rate constant kout; equals kin for A6(0) = 1 (1/h)")  # Jiang 2016 Table 2: kin = kout = 0.00724 1/h (SE 7.8% for both; identical at baseline steady state A6(0) = 1)

    lkirrev <- log(62.4)
    label("Second-order clop-AM irreversible platelet inactivation rate constant kirre (L/umol/h)")  # Jiang 2016 Table 2: kirre = 62.4 1/uM/h = 62.4 L/(umol*h) (SE 4.5%)

    # ------------------------------------------------------------------
    # COVARIATE EFFECTS
    # ------------------------------------------------------------------
    cov_cyp2c19_pm_vmax <- 0.605
    label("Multiplicative factor of CYP2C19 PM phenotype on Vmax,CYPs (fraction)")  # Jiang 2016 Table 2: theta_CYP2C19-PM on TVVmax-CYP = 60.5% = 0.605 (SE 38.2%), Eq. 23

    cov_cyp2c19_im_vmax <- 0.738
    label("Multiplicative factor of CYP2C19 IM phenotype on Vmax,CYPs (fraction)")  # Jiang 2016 Table 2: theta_CYP2C19-IM on TVVmax-CYP = 73.8% = 0.738 (SE 13.7%), Eq. 23

    cov_snp_ces1_rs71647871_clint <- 0.829
    label("Multiplicative factor of CES1 G143E (TC) on CES1 intrinsic clearance (fraction)")  # Jiang 2016 Table 2: theta_CES1-TC on TVCLint,CES1 = 82.9% = 0.829 (SE 55.9%), Eq. 23

    cov_bmi_vmax <- -0.668
    label("Power exponent of BMI normalized to 25 kg/m^2 on Vmax,CYPs (unitless)")  # Jiang 2016 Table 2: theta_BMI on TVVmax-CYP = 0.668 (SE 28%); negative sign applied per Eq. 22 + Abstract/Results/Discussion stating bioactivation decreases with BMI

    cov_age_rbase <- 0.117
    label("Power exponent of age normalized to 65 years on baseline MPA0 (unitless)")  # Jiang 2016 Table 2: theta_AGE on TVMPA0 = 0.117 (SE 34.5%), Eq. 22

    # ------------------------------------------------------------------
    # INTER-INDIVIDUAL VARIABILITY
    # ------------------------------------------------------------------
    # Table 2 reports IIV as %CV for exponential random effects (Eq. 19);
    # converted to variance via omega^2 = log(1 + CV^2).
    etalfdepot ~ 0.431927  # Jiang 2016 Table 2: omega_TVFa = 73.5% (SE 8.3%) -> log(1 + 0.735^2) = 0.431927
    etalvmax   ~ 0.034733  # Jiang 2016 Table 2: omega_TVVmax-CYP = 18.8% (SE 14.4%) -> log(1 + 0.188^2) = 0.034733
    etalrbase  ~ 0.008985  # Jiang 2016 Table 2: omega_TVMPA0 = 9.5% (SE 7.7%) -> log(1 + 0.095^2) = 0.008985

    # ------------------------------------------------------------------
    # RESIDUAL ERROR (STRUCTURE FROM EQS. 20-21; ESTIMATES NOT TABULATED)
    # ------------------------------------------------------------------
    # Methods 2.5.3 specifies combined proportional + additive error for
    # clopidogrel and clop-AM (Eq. 20) and additive error for MPA (Eq. 21),
    # but Table 2 omits residual error estimates; held at 0 rather than invented.
    propSd    <- fixed(0); label("Clopidogrel proportional residual SD; not published (fraction)")  # Jiang 2016 Eq. 20; numeric estimate not reported in Table 2
    addSd     <- fixed(0); label("Clopidogrel additive residual SD; not published (ng/mL)")        # Jiang 2016 Eq. 20; numeric estimate not reported in Table 2
    propSd_h4 <- fixed(0); label("Clop-AM proportional residual SD; not published (fraction)")     # Jiang 2016 Eq. 20; numeric estimate not reported in Table 2
    addSd_h4  <- fixed(0); label("Clop-AM additive residual SD; not published (ng/mL)")            # Jiang 2016 Eq. 20; numeric estimate not reported in Table 2
    addSd_MPA <- fixed(0); label("MPA additive residual SD; not published (%)")                    # Jiang 2016 Eq. 21; numeric estimate not reported in Table 2
  })

  model({
    # ------------------------------------------------------------------
    # 1. Molecular weights for mg dosing <-> internal molar ODE states
    # ------------------------------------------------------------------
    # Table 2 reports Vmax (umol/h), Km (uM), and kirre (1/uM/h) on a molar
    # basis, so all PK ODE states carry amounts in umol (1:1 molar
    # stoichiometry between clopidogrel and clop-AM). Oral mg doses are
    # converted to umol at f(depot), and systemic uM concentrations are
    # converted back to ng/mL (1 uM * MW [g/mol] = MW ng/mL) for output.
    mw_clop <- 321.82  # Clopidogrel free-base molecular weight (g/mol); standard value (cf. Jung 2024 doi:10.1002/psp4.13053)
    mw_h4   <- 355.83  # Clop-AM (H4 active thiol) molecular weight (g/mol); standard value (cf. Jung 2024 doi:10.1002/psp4.13053)

    # ------------------------------------------------------------------
    # 2. Individual PK and PD parameters (Eqs. 19, 22, 23)
    # ------------------------------------------------------------------
    q_liver       <- exp(lq_liver)
    v_liver       <- exp(lv_liver)
    fdepot   <- exp(lfdepot + etalfdepot)
    ktr      <- exp(lktr)
    vc       <- exp(lvc)
    km       <- exp(lkm)
    vc_h4    <- exp(lvc_h4)

    ces1_cov <- cov_snp_ces1_rs71647871_clint ^ SNP_CES1_RS71647871
    clint    <- exp(lclint) * ces1_cov
    clint_h4 <- exp(lclint_h4) * ces1_cov

    vmax     <- exp(lvmax + etalvmax) *
      (cov_cyp2c19_pm_vmax ^ CYP2C19_PM) *
      (cov_cyp2c19_im_vmax ^ CYP2C19_IM) *
      ((BMI / 25) ^ cov_bmi_vmax)

    rbase    <- exp(lrbase + etalrbase) * ((AGE / 65) ^ cov_age_rbase)
    kout     <- exp(lkout)
    kin      <- kout
    kirrev   <- exp(lkirrev)

    # ------------------------------------------------------------------
    # 3. Well-stirred hepatic clearance and extraction ratios (Eqs. 5-9, 12-14)
    # ------------------------------------------------------------------
    c_clop_h   <- max(liver, 0) / v_liver
    clint_cyp  <- vmax / (km + fu * c_clop_h)
    denom_clop <- q_liver + fu * clint + fu * clint_cyp
    eh_ces1    <- fu * clint / denom_clop
    eh_cyp     <- fu * clint_cyp / denom_clop
    fh_clop    <- 1 - (eh_ces1 + eh_cyp)

    eh_h4      <- fu_h4 * clint_h4 / (q_liver + fu_h4 * clint_h4)
    fh_h4      <- 1 - eh_h4

    # ------------------------------------------------------------------
    # 4. ODE system (Eqs. 1-4, 10-11, 15-17)
    # ------------------------------------------------------------------
    d/dt(depot)      <- -ktr * depot
    d/dt(transit1)   <-  ktr * depot    - ktr * transit1
    d/dt(transit2)   <-  ktr * transit1 - ktr * transit2
    d/dt(transit3)   <-  ktr * transit2 - ktr * transit3

    d/dt(liver)      <-  ktr * transit3 - (liver / v_liver) * q_liver + (central / vc) * q_liver
    d/dt(central)    <-  fh_clop * (liver / v_liver) * q_liver - (central / vc) * q_liver

    d/dt(liver_h4)   <-  eh_cyp * (liver / v_liver) * q_liver - (liver_h4 / v_liver) * q_liver + (central_h4 / vc_h4) * q_liver
    d/dt(central_h4) <-  fh_h4 * (liver_h4 / v_liver) * q_liver - (central_h4 / vc_h4) * q_liver

    c_h4_uM          <- max(central_h4, 0) / vc_h4
    d/dt(effect)     <-  kin - kout * effect - kirrev * effect * fu_h4 * c_h4_uM
    effect(0)        <-  1

    # ------------------------------------------------------------------
    # 5. Bioavailability and mg -> umol dose scaling
    # ------------------------------------------------------------------
    f(depot) <- fdepot * 1000 / mw_clop

    # ------------------------------------------------------------------
    # 6. Observations and residual error (Eqs. 18, 20, 21)
    # ------------------------------------------------------------------
    Cc    <- (central / vc) * mw_clop
    Cc_h4 <- (central_h4 / vc_h4) * mw_h4
    MPA   <- effect * rbase

    Cc    ~ prop(propSd) + add(addSd)
    Cc_h4 ~ prop(propSd_h4) + add(addSd_h4)
    MPA   ~ add(addSd_MPA)
  })
}
