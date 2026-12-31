Du_2026_ticagrelor_mbma <- function() {
  description <- paste(
    "MBMA. Model-based meta-analysis population PK and sequential indirect-response",
    "PK/PD model for oral ticagrelor, its active metabolite AR-C124910XX (TAM) and",
    "platelet reactivity (VerifyNow P2Y12 reaction units, PRU), collated from 39 published",
    "ticagrelor studies (172 group-level datasets, 2749 participants) (Du 2026). Ticagrelor",
    "absorption is a dosing compartment feeding three transit compartments that share one",
    "first-order transit rate KT (no separate ka or lag); the parent has two-compartment",
    "disposition. A fraction Fm (fixed typical 0.22) of the parent clearance flux forms TAM,",
    "which has its own two-compartment disposition; all amounts are molar (nmol). The combined",
    "parent + metabolite molar concentration drives a turnover (indirect-response) PRU model in",
    "which the exposure term increases the PRU loss rate: d/dt(PRU) = Kin - Kout*PRU*(1+Emax*CE/(EC50+CE)),",
    "with drug-free baseline Kin/Kout. Covariates: age > 65 years (CL, Fm), ACS/PCI disease status",
    "(CL, Vp, EC50), concomitant aspirin (CL) and non-fasting status (V, Q). The exponential random",
    "effects are between-study/group-level variability (not patient-specific IIV); the suitable",
    "simulation scope is study-arm-mean concentration and PRU, not individual-subject trajectories.",
    sep = " "
  )
  reference <- paste(
    "Du Y, et al. An Integrated NONMEM-Based Framework for Ticagrelor Exposure-PRU Modeling",
    "and Patient-Level Outcome Prediction Assessment. Pharmaceuticals (Basel). 2026;19(11):1780.",
    "doi:10.3390/ph19111780",
    sep = " "
  )
  vignette <- "Du_2026_ticagrelor"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")

  # Every drug state holds a molar amount (nmol); ticagrelor and TAM
  # concentrations are reported on a common molar scale, so dividing a state
  # by its volume (L) gives nmol/L directly. The oral dose must be supplied in
  # nmol (ticagrelor mg / 522.57 g/mol * 1e6).
  compartmentData <- list(
    depot = list(analyte = "ticagrelor", units = "nmol", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "ticagrelor", units = "nmol", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "ticagrelor", units = "nmol", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "ticagrelor", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ticagrelor", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ticagrelor", units = "nmol", specimen = "plasma", verified = TRUE),
    central_tam = list(analyte = "AR-C124910XX (TAM)", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1_tam = list(
      analyte = "AR-C124910XX (TAM)",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    pru = list(
      analyte = "platelet reactivity (VerifyNow P2Y12 reaction units, PRU)",
      units = "PRU",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AGE_GT65 = list(
      description = "1 = age group > 65 years, 0 = age group <= 65 years (paper column AGEE); acts on CL and the metabolite formation fraction Fm",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Paper covariate AGEE (age-group indicator). Age > 65 years is associated with 8.7% lower CL and 5.9% lower Fm.",
      source_name = "AGEE"
    ),
    DIS_ACS = list(
      description = "1 = patient disease status (predominantly acute coronary syndrome / percutaneous coronary intervention), 0 = healthy volunteer / reference status (paper column PTTYPE); acts on CL, Vp and EC50",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Paper covariate PTTYPE: 1 = patient (predominantly ACS/PCI), 0 = healthy",
        "volunteer / reference. ACS/PCI status is associated with 11.9% lower CL,",
        "19.0% higher Vp and 84.8% higher EC50 (reduced PD sensitivity).",
        sep = " "
      ),
      source_name = "PTTYPE"
    ),
    FED = list(
      description = "1 = non-fasting (fed) at dosing, 0 = fasting (paper column FAFE); acts on V and Q",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Paper covariate FAFE: 0 = fasting, 1 = non-fasting. In the UK Biobank",
        "implementation FAFE = 0 was assigned for a fasting duration >= 8 h and",
        "FAFE = 1 for < 8 h. Non-fasting is associated with 45.0% higher central",
        "volume V and 56.0% lower intercompartmental clearance Q; the paper treats",
        "these as empirical associations in pooled oral data, not an identified",
        "food effect on absorption.",
        sep = " "
      ),
      source_name = "FAFE"
    ),
    CONMED_ANTIPLATELET = list(
      description = "1 = concomitant aspirin, 0 = no concomitant aspirin (paper column ASP); acts on CL",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Paper covariate ASP. The class pooled into this indicator is aspirin only",
        "(co-administered aspirin of dual antiplatelet therapy), not the wider",
        "antiplatelet class. Concomitant aspirin is associated with 35.7% lower CL.",
        sep = " "
      ),
      source_name = "ASP"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2749L,
    n_studies = 39L,
    age_range = "adults (>= 18 years); dichotomised at 65 years in the model",
    weight_range = "not retained in the final model (body weight, BMI and sex were screened but not retained)",
    sex_female_pct = NA_real_,
    race_ethnicity = "East Asian and non-East Asian populations with diverse bleeding-risk profiles",
    disease_state = "Healthy volunteers and ACS/PCI patients (dichotomised by PTTYPE)",
    dose_range = "Oral ticagrelor, single- and multiple-dose regimens; maintenance regimens of 45, 60 and 90 mg twice daily simulated",
    regions = "Pooled international literature (2010-2023)",
    notes = paste(
      "Model-based meta-analysis of 39 published clinical studies (172 group-level",
      "datasets), implemented in NONMEM 7.4.4 (ADVAN13). Final parameters from Table 1",
      "and the sequential PRU PD control stream (Supplementary NONMEM Code S3). The",
      "exponential random effects represent between-study / group-level variability",
      "and are NOT patient-specific interindividual variability; patient-level typical",
      "prediction sets the random effects to zero. Residual error is log-additive",
      "(Y = Ypred * exp(eps)). Inhibition of platelet aggregation (IPA) records were",
      "converted to on-treatment PRU as (1 - IPA/100) * PRU_baseline before modelling.",
      sep = " "
    )
  )

  ini({
    # ---- Ticagrelor (parent) PK; Du 2026 Table 1 and NONMEM Code S3 ----
    # All structural PK parameters were fixed in the sequential PRU PD control
    # stream (S3 $THETA ... FIX); their point estimates come from the popPK fit.
    lvc <- fixed(log(139.632545305783)); label("Ticagrelor central volume V (L)") # Table 1: V = 139.6325 L; S3 THETA(1) FIX
    lcl <- fixed(log(23.2787613617016)); label("Ticagrelor clearance CL (L/h)") # Table 1: CL = 23.2788 L/h; S3 THETA(2) FIX
    lktr <- fixed(log(3.86017720205333)); label("First-order transit rate KT along the absorption chain (1/h)") # Table 1: KT = 3.8602 1/h; S3 THETA(3) FIX
    lvp <- fixed(log(83.9282030152644)); label("Ticagrelor peripheral volume Vp (L)") # Table 1: Vp = 83.9282 L; S3 THETA(4) FIX
    lq <- fixed(log(9.33327023402964)); label("Ticagrelor intercompartmental clearance Q (L/h)") # Table 1: Q = 9.3333 L/h; S3 THETA(5) FIX

    # ---- AR-C124910XX (TAM) PK; Du 2026 Table 1 and NONMEM Code S3 ----
    lvp_tam <- fixed(log(27.9742331549279)); label("Metabolite peripheral volume Vpm (L)") # Table 1: Vpm = 27.9742 L; S3 THETA(6) FIX
    lvc_tam <- fixed(log(2.74026436379946)); label("Metabolite central volume V2 (L)") # Table 1: V2 = 2.7403 L; S3 THETA(7) FIX
    lcl_tam <- fixed(log(10.8328273880109)); label("Metabolite clearance CLm (L/h)") # Table 1: CLm = 10.8328 L/h; S3 THETA(8) FIX
    lq_tam <- fixed(log(4.20891952312494)); label("Metabolite intercompartmental clearance Qm (L/h)") # Table 1: Qm = 4.2089 L/h; S3 THETA(9) FIX
    fm <- fixed(0.2200); label("Reference-group typical fraction of ticagrelor clearance forming TAM (fraction)") # Table 1: Fm = 0.2200 FIX (reference value from Amilon et al., AstraZeneca data on file); S3 THETA(10) FIX

    # ---- PRU indirect-response PD; Du 2026 Table 1 (estimated) ----
    lec50 <- log(214.92378601366); label("Combined molar concentration at half-maximal effect on the PRU loss rate (nmol/L)") # Table 1: EC50 = 214.9238 nmol/L; S3 THETA(11)
    lemax <- log(2.28545863507632); label("Maximum fractional increase in the PRU loss-rate constant Emax (unitless)") # Table 1: Emax = 2.2855; S3 THETA(12)
    lkout <- log(1.15657983686596); label("PRU loss-rate constant Kout (1/h)") # Table 1: Kout = 1.1566 1/h; S3 THETA(13)
    lkin <- log(313.172404630753); label("PRU production rate Kin; PRU/h (1/h)") # Table 1: Kin = 313.1724 PRU/h; S3 THETA(14)

    # ---- Covariate effects (exponential, multiplicative); Du 2026 Table 1 ----
    cov_fed_vc <- 0.371734361948489; label("Effect of non-fasting on V (unitless)") # Table 1: dVFAFE1 = 0.3717 (+45.0% V); S3 V = TVV*exp(0.371734...*FAFE)
    cov_dis_acs_vp <- 0.174270155403838; label("Effect of ACS/PCI status on Vp (unitless)") # Table 1: dVpPTTYPE1 = 0.1743 (+19.0% Vp); S3 VP = TVVP*exp(0.174270...*PTTYPE)
    cov_fed_q <- -0.820691014493816; label("Effect of non-fasting on Q (unitless)") # Table 1: dQFAFE1 = -0.8207 (-56.0% Q); S3 Q = TVQ*exp(-0.820691...*FAFE)
    cov_age_gt65_cl <- -0.0909629481915398; label("Effect of age > 65 years on CL (unitless)") # Table 1: dCLAGEE1 = -0.0910 (-8.7% CL); S3 CL exp(-0.090963...*AGEE)
    cov_dis_acs_cl <- -0.126277020610227; label("Effect of ACS/PCI status on CL (unitless)") # Table 1: dCLPTTYPE1 = -0.1263 (-11.9% CL); S3 CL exp(-0.126277...*PTTYPE)
    cov_conmed_antiplatelet_cl <- -0.441723399874526; label("Effect of concomitant aspirin on CL (unitless)") # Table 1: dCLASP1 = -0.4417 (-35.7% CL); S3 CL exp(-0.441723...*ASP)
    cov_age_gt65_fm <- -0.0609560995443859; label("Effect of age > 65 years on Fm (unitless)") # Table 1: dFmAGEE1 = -0.0610 (-5.9% Fm); S3 FM = TVFM*exp(-0.060956...*AGEE)
    cov_dis_acs_ec50 <- 0.613855786213655; label("Effect of ACS/PCI status on EC50 (unitless)") # Table 1: dEC50PTTYPE1 = 0.6139 (+84.8% EC50); S3 EC50 exp(DPTTYPE*PTTYPE)
    cov_age_gt65_ec50 <- fixed(0); label("Effect of age > 65 years on EC50 (unitless)") # Table 1: dEC50AGEE1 = 0 (fixed to zero); S3 THETA(16) FIX

    # ---- Between-study (group-level) random effects; Du 2026 NONMEM Code S3 ----
    # These are study/group-level random effects from the meta-analysis, NOT
    # patient-specific IIV; the patient-level typical prediction zeroes them.
    # Variances / covariances are the fixed $OMEGA blocks of control stream S3
    # (lower-triangular, row-major). All are on the log scale (NONMEM EXP(ETA)).
    # Parent-PK block: order V, KT, Vp, Q, CL (S3 $OMEGA BLOCK(5), eta 1-5).
    eta_study_lvc + eta_study_lktr + eta_study_lvp + eta_study_lq + eta_study_lcl ~
      c(
        0.12170399,
        -0.052952054, 0.046484237,
        0.19142369, -0.060150506, 0.33694995,
        -0.19148901, 0.064402902, -0.33091039, 0.8391475,
        0.037320286, -0.022245386, 0.044618772, 0.068261365, 0.043948363
      ) # S3 'OMEGA BLOCK(5)' FIX (eta 1-5: V, KT, Vp, Q, CL)
    # Metabolite-PK block: order Vpm, V2, CLm, Qm, Fm (S3 $OMEGA BLOCK(5), eta 6-10).
    eta_study_lvp_tam + eta_study_lvc_tam + eta_study_lcl_tam + eta_study_lq_tam + eta_study_fm ~
      c(
        0.39677079,
        0.1214902, 0.50774445,
        -0.050991739, 0.072031985, 0.13368494,
        0.01824315, 0.10557341, 0.092471938, 0.13093928,
        -0.0057564977, 0.13842021, 0.10301087, 0.13829571, 0.15055912
      ) # S3 'OMEGA BLOCK(5)' FIX (eta 6-10: Vpm, V2, CLm, Qm, Fm)
    # PD block: order EC50, Emax (S3 $OMEGA BLOCK(2), eta 11-12, estimated).
    eta_study_lec50 + eta_study_lemax ~ c(0.12775861, 0.093467057, 0.069151754) # S3 'OMEGA BLOCK(2)' (eta 11-12: EC50, Emax)
    # PD diagonal: Kout, Kin (S3 $OMEGA DIAGONAL(2), eta 13-14, estimated).
    eta_study_lkout ~ 7.569272e-06 # S3 'OMEGA DIAGONAL(2)' first element (Kout)
    eta_study_lkin ~ 7.9536446e-05 # S3 'OMEGA DIAGONAL(2)' second element (Kin)

    # ---- Residual error (log-additive, Y = Ypred * exp(eps)); Du 2026 Table 1 ----
    # Table 1 'Residual Error 1-3' are log-scale SDs (dimensionless); the control
    # streams note the Phoenix SD that was squared to the NONMEM $SIGMA variance.
    expSd <- 0.183692842492996; label("Log-scale residual SD for ticagrelor (unitless)") # Table 1: Residual Error 1 = 0.1837; S1/S2 SIGMA SD
    expSd_tam <- 0.152983497549208; label("Log-scale residual SD for AR-C124910XX (unitless)") # Table 1: Residual Error 2 = 0.1530; S2 SIGMA SD
    expSd_PRU <- 0.136287151495863; label("Log-scale residual SD for PRU (unitless)") # Table 1: Residual Error 3 = 0.13629; S3 SIGMA SD
  })

  model({
    # ---- Individual (study-level) parameters ----
    # Covariate effects are exponential and multiplicative; the study-level etas
    # are on the log scale (NONMEM EXP(ETA)).
    vc <- exp(lvc + cov_fed_vc * FED + eta_study_lvc)
    ktr <- exp(lktr + eta_study_lktr)
    vp <- exp(lvp + cov_dis_acs_vp * DIS_ACS + eta_study_lvp)
    q <- exp(lq + cov_fed_q * FED + eta_study_lq)
    cl <- exp(
      lcl + cov_age_gt65_cl * AGE_GT65 + cov_dis_acs_cl * DIS_ACS +
        cov_conmed_antiplatelet_cl * CONMED_ANTIPLATELET + eta_study_lcl
    )
    vp_tam <- exp(lvp_tam + eta_study_lvp_tam)
    vc_tam <- exp(lvc_tam + eta_study_lvc_tam)
    cl_tam <- exp(lcl_tam + eta_study_lcl_tam)
    q_tam <- exp(lq_tam + eta_study_lq_tam)
    # Reference typical Fm is fixed at 0.22; the age effect and study-level eta
    # enter multiplicatively on the log scale (S3 FM = TVFM*exp(cov)*exp(eta)).
    fmadj <- fm * exp(cov_age_gt65_fm * AGE_GT65 + eta_study_fm)

    ec50 <- exp(lec50 + cov_dis_acs_ec50 * DIS_ACS + cov_age_gt65_ec50 * AGE_GT65 + eta_study_lec50)
    emax <- exp(lemax + eta_study_lemax)
    kout <- exp(lkout + eta_study_lkout)
    kin <- exp(lkin + eta_study_lkin)

    # ---- Concentrations (molar, nmol/L) ----
    c1 <- central / vc
    cp <- peripheral1 / vp
    c2 <- central_tam / vc_tam
    cpm <- peripheral1_tam / vp_tam

    # Combined parent + metabolite molar concentration drives the PD effect.
    ce <- c1 + c2
    eff <- emax * ce / (ec50 + ce)

    # ---- ODEs (Du 2026 NONMEM Code S3 $DES) ----
    # Absorption: depot -> transit1 -> transit2 -> transit3 -> central, each
    # transfer at the shared rate ktr (no separate ka or lag).
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(central) <- ktr * transit3 - cl * c1 - q * (c1 - cp)
    d/dt(peripheral1) <- q * (c1 - cp)
    # Metabolite is formed from the fraction fmadj of the parent clearance flux.
    d/dt(central_tam) <- cl * fmadj * c1 - cl_tam * c2 - q_tam * (c2 - cpm)
    d/dt(peripheral1_tam) <- q_tam * (c2 - cpm)
    # Indirect-response PRU: exposure increases the loss rate; drug-free
    # baseline is Kin/Kout (S3 A_0(9) = KIN/KOUT).
    d/dt(pru) <- kin - kout * pru * (1 + eff)
    pru(0) <- kin / kout

    # ---- Observations ----
    Cc <- c1
    Cc_tam <- c2
    PRU <- pru

    Cc ~ lnorm(expSd)
    Cc_tam ~ lnorm(expSd_tam)
    PRU ~ lnorm(expSd_PRU)
  })
}
