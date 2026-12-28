Kane_2021_fosfomycin <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order oral absorption",
    "and an additional cerebrospinal-fluid (CSF) compartment for intravenous",
    "and oral fosfomycin in neonates with suspected clinical sepsis (Kane",
    "2021, NeoFosfo trial, Kenya). All disposition terms are allometrically",
    "scaled to 70 kg (fixed exponents 0.75 on CL, Q and the CSF exchange",
    "clearance, 1 on the volumes). Clearance carries a fixed Rhodin",
    "postmenstrual-age sigmoid (TM50 47.7 weeks, Hill 3.4) and an exponential",
    "postnatal-age maturation from 45% of its mature value at birth. Oral",
    "bioavailability (48%) is logit-normal. The CSF:plasma ratio (32%) is",
    "logit-scale and rises with CSF protein. IIV on CL, Vc and F; separate",
    "proportional residual errors for plasma after IV and after oral dosing",
    "and an additive error for CSF."
  )
  reference <- paste(
    "Kane Z, Gastine S, Obiero C, Williams P, Murunga S, Thitiri J, Ellis S,",
    "Correia E, Nyaoke B, Kipper K, van den Anker J, Sharland M, Berkley JA,",
    "Standing JF. IV and oral fosfomycin pharmacokinetics in neonates with",
    "suspected clinical sepsis. J Antimicrob Chemother. 2021;76(7):1855-1864.",
    "doi:10.1093/jac/dkab083. Parameter values are the final estimates printed",
    "in the NeoFosfo NONMEM control stream (Supplementary data), which agree",
    "with Table 2 to the reported precision. Postmenstrual-age maturation per",
    "Rhodin MM, et al. Pediatr Nephrol. 2009;24(1):67-76",
    "(doi:10.1007/s00467-008-0997-5)."
  )
  vignette <- "Kane_2021_fosfomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "fosfomycin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "fosfomycin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fosfomycin", units = "mg", specimen = "plasma", verified = TRUE),
    csf = list(analyte = "fosfomycin", units = "mg", specimen = "CSF", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Current body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL, Q and the CSF exchange clearance as (WT / 70)^0.75 and",
        "Vc, Vp and the CSF volume as (WT / 70)^1, exponents fixed (Methods",
        "Eqs 1-2; control stream WTCL = (WT / 70000)**0.75, WTV = WT / 70000).",
        "The NONMEM dataset carried weight in grams; the canonical column is",
        "kilograms. Observed median 2805 g (range 1560-5670 g, Table 1)."
      ),
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age plus postnatal age).",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the fixed Rhodin sigmoid PMA^3.4 / (47.7^3.4 + PMA^3.4) on CL",
        "(Methods Eq. 3; control stream MAT). Supplied in WEEKS, as in the",
        "paper and the Rhodin constants; the register default for PAGE is",
        "months, so read these units before supplying the column. Observed",
        "median 40.1 weeks (range 34.5-46.2, Table 1)."
      ),
      source_name = "PMA"
    ),
    PNA = list(
      description = "Postnatal (chronological) age since birth.",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the postnatal-age maturation of CL,",
        "M + (1 - M) * (1 - exp(-PNA_days * N)) (Methods Eq. 4). The paper",
        "states PNA in DAYS with the first day of life set to day 0, and the",
        "control stream reads it from the column PNASGC; model() recovers",
        "days as PNA * 30.4375. Time-varying: the authors' Figure 3 plots",
        "the function at every sampling time, so supply PNA at each record.",
        "Observed median 1 day (range 0-23, Table 1)."
      ),
      source_name = "PNASGC"
    ),
    CSF_TPRO = list(
      description = "Cerebrospinal-fluid total protein concentration.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Multiplies the logit of the CSF:plasma ratio by",
        "(1 + cov_csftpro_logitppc * (CSF_TPRO - 0.94)), centred on the cohort",
        "median 0.94 g/L (Methods Eqs 7-9; control stream PROTEIN). Higher",
        "CSF protein raises CSF penetration. Measured in 12 of the 15",
        "neonates with a CSF sample (Results); the paper does not say how the",
        "missing values were handled. Set CSF_TPRO = 0.94 for a typical",
        "neonate. Observed median 0.94 g/L (range 0.02-2.51, Table 1)."
      ),
      source_name = "PROTEIN"
    ),
    ROUTE_ORAL = list(
      description = "Route of the dose preceding a plasma observation (1 = oral, 0 = intravenous).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intravenous)",
      notes = paste(
        "Per-observation-record indicator read by the error model only: it",
        "selects the proportional residual SD of a plasma observation, 7.69%",
        "after IV dosing and 18.6% after oral dosing (Table 2; control stream",
        "IF(ROUTE==1) EPS(1), IF(ROUTE==2) EPS(2), so ROUTE_ORAL = ROUTE - 1).",
        "Every neonate received IV doses for 48 h and then oral doses, so the",
        "column changes within subject at the switch. CSF observations use",
        "the additive CSF error regardless of route. The structural route is",
        "carried by the dose record's compartment (central for IV, depot for",
        "oral)."
      ),
      source_name = "ROUTE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 60,
    n_studies = 1,
    n_observations = 253,
    age_range = "postnatal age 0-23 days (median 1 day)",
    age_median = "1 day",
    weight_range = "1.56-5.67 kg",
    weight_median = "2.805 kg",
    gestational_age_range = "34.4-44.0 weeks (median 40.0 weeks)",
    pma_range = "34.5-46.2 weeks (median 40.1 weeks)",
    sex_female_pct = NULL,
    race_ethnicity = NULL,
    disease_state = paste(
      "neonates aged 0-28 days, weighing > 1500 g and born at > 34 weeks",
      "gestation, with at least one sign of clinical sepsis and eligible for",
      "IV antibiotics; fosfomycin added to standard of care (ampicillin plus",
      "gentamicin)"
    ),
    dose_range = paste(
      "fosfomycin 100 mg/kg q12h: at least four IV doses (slow push, Fomicyt",
      "40 mg/mL) over 48 h, then oral suspension (Fosfocina 250 mg/5 mL,",
      "calcium salt) 100 mg/kg q12h"
    ),
    regions = "Kenya (Kilifi County Hospital)",
    csf_protein = "CSF protein median 0.94 g/L (range 0.02-2.51)",
    notes = paste(
      "NeoFosfo randomized trial (NCT03453177), March 2018 to March 2019.",
      "61 neonates received fosfomycin and 60 contributed PK samples; two",
      "died during the IV phase, leaving complete IV and oral data in 58.",
      "238 plasma samples (one early and one late randomized sample after",
      "the first IV and first oral dose, plus an optional day-7 sample) and",
      "15 opportunistic CSF samples from 15 neonates (5 during IV and 10",
      "during oral treatment). No sample was below the limit of",
      "quantification (plasma 5 mg/L, CSF 1 mg/L; LC-MS/MS). Sex",
      "distribution not reported. Estimation in NONMEM 7.4 (FOCEI)."
    )
  )

  ini({
    # Structural disposition parameters, centred on a fully mature 70 kg
    # individual (Table 2 caption). Values are the control-stream finals.
    lcl <- log(8.94306)
    label("Clearance at 70 kg, fully mature (L/h)")
    # Supplementary control stream $THETA 8.94306 (1. TVCL); Table 2 'CL (L/h/70 kg)' = 8.94

    lvc <- log(19.1087)
    label("Central volume V2 at 70 kg (L)")
    # Supplementary control stream $THETA 19.1087 (2. TVV2); Table 2 'V2 (L/70 kg)' = 19.1

    lq <- log(8.00673)
    label("Intercompartmental clearance Q1 (central-peripheral) at 70 kg (L/h)")
    # Supplementary control stream $THETA 8.00673 (3. TVQ1); Table 2 'Q1 (L/h/70 kg)' = 8.01

    lvp <- log(7.53073)
    label("Peripheral volume V3 at 70 kg (L)")
    # Supplementary control stream $THETA 7.53073 (4. TVV3); Table 2 'V3 (L/70 kg)' = 7.53

    lka <- log(0.0987403)
    label("First-order oral absorption rate constant (1/h)")
    # Supplementary control stream $THETA 0.0987403 (5. TVKA); Table 2 'Ka (/h)' = 0.0987

    logitfdepot <- log(0.478167 / (1 - 0.478167))
    label("Oral bioavailability F, held on the logit scale (fraction)")
    # Supplementary control stream $THETA 0.478167 (6. TVF1), BIO1 = DLOG(TVF1/(1-TVF1)); Table 2 'F' = 0.478

    # CSF compartment
    lq_csf <- fixed(log(0.017))
    label("Intercompartmental clearance Q2 between central and CSF at 70 kg (L/h)")
    # Supplementary control stream $THETA 0.017 FIX (9.); Table 2 'Q2 (L/h/70 kg)' = 0.017 (fixed), from the adult Kuhnen 1987 fits

    lv_csf <- fixed(log(0.15))
    label("CSF compartment volume V4 at 70 kg (L)")
    # Supplementary control stream V4 = 0.15 * WTV (hardcoded); Table 2 'V4 (L/70 kg)' = 0.15 (fixed)

    logitkp_csf <- log(0.320868 / (1 - 0.320868))
    label("Steady-state CSF:plasma concentration ratio UPTK at CSF protein 0.94 g/L, held on the logit scale (fraction)")
    # Supplementary control stream $THETA 0.320868 (10. TVUP), UPTK1 = DLOG(TVUP/(1-TVUP)); Table 2 'theta UPTK' = 0.321

    cov_csftpro_logitkp_csf <- -0.952217
    label("Fractional change in logit(UPTK) per g/L of CSF protein above 0.94 g/L (L/g)")
    # Supplementary control stream $THETA -0.952217 (11. protein covariate); Table 2 'theta PR' = -0.952

    # Allometric exponents, fixed a priori
    cov_wt_cl_q <- fixed(0.75)
    label("Allometric exponent of body weight on CL, Q1 and Q2 (unitless)")
    # Methods Eq. 1; control stream WTCL = (WT / 70000)**0.75 applied to CL, Q1 and Q2

    cov_wt_vc_vp <- fixed(1)
    label("Allometric exponent of body weight on V2, V3 and V4 (unitless)")
    # Methods Eq. 2; control stream WTV = WT / 70000 applied to V2, V3 and V4

    # Postmenstrual-age renal maturation (Rhodin 2009), fixed
    tmat50 <- fixed(47.7)
    label("Postmenstrual age at 50% of mature renal function (week)")
    # Methods Eq. 3; control stream MAT = PMA**3.4 / (47.7**3.4 + PMA**3.4)

    hill_mat <- fixed(3.4)
    label("Hill coefficient of the postmenstrual-age maturation (unitless)")
    # Methods Eq. 3; control stream MAT exponent 3.4

    # Postnatal-age maturation, Methods Eq. 4: M + (1 - M) * (1 - exp(-PNA * N)),
    # rewritten exactly as 1 + cl_pna_famp * exp(-cl_pna_kdes * PNA_days)
    # with cl_pna_famp = M - 1 and cl_pna_kdes = N.
    cl_pna_famp <- 0.449443 - 1
    label("Fractional deficit of CL at birth relative to the postnatally matured value, M - 1 (unitless)")
    # Supplementary control stream $THETA 0.449443 (7. M); Table 2 'theta M' = 0.449

    lcl_pna_kdes <- log(0.116786)
    label("Postnatal maturation rate constant of CL, N, per day of postnatal age (1/day)")
    # Supplementary control stream $THETA 0.116786 (8. N); Table 2 'theta N (/day)' = 0.117

    # IIV (control stream $OMEGA, diagonal). Table 2 prints sqrt(omega^2) as
    # the CV for CL and Vc, and the omega^2 itself for logit F.
    etalcl ~ 0.0599312 # $OMEGA 0.0599312; Table 2 IIV CL 24.5% = sqrt(0.0599)
    etalvc ~ 0.0202154 # $OMEGA 0.0202154; Table 2 IIV V2 14.2% = sqrt(0.0202)
    etalogitfdepot ~ 0.269266 # $OMEGA 0.269266; Table 2 IIV F 0.269 (OMEGA on the logit scale)

    # Residual error (control stream $SIGMA are variances)
    propSd_iv <- sqrt(0.00592027)
    label("Proportional residual SD, plasma after IV dosing (fraction)")
    # $SIGMA 0.00592027 (IV plasma); Table 2 'IV plasma proportional error (%)' = 7.69

    propSd_oral <- sqrt(0.0344364)
    label("Proportional residual SD, plasma after oral dosing (fraction)")
    # $SIGMA 0.0344364 (PO plasma); Table 2 'Oral plasma proportional error (%)' = 18.6

    addSd_Ccsf <- sqrt(117.851)
    label("Additive residual SD, CSF concentration (mg/L)")
    # $SIGMA 117.851 (CSF); Table 2 'CSF additive error (mg/L)' = 10.9
  })

  model({
    # 1. Covariate functions
    pna_days <- PNA * 30.4375
    f_pma <- PAGE^hill_mat / (tmat50^hill_mat + PAGE^hill_mat)
    cl_pna_kdes <- exp(lcl_pna_kdes)
    f_pna <- 1 + cl_pna_famp * exp(-cl_pna_kdes * pna_days)

    # 2. Individual parameters (control stream $PK)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl_q * f_pma * f_pna
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    q <- exp(lq) * (WT / 70)^cov_wt_cl_q
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc_vp
    q_csf <- exp(lq_csf) * (WT / 70)^cov_wt_cl_q
    v_csf <- exp(lv_csf) * (WT / 70)^cov_wt_vc_vp
    ka <- exp(lka)

    # Oral bioavailability, logit-normal (BIO1, BIO2, F1)
    logitfdepot_i <- logitfdepot + etalogitfdepot
    fdepot <- expit(logitfdepot_i)

    # CSF:plasma ratio with the CSF-protein effect multiplying the logit
    # (Methods Eqs 7-9; control stream UPTK1, UPTK2, UPTK)
    logitppc_i <- logitkp_csf * (1 + cov_csftpro_logitkp_csf * (CSF_TPRO - 0.94))
    kp_csf <- expit(logitppc_i)

    # 3. Micro-constants (Figure S5 legend)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k_central_csf <- q_csf * kp_csf / vc
    k_csf_central <- q_csf / v_csf

    # 4. ODE system (ADVAN5: depot -> central <-> peripheral1, central <-> csf)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1 -
      k_central_csf * central + k_csf_central * csf
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(csf) <- k_central_csf * central - k_csf_central * csf
    f(depot) <- fdepot

    # 5. Observation and error
    Cc <- central / vc
    Ccsf <- csf / v_csf
    propSd_Cc <- propSd_oral * ROUTE_ORAL + propSd_iv * (1 - ROUTE_ORAL)

    Cc ~ prop(propSd_Cc)
    Ccsf ~ add(addSd_Ccsf)
  })
}
