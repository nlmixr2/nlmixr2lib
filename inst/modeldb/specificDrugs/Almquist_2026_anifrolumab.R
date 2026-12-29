Almquist_2026_anifrolumab <- function() {
  description <- "Coupled population PK, proteinuria (24-hour urine protein-creatinine ratio, UPCR24) and treatment-discontinuation model for intravenous anifrolumab (anti-IFNAR1 IgG1-kappa) in adults with active lupus nephritis on standard therapy (Almquist 2026, TULIP-LN phase 2): two-compartment QSS-TMDD PK through a dynamic IFNAR1 receptor pool, with linear clearance depending on the time-varying modelled UPCR24 (a PK-PD feedback loop); UPCR24 relaxes towards a standard-therapy-reduced steady state with a power-shape exponent and a characteristic time shortened linearly by anifrolumab concentration; a constant-baseline proportional-hazards dropout model driven by the instantaneous anifrolumab concentration and UPCR24."
  reference <- paste(
    "Almquist J, Chia YL, Tummala R, Bertagnolli L, Jayne D, Tang W, Lindholm C.",
    "Anifrolumab Dose Regimen Selection for a Phase 3 Trial in Lupus Nephritis.",
    "Clin Pharmacol Ther. 2026;120(2):429-439. doi:10.1002/cpt.70307.",
    sep = " "
  )
  vignette <- "Almquist_2026_anifrolumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  paper_specific_parameters <- c("shape_upcr")

  compartmentData <- list(
    central = list(analyte = "anifrolumab (free)", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "anifrolumab (free)", units = "mg", specimen = "tissue", verified = TRUE),
    target_total = list(
      analyte = "IFNAR1 receptor (free + anifrolumab-bound)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    upcr = list(
      analyte = "24-hour urine protein-creatinine ratio (UPCR24)",
      units = "mg/mg",
      specimen = "urine",
      verified = TRUE
    ),
    cumhaz = list(
      analyte = "cumulative hazard of investigational-product discontinuation (dropout)",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed (baseline). Power covariate on linear CL and on Vc, normalised to 63.1 kg, 'the observed typical body weight in patients with LN' (Almquist 2026 Equation 2; Data S1 $PK 'CLBWFACTOR = (BW/63.1)**THETA(11)', 'V2BWFACTOR = (BW/63.1)**THETA(13)').",
      source_name = "BW"
    ),
    BGENE21_HIGH = list(
      description = "Baseline type I interferon gene signature test status (IFNGS-high vs IFNGS-low)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (IFNGS-high)",
      notes = "1 = IFNGS-high at baseline (reference; factor on CL = 1); 0 = IFNGS-low (CL multiplied by cov_ifngslow_cl = 0.781). Data S1 $PK 'CLIFNFACTOR = THETA(10)**(1-IFNHIGH) ; IFNHIGH is 1 for \"high\" and 0 for \"low\"'. Only 5 TULIP-LN patients were IFNGS-low (Results, PK results).",
      source_name = "IFNHIGH"
    )
  )

  population <- list(
    n_subjects = 145L,
    n_subjects_pk = 95L,
    n_studies = 1L,
    studies = "TULIP-LN phase 2 (NCT02547922), modified intention-to-treat population: anifrolumab basic regimen (BR, 300 mg IV Q4W; n = 45), intensified regimen (IR, 900 mg IV Q4W x3 then 300 mg Q4W; n = 51), placebo (IV Q4W; n = 49), all alongside mycophenolate mofetil and glucocorticoids.",
    n_observations = "612 PK observations in 95 anifrolumab-treated patients (21, 3.4%, below the 20 ng/mL LLOQ and excluded); 931 UPCR24 observations in 145 patients (Results).",
    age_range = "18-67 years (Table S1 per-arm medians 32-35 years)",
    weight_range = "Per-arm mean +/- SD 62.7 +/- 12.3 (BR), 67.7 +/- 16.8 (IR), 65.6 +/- 13.3 (placebo) kg; reference weight 63.1 kg (Table S1; Equation 2)",
    sex_female_pct = 82.8,
    race_ethnicity = c(
      White = 45.5,
      Asian = 19.3,
      Black = 4.8,
      AmericanIndianAlaskaNative = 2.8,
      NativeHawaiianPacificIslander = 0.7,
      Other = 26.9
    ),
    hispanic_latino_pct = 44.8,
    disease_state = "Adults with biopsy-proven active proliferative Class III or IV (+/- coexistent Class V) lupus nephritis (ISN/RPS 2003), UPCR24 > 1 mg/mg and eGFR >= 35 mL/min/1.73 m^2 at screening, fulfilling the 2019 EULAR/ACR SLE criteria.",
    dose_range = "Anifrolumab 300 mg IV Q4W, or 900 mg IV Q4W for 3 doses then 300 mg IV Q4W, for 52 weeks with optional continuation to Week 104; placebo arm contributed UPCR24 and dropout data only.",
    regions = "Global: Latin America 34.5%, Europe 28.3%, North America 18.6%, Asia Pacific 18.6% (Table S1).",
    baseline_upcr = "Typical baseline UPCR24 2.38 mg/mg (estimated); observed typical baseline used for centring CL 2.528505 mg/mg.",
    notes = "Demographics from Almquist 2026 Table S1 (pooled across arms by the maintainers). The dropout sub-model uses a curated subset of discontinuations (those that would also require discontinuation in the phase 3 IRIS trial) and is valid for Year 1 only (Data S1, Supplementary Methods)."
  )

  ini({
    # PK (QSS-TMDD), IFNGS-high reference patient at 63.1 kg. Values are the
    # final estimates carried as fixed THETAs in the Data S1 control stream
    # ($THETA 1-19, 'parameters of PK-UPCR model only fixed when estimating the
    # dropout model'), which round to Table 1.
    lcl <- log(0.253246); label("Linear clearance at the reference UPCR24 of 2.528505 mg/mg, IFNGS-high, 63.1 kg (L/day)") # Table 1 CLTV = 0.253 L/day; Data S1 THETA(1) = 0.253246
    lvc <- log(2.59946); label("Central volume of distribution at 63.1 kg (L)") # Table 1 VC = 2.60 L; Data S1 THETA(2) = 2.59946
    lq <- fixed(log(0.937)); label("Intercompartmental clearance (L/day)") # Table 1 Q = 0.937 (fixed); Data S1 THETA(3) = 0.937 FIX
    lvp <- log(2.09038); label("Peripheral volume of distribution (L)") # Table 1 VP = 2.09 L; Data S1 THETA(4) = 2.09038
    lkss <- fixed(log(0.712)); label("Quasi-steady-state constant Kss (nmol/L)") # Table 1 KSS = 0.712 (fixed); Data S1 THETA(5) = 0.712 FIX
    lrbase_target <- log(0.103958); label("Baseline IFNAR1 receptor concentration R0 (nmol/L)") # Table 1 R0 = 0.104 nM; Data S1 THETA(6) = 0.103958
    kint <- fixed(77.4); label("Internalisation rate constant of the drug-receptor complex, also the receptor turnover rate (1/day)") # Table 1 KINT = 77.4 (fixed); Data S1 THETA(7) = 77.4 FIX, 'KINT = KR'

    # Covariate effects
    cov_ifngslow_cl <- 0.781244; label("Multiplicative factor on CL for IFNGS-low patients (unitless)") # Table 1 CLIFNLOW = 0.781; Data S1 THETA(10) = 0.781244
    cov_wt_cl <- 0.408395; label("Power exponent of (WT/63.1) on CL (unitless)") # Table 1 CLWT = 0.408; Data S1 THETA(11) = 0.408395
    cov_wt_vc <- 0.584791; label("Power exponent of (WT/63.1) on Vc (unitless)") # Table 1 VWT = 0.585; Data S1 THETA(13) = 0.584791
    cov_upcr_cl <- 0.209832; label("Relative change in linear CL per mg/mg of modelled UPCR24 above 2.528505 mg/mg (1/(mg/mg))") # Table 1 CLUPCR = 0.210; Data S1 THETA(12) = 0.209832

    # UPCR24 sub-model (Equations 4-5)
    lrbase_upcr <- log(2.38133); label("Baseline UPCR24, Ub (mg/mg)") # Table 1 Ub = 2.38 mg/mg; Data S1 THETA(14) = 2.38133
    iplac <- 0.733591; label("Steady-state fractional reduction of UPCR24 by standard therapy, Es (fraction)") # Table 1 Es = 0.734; Data S1 THETA(15) = 0.733591
    lthalf_upcr <- log(71.7026); label("Characteristic (half-life-like) time of UPCR24 equilibration without anifrolumab, k (day)") # Table 1 k = 71.7 day; Data S1 THETA(16) = 71.7026
    shape_upcr <- 0.511903; label("Shape exponent x of the UPCR24 equilibration (unitless)") # Table 1 x = 0.512; Data S1 THETA(18) = 0.511903
    slope <- 1.11424; label("Linear effect of anifrolumab concentration on the UPCR24 equilibration rate, a (1/uM)") # Table 1 a = 1.11 1/uM; Data S1 THETA(17) = 1.11424

    # Dropout (IP discontinuation) proportional-hazards model (Equation 6).
    # Estimated after the PK-UPCR fit; Data S1 lists only initial values for
    # THETA(20-22), so the final estimates come from Table 1.
    lhaz_base <- log(0.253); label("Constant base hazard of dropout, beta0 (1/year)") # Table 1 beta0 = 0.253 1/year
    cov_cc_haz <- -4.94; label("Log-hazard coefficient per uM of anifrolumab serum concentration, betaPK (1/uM)") # Table 1 betaPK = -4.94 1/uM
    cov_upcr_haz <- 0.304; label("Log-hazard coefficient per mg/mg of modelled UPCR24, betaUPCR (1/(mg/mg))") # Table 1 betaUPCR = 0.304

    # IIV. Table 1 reports CV% = 100*sqrt(omega^2) for every row.
    etalcl ~ 0.0548076 # Table 1 IIV CL 23.4% CV; Data S1 $OMEGA 1 = 0.0548076
    etalrbase_target ~ 0.0345197 # Table 1 IIV R0 18.6% CV; Data S1 $OMEGA 2 = 0.0345197
    etalrbase_upcr ~ 0.292335 # Table 1 IIV Ub 54.1% CV; Data S1 $OMEGA 3 = 0.292335
    etaiplac ~ 1.60984 # Table 1 IIV Es 127% CV; Data S1 $OMEGA 4 = 1.60984, on log(1 - Es)
    etalthalf_upcr ~ 0.208985 # Table 1 IIV k 45.7% CV; Data S1 $OMEGA 5 = 0.208985
    etaexpSd_upcr ~ 0.0411457 # Table 1 IIV UPCR residual error 20.3% CV; Data S1 $OMEGA 6 = 0.0411457

    # Residual error ($SIGMA 1 FIX x3; SDs carried as THETAs)
    propSd <- 0.26077; label("Proportional residual error on anifrolumab concentration (fraction)") # Table 1 26.1%; Data S1 THETA(8) = 0.26077
    addSd <- 0.0691555; label("Additive residual error on anifrolumab concentration (ug/mL)") # Table 1 69.2 ng/mL; Data S1 THETA(9) = 69.1555 ng/mL
    expSd_upcr <- 0.496077; label("Lognormal residual error on UPCR24, typical value, SD on the log scale (unitless)") # Table 1 49.6%; Data S1 THETA(19) = 0.496077
  })

  model({
    # Anifrolumab molecular weight: Data S1 $ERROR converts nM to ng/mL with a
    # factor of 148, i.e. 0.148 mg/nmol.
    mwdrug <- 0.148

    # Linear CL without the UPCR24 term (Equation 1; Data S1 CLCONST)
    cl_const <- exp(lcl + etalcl) * cov_ifngslow_cl^(1 - BGENE21_HIGH) * (WT / 63.1)^cov_wt_cl
    vc <- exp(lvc) * (WT / 63.1)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp)
    kss <- exp(lkss)
    rbase_target <- exp(lrbase_target + etalrbase_target)

    # UPCR24 parameters. Es = 1 - (1 - EsTV) * exp(eta), so 1 - Es is lognormal
    # (Methods, after Equation 5; Data S1 'PBR = 1 - ((1 - TVPBR) * EXP(ETA(4)))').
    rbase_upcr <- exp(lrbase_upcr + etalrbase_upcr)
    iplac_i <- 1 - (1 - iplac) * exp(etaiplac)
    thalf_upcr <- exp(lthalf_upcr + etalthalf_upcr)
    haz_base <- exp(lhaz_base) / 365 # 1/year -> 1/day, as Data S1 'BASEHAZARD/365'

    # Free drug and total receptor concentrations (nmol/L)
    Cc_unbound_nM <- central / vc / mwdrug
    cperi_nM <- peripheral1 / vp / mwdrug
    target_total_nM <- target_total / vc
    complex_nM <- target_total_nM * Cc_unbound_nM / (kss + Cc_unbound_nM)

    # Data S1 safeguard: UPCR24 below zero is treated as zero
    upcr_pos <- max(upcr, 0)

    # Equation 3 / Data S1: CL changes with the modelled UPCR24
    cl <- cl_const * (1 + (upcr_pos - 2.528505) * cov_upcr_cl)

    # QSS-TMDD (Data S1 $DES DADT(2)-DADT(4)), written in mass for the drug
    qss_denom <- 1 + target_total_nM * kss / (kss + Cc_unbound_nM)^2
    d/dt(central) <- -(cl * Cc_unbound_nM + kint * complex_nM * vc + q * (Cc_unbound_nM - cperi_nM)) * mwdrug / qss_denom
    d/dt(peripheral1) <- q * (Cc_unbound_nM - cperi_nM) * mwdrug
    d/dt(target_total) <- kint * (rbase_target * vc - target_total)
    target_total(0) <- rbase_target * vc

    # Equations 4-5: drug effect Ea = 1 + a * c with c in uM shortens the
    # characteristic time of UPCR24 equilibration.
    ea <- 1 + slope * Cc_unbound_nM / 1000
    d/dt(upcr) <- log(2) / (thalf_upcr / ea) * (((1 - iplac_i) * rbase_upcr)^shape_upcr - upcr_pos^shape_upcr)
    upcr(0) <- rbase_upcr

    # Equation 6: dropout hazard (1/day); survival = probability of not having
    # discontinued the investigational product.
    hazard <- haz_base * exp(cov_upcr_haz * upcr_pos + cov_cc_haz * Cc_unbound_nM / 1000)
    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    surv <- exp(-cumhaz)

    # Observations
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined2()
    expSd_upcr_i <- expSd_upcr * exp(etaexpSd_upcr)
    upcr ~ lnorm(expSd_upcr_i)
  })
}
