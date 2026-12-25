FDA_2020_ofatumumab <- function() {
  description <- "Two-compartment quasi-steady-state TMDD population PK model for subcutaneous and intravenous ofatumumab in adults with relapsing multiple sclerosis (FDA BLA 125326 SUPPL-70, 2020)"
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clinical Pharmacology Review (Appendix 1: Division of Pharmacometrics Review),",
    "BLA 125326, SUPPL-70 (sBLA 125326/S0248), KESIMPTA (ofatumumab),",
    "Novartis Pharmaceuticals; review signed 2020-06-19, action date 2020-08-20.",
    "Sponsor's final population PK model (Novartis population PK report,",
    "25 Nov 2019, Table 5-11, p. 51; FDA Review Table 2-1, p. 12).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2024/125326Orig1s070.pdf.",
    "Related later joint popPK/B-cell publication on the same five studies:",
    "Yu et al. (2022) CNS Drugs 36(3):283-300 (see modellib('Yu_2022_ofatumumab')).",
    sep = " "
  )
  vignette <- "FDA_2020_ofatumumab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  # Sponsor's final population PK model from FDA BLA 125326 SUPPL-70 Clinical
  # Pharmacology Review, Appendix 1 (Division of Pharmacometrics Review),
  # Table 2-1 (p. 12; PDF p. 352), independently verified by the FDA reviewer.
  # Structure: 2-compartment quasi-steady-state (QSS) TMDD model with
  # first-order SC absorption (depot -> central), linear free-drug clearance,
  # central-peripheral exchange, and time-decaying CD20 receptor synthesis rate
  # ksyn(t) = ksyn_inf + (ksyn_0 - ksyn_inf) * exp(-kdes * t / 365.25).
  #
  # Receptor parameters R0, ksyn0, ksyn_inf, and KD are reported in nmol/L
  # (or nmol/L/day) in Table 2-1 and converted to drug-equivalent mg/L using
  # the ofatumumab molecular weight of 149 kDa (FDA BLA 125326 SUPPL-70
  # nonclinical review, PDF p. 260; consistent with Yu_2022_ofatumumab.R).
  compartmentData <- list(
    depot        = list(analyte = "ofatumumab",    units = "mg",   specimen = "administration site", verified = TRUE),
    central      = list(analyte = "ofatumumab",    units = "mg",   specimen = "plasma",              verified = TRUE),
    peripheral1  = list(analyte = "ofatumumab",    units = "mg",   specimen = "plasma",              verified = TRUE),
    total_target = list(analyte = "CD20 receptor", units = "mg/L", specimen = "not applicable",      verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight (baseline; time-fixed)",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Power effect (WT / 70)^beta on ka, CL, Q, Vc, ke(P), and ksyn0; reference body weight is 70 kg per Table 2-1 (WT70) and Reviewer's Analysis (p. 19).",
      source_name        = "WT70"
    ),
    SEXF = list(
      description        = "Female sex indicator (1 = female, 0 = male)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (male)",
      notes              = "Logit-scale shift on SC bioavailability F (beta = -0.152 in Table 2-1); females have lower steady-state AUC and Cmax than males at matched weight (Table 3-1, p. 18).",
      source_name        = "female"
    ),
    DEVICE_AI = list(
      description        = "Subcutaneous autoinjector device indicator (1 = autoinjector, 0 = pre-filled syringe)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (PFS)",
      notes              = "Exponential effect exp(beta * DEVICE_AI) on complex elimination rate ke(P) per Table 2-1; set to 0 for pre-filled syringe and IV cohorts.",
      source_name        = "auto-injector"
    ),
    ROUTE_IV = list(
      description        = "Intravenous administration indicator (1 = IV, 0 = SC)",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (SC)",
      notes              = "Exponential effect exp(beta * ROUTE_IV) on baseline target synthesis rate ksyn0 per Table 2-1; dose into 'central' for IV (ROUTE_IV = 1) and 'depot' for SC (ROUTE_IV = 0).",
      source_name        = "IV"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description        = "Baseline age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Evaluated graphically by age quartiles in Study COMB157G2102 (18-55 years; Figure 3-3, p. 17) and not retained in the final population PK model; no elderly (>65 years) PK data were available.",
      source_name        = "Age"
    ),
    BLBCELL = list(
      description        = "Baseline CD19+ B-cell count",
      units              = "cells/uL",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Evaluated graphically by quartiles in Study COMB157G2102 (15-859 cells/uL; Figure 3-8, p. 21) and not retained in the final population PK model.",
      source_name        = "Baseline B-cell"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 1451L,
    n_studies      = 5L,
    age_range      = "18-56 years (Study 2102 quartiles 18-55 years; Phase 3 Studies 2301/2302 18-56 years)",
    age_median     = "38 years (Phase 3 mean 38 years; Study 2102 Q2/Q3 boundary 37 years)",
    weight_range   = "45-168 kg (Study 2102 quartiles: 45-61, 61-70, 70-85, 85-168 kg)",
    weight_median  = "70 kg (reference weight WT70 and Study 2102 median)",
    sex_female_pct = 68.0,
    race_ethnicity = c(White = 91.7, Black = 2.3, Asian = 2.3, Other = 3.7),
    disease_state  = "Adults with relapsing forms of multiple sclerosis (RMS), including relapsing-remitting MS (RRMS), clinically isolated syndrome, and active secondary progressive disease.",
    dose_range     = "COMB157G2301, COMB157G2302, COMB157G2102: 20 mg SC on Weeks 0, 1, 2 followed by 20 mg SC q4w from Week 4 (PFS or autoinjector). OMS112831: 3, 30, or 60 mg SC q12w or 60 mg SC q4w. OMS115102: 100, 300, or 700 mg IV.",
    regions        = "Multi-regional (Europe, North America, South America, Asia, Africa; Clinical Review Tables 11 and 34).",
    studies        = "COMB157G2301 (ASCLEPIOS I, n=465 ofatumumab), COMB157G2302 (ASCLEPIOS II, n=481 ofatumumab), COMB157G2102 (APLIOS, n=284: 141 AI, 143 PFS), OMS112831 (MIRROR, Phase 2 SC), OMS115102 (Phase 2 IV).",
    notes          = "Pooled 5-study popPK analysis (N=1451: 1330 White, 34 Black, 33 Asian, 54 Other; FDA ClinPharm Review pp. 10, 20-21). Treatment-induced ADA incidence in Phase 3 was 2/923 (<1%), with no neutralizing antibodies detected."
  )

  ini({
    # ---- Structural PK (FDA Review Table 2-1, p. 12; PDF p. 352) ------------
    lka         <- log(0.329);                 label("First-order SC absorption rate ka at 70 kg (1/day)")                     # Table 2-1, p. 12
    logitfdepot <- log(0.358 / (1 - 0.358));   label("Logit SC bioavailability F for males; typical F = 0.358 (fraction)")     # Table 2-1, p. 12
    lcl         <- log(0.156);                 label("Linear free-drug clearance CL at 70 kg (L/day)")                         # Table 2-1, p. 12
    lq          <- log(0.0462);                label("Intercompartmental clearance Q at 70 kg (L/day)")                        # Table 2-1, p. 12
    lvc         <- log(2.8);                   label("Central volume of distribution Vc at 70 kg (L)")                         # Table 2-1, p. 12
    lvp         <- fixed(log(2.8));            label("Peripheral volume of distribution Vp (L)")                               # Table 2-1, p. 12 (fixed)
    lkep        <- log(1.01);                  label("Complex elimination rate constant ke(P) at 70 kg with PFS (1/day)")      # Table 2-1, p. 12

    # ---- TMDD-QSS receptor and binding parameters ---------------------------
    # R0, ksyn0, ksyn_inf, and KD are reported in nmol/L (or nmol/L/day) in
    # Table 2-1 and converted to drug-equivalent mg/L using ofatumumab MW =
    # 149 kDa (FDA BLA 125326 SUPPL-70 nonclinical review, PDF p. 260):
    #   c[mg/L]      = c[nmol/L] * 149 / 1000 = c[nmol/L] * 0.149
    #   R0           = 11.2   * 0.149 = 1.6688 mg/L
    #   ksyn0        = 0.49   * 0.149 = 0.07301 mg/L/day
    #   ksyn_inf     = 0.0431 * 0.149 = 0.0064219 mg/L/day
    #   KD           = 0.167  * 0.149 = 0.024883 mg/L
    lrbase_target <- log(1.6688);              label("Baseline CD20 receptor concentration R0 in drug-eq; Table 2-1: 11.2 nmol/L (mg/L)")          # Table 2-1, p. 12
    lksyn0        <- log(0.07301);             label("Target synthesis rate at t=0 ksyn0 in drug-eq; Table 2-1: 0.49 nmol/L/day (mg/L/day)")       # Table 2-1, p. 12
    lksyninf      <- log(0.0064219);           label("Asymptotic target synthesis rate ksyn_inf in drug-eq; Table 2-1: 0.0431 nmol/L/day (mg/L/day)") # Table 2-1, p. 12
    lkdes         <- log(2.65);                label("Time-decay rate constant on target synthesis rate kdes (1/year)")                              # Table 2-1, p. 12
    lkd           <- fixed(log(0.024883));     label("Equilibrium dissociation constant KD in drug-eq; Table 2-1: 0.167 nmol/L (mg/L)")              # Table 2-1, p. 12 (fixed)
    lkoff         <- fixed(log(5.53));         label("Drug-target dissociation rate constant koff (1/day)")                                          # Table 2-1, p. 12 (fixed)

    # ---- Covariate effects (FDA Review Table 2-1, p. 12; PDF p. 352) --------
    e_wt_ka       <- -0.768; label("Power exponent of (WT/70) on ka (unitless)")                           # Table 2-1, p. 12
    e_sexf_fdepot <- -0.152; label("Female sex shift on logit SC bioavailability F (unitless)")            # Table 2-1, p. 12
    e_wt_cl       <-  1.47;  label("Power exponent of (WT/70) on CL (unitless)")                           # Table 2-1, p. 12
    e_wt_q        <-  2.33;  label("Power exponent of (WT/70) on Q (unitless)")                            # Table 2-1, p. 12
    e_wt_vc       <-  0.767; label("Power exponent of (WT/70) on Vc (unitless)")                           # Table 2-1, p. 12
    e_wt_kep      <-  0.936; label("Power exponent of (WT/70) on ke(P) (unitless)")                        # Table 2-1, p. 12
    e_ai_kep      <-  0.495; label("Exponential effect of autoinjector on ke(P) (unitless)")               # Table 2-1, p. 12
    e_wt_ksyn0    <- -0.387; label("Power exponent of (WT/70) on ksyn0 (unitless)")                        # Table 2-1, p. 12
    e_iv_ksyn0    <-  1.68;  label("Exponential effect of IV administration on ksyn0 (unitless)")          # Table 2-1, p. 12

    # ---- Inter-individual variability (FDA Review Table 2-1, p. 12) ---------
    # Monolix reports IIV as SD of the random effect; variances are SD^2.
    # Correlated block (ka, CL, kdes):
    #   sd_ka = 0.829, sd_cl = 0.57, sd_kdes = 1.09
    #   cov(ka, CL)   = -0.169 * 0.829 * 0.57 = -0.07985757
    #   cov(ka, kdes) =  0.239 * 0.829 * 1.09 =  0.21596279
    #   cov(CL, kdes) =  0.802 * 0.57  * 1.09 =  0.49828260
    etalka + etalcl + etalkdes ~ c(
      0.829^2,
      -0.07985757, 0.57^2,
       0.21596279, 0.49828260, 1.09^2
    )  # Table 2-1, p. 12; correlated block 'ka', 'CL', 'kdes'

    etalogitfdepot ~ 0.252^2  # Table 2-1, p. 12; IIV SD on logit F = 0.252
    etalq          ~ 0.425^2  # Table 2-1, p. 12; IIV SD on Q = 0.425
    etalvc         ~ 0.2^2    # Table 2-1, p. 12; IIV SD on Vc = 0.2
    etalkep        ~ 1.07^2   # Table 2-1, p. 12; IIV SD on ke(P) = 1.07
    etalrbase_target ~ 0.434^2  # Table 2-1, p. 12; IIV SD on R0 = 0.434
    etalksyn0      ~ 0.159^2  # Table 2-1, p. 12; IIV SD on ksyn0 = 0.159

    # ---- Residual error (FDA Review Table 2-1, p. 12; PDF p. 352) -----------
    addSd  <- 0.0322; label("Additive residual error for ofatumumab plasma concentration (mg/L)")      # Table 2-1, p. 12
    propSd <- 0.267;  label("Proportional residual error for ofatumumab plasma concentration (fraction)") # Table 2-1, p. 12
  })

  model({
    # ---- Individual structural parameters -----------------------------------
    ka           <- exp(lka + etalka) * (WT / 70)^e_wt_ka
    logit_f      <- logitfdepot + etalogitfdepot + e_sexf_fdepot * SEXF
    fdepot       <- expit(logit_f)
    cl           <- exp(lcl + etalcl) * (WT / 70)^e_wt_cl
    q            <- exp(lq + etalq) * (WT / 70)^e_wt_q
    vc           <- exp(lvc + etalvc) * (WT / 70)^e_wt_vc
    vp           <- exp(lvp)
    kep          <- exp(lkep + etalkep) * (WT / 70)^e_wt_kep * exp(e_ai_kep * DEVICE_AI)
    rbase_target <- exp(lrbase_target + etalrbase_target)
    ksyn0        <- exp(lksyn0 + etalksyn0) * (WT / 70)^e_wt_ksyn0 * exp(e_iv_ksyn0 * ROUTE_IV)
    ksyninf      <- exp(lksyninf)
    kdes         <- exp(lkdes + etalkdes)
    kd           <- exp(lkd)
    koff         <- exp(lkoff)

    # ---- TMDD-QSS algebra ---------------------------------------------------
    # All concentrations on a single drug-equivalent mg/L scale (MW = 149 kDa).
    kon    <- koff / kd
    ks     <- (kep + koff) / kon

    # Monotonically declining time effect on target synthesis rate ksyn(t).
    # t is in days; kdes is in 1/year (/ 365.25 converts days to years).
    ksyn_t <- ksyninf + (ksyn0 - ksyninf) * exp(-kdes * t / 365.25)
    kdeg_t <- ksyn_t / rbase_target

    # Total central and peripheral drug concentrations (mg/L)
    ltot   <- central / vc
    lp     <- peripheral1 / vp
    rtot   <- total_target

    # QSS quadratic for free drug concentration lc (mg/L)
    qsscore <- ltot - rtot - ks
    lc      <- 0.5 * (qsscore + sqrt(qsscore * qsscore + 4 * ltot * ks))
    bound   <- ltot - lc

    # ---- ODE system ---------------------------------------------------------
    d/dt(depot)        <- -ka * depot
    d/dt(central)      <-  ka * depot - cl * lc - q * (lc - lp) - kep * vc * bound
    d/dt(peripheral1)  <-  q * (lc - lp)
    d/dt(total_target) <-  ksyn_t - kdeg_t * rtot - (kep - kdeg_t) * bound

    # ---- Initial conditions -------------------------------------------------
    total_target(0) <- rbase_target

    # ---- Bioavailability ----------------------------------------------------
    # F applies to SC dosing into depot. For IV dosing, dose into 'central'
    # directly (F = 1 by default) with ROUTE_IV = 1 and DEVICE_AI = 0.
    f(depot) <- fdepot

    # ---- Observation variable and residual error ----------------------------
    # Total ofatumumab plasma concentration (mg/L)
    Cc <- ltot
    Cc ~ add(addSd) + prop(propSd)
  })
}
