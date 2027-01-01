Chia_2022_anifrolumab <- function() {
  description <- "Coupled two-compartment QSS-TMDD population PK and indirect-response PD model for intravenous anifrolumab (anti-IFNAR1 IgG1-kappa) and whole-blood 21-gene type I interferon gene signature (21-IFNGS) neutralization in adults with moderate to severe systemic lupus erythematosus (Chia 2022, pooled TULIP-1 and TULIP-2 trials)."
  reference <- paste(
    "Chia YL, Tummala R, Mai TH, Rouse T, Streicher K, White WI, Morand EF,",
    "Furie RA. Relationship Between Anifrolumab Pharmacokinetics,",
    "Pharmacodynamics, and Efficacy in Patients With Moderate to Severe",
    "Systemic Lupus Erythematosus. J Clin Pharmacol. 2022;62(9):1094-1105.",
    "doi:10.1002/jcph.2054. PK structure adapted from Almquist et al. (2022)",
    "J Clin Pharmacol 62(9):1106-1120, doi:10.1002/jcph.2055; see",
    "modellib('Almquist_2022_anifrolumab').",
    sep = " "
  )
  vignette <- "Chia_2022_anifrolumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "anifrolumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "anifrolumab",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    target_total = list(
      analyte = "IFNAR1 receptor",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    effect = list(
      analyte = "21-gene type I interferon gene signature",
      units = "(unitless)",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed (baseline). Used for allometric scaling of linear CL and Vc with reference weight 69.1 kg in the upstream SLE popPK backbone (Almquist 2022 Table S2). Median baseline weight in Chia 2022 IFNGS-high SLE patients was 67.6 kg (IQR 58.0-82.3 kg, Table 1).",
      source_name = "BLWGHT"
    ),
    BGENE21_HIGH = list(
      description = "Baseline 4-gene type I interferon gene signature status (IFNGS-high vs IFNGS-low)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (IFNGS-high)",
      notes = "1 = IFNGS-high at screening (reference category, factor on linear CL = 1); 0 = IFNGS-low (linear CL multiplied by cov_ifngslow_cl = 0.793). Carried from the upstream Almquist 2022 SLE popPK backbone. Chia 2022 fit the 21-IFNGS PD sub-model in IFNGS-high patients only (BGENE21_HIGH = 1).",
      source_name = "BGENEFLG"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 646L,
    n_subjects_total = 819L,
    n_subjects_ifngs_high = 676L,
    n_studies = 2L,
    studies = "Phase 3 TULIP-1 (NCT02446912) and TULIP-2 (NCT02446899) randomized, double-blind, placebo-controlled 52-week trials.",
    age_range = "18-70 years (eligibility; IFNGS-high IQR 32-49 years, Table 1)",
    age_median = "40 years (IFNGS-high, IQR 32-49 years; Table 1)",
    weight_median = "67.6 kg (IFNGS-high, IQR 58.0-82.3 kg; Table 1)",
    sex_female_pct = 92.5,
    race_ethnicity = c(White = 62.9, Black = 13.8, Asian = 11.8, Other = 11.5),
    disease_state = "Adults with moderate to severe systemic lupus erythematosus (SLEDAI-2K >= 6, clinical SLEDAI-2K >= 4) and high baseline 4-gene type I IFNGS despite standard therapy.",
    dose_range = "Placebo, 150 mg (TULIP-1 only), or 300 mg IV every 4 weeks for 48 weeks (13 doses, weeks 0-48).",
    regions = "Global (IFNGS-high, Table 1): Europe 35.4% (239), North America 34.2% (231), Latin America 17.0% (115), Asia Pacific 10.4% (70), Rest of world 3.1% (21).",
    baseline_ifngs21 = "Median 15.1 (IQR 8.8-22.4) fold-change relative to 30 pooled healthy controls in IFNGS-high patients (Table 1); model-estimated GS0 = 13.1 (Table 2).",
    notes = "Demographics from Chia 2022 Table 1 (n = 676 IFNGS-high patients; 646 included in the PK/PD modeling analysis set: 289 placebo, 70 anifrolumab 150 mg, 287 anifrolumab 300 mg). IFNGS-low patients (n = 143, median baseline 21-IFNGS 1.1) were excluded from PK/PD modeling."
  )

  ini({
    # Upstream SLE popPK backbone -- carried from companion model Almquist_2022_anifrolumab (Almquist 2022 Table 1 and Supplement appendix)
    lcl           <- fixed(log(0.193));  label("Linear systemic clearance at 69.1 kg, IFNGS-high; from Almquist 2022 (L/day)")          # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: CL = 0.193 L/day
    lvc           <- fixed(log(2.93));   label("Central volume of distribution at 69.1 kg; from Almquist 2022 (L)")                    # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: Vc = 2.93 L
    lq            <- fixed(log(0.937));  label("Inter-compartmental clearance; from Almquist 2022 (L/day)")                            # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: Q = 0.937 L/day
    lvp           <- fixed(log(3.30));   label("Peripheral volume of distribution; from Almquist 2022 (L)")                            # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: Vp = 3.30 L
    lkss          <- fixed(log(0.712));  label("Quasi-steady-state binding constant Kss; from Almquist 2022 (nmol/L)")                 # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: Kss = 0.712 nmol/L
    lrbase_target <- fixed(log(0.0999)); label("Baseline IFNAR1 receptor concentration R0; from Almquist 2022 (nmol/L)")               # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: R0 = 0.0999 nmol/L
    lkdeg         <- fixed(log(77.4));   label("IFNAR1 degradation and complex internalization rate; from Almquist 2022 (1/day)")      # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1 / Supplement: kdeg = kint = 77.4 d^-1

    # Upstream PK covariate and time-varying clearance parameters (Almquist 2022 Table 1)
    cov_ifngslow_cl <- fixed(0.793);       label("Multiplicative factor on linear CL for IFNGS-low; from Almquist 2022 (unitless)")      # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: F_IFNGS-low = 0.793
    cov_wt_cl       <- fixed(0.601);       label("Allometric power exponent of (WT/69.1) on CL; from Almquist 2022 (unitless)")          # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: BW on CL = 0.601
    cov_wt_vc       <- fixed(0.764);       label("Allometric power exponent of (WT/69.1) on Vc; from Almquist 2022 (unitless)")          # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: BW on Vc = 0.764
    cl_time_max   <- fixed(-0.155);      label("Maximal asymptotic change in log(CL) over time; from Almquist 2022 (unitless)")        # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: Tmax = -0.155
    lcl_t50       <- fixed(log(380));    label("Time to half-maximal change in log(CL); from Almquist 2022 (day)")                     # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: TC50 = 380 days

    # Upstream PK IIV variances (Almquist 2022 Table 1)
    etalcl           ~ fixed(0.109)   # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: omega^2 = 0.109
    etalvc           ~ fixed(0.0723)  # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: omega^2 = 0.0723
    etalrbase_target ~ fixed(0.0882)  # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: omega^2 = 0.0882
    etacl_time_max   ~ fixed(0.146)   # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: omega^2 = 0.146 (additive on cl_time_max)

    # Upstream PK residual error (Almquist 2022 Table 1)
    propSd <- fixed(0.305);   label("Proportional residual error on serum anifrolumab; from Almquist 2022 (fraction)")                 # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: proportional SD = 0.305
    addSd  <- fixed(0.0201);  label("Additive residual error on serum anifrolumab; from Almquist 2022 (ug/mL)")                        # upstream Almquist_2022_anifrolumab; Almquist 2022 Table 1: additive SD = 20.1 ng/mL = 0.0201 ug/mL

    # 21-IFNGS indirect-response PD parameters -- estimated in Chia 2022 Table 2 (n = 646 IFNGS-high SLE patients)
    limax  <- log(0.94);   label("Maximal fractional inhibition of 21-IFNGS production (fraction)")                                    # Chia 2022 Table 2: Imax = 0.94 (SE 0.00355)
    lic50  <- log(6.56);   label("Free anifrolumab concentration for half-maximal inhibition of 21-IFNGS production (nmol/L)")         # Chia 2022 Table 2: IC50 = 6.56 nM (SE 0.90)
    lrbase <- log(13.1);   label("Baseline 21-gene type I interferon gene signature fold-change, GS0 (unitless)")                      # Chia 2022 Table 2: GS0 = 13.1 (SE 0.395)
    lkout  <- log(0.746);  label("First-order elimination rate constant of 21-IFNGS (1/day)")                                          # Chia 2022 Table 2: kout = 0.746 d^-1 (SE 0.479)

    # PD IIV variances (Chia 2022 Table 2)
    etalic50  ~ 2.80   # Chia 2022 Table 2: Var(eta_IC50) = 2.80 (SE 0.381)
    etalrbase ~ 0.466  # Chia 2022 Table 2: Var(eta_GS0) = 0.466 (SE 0.0309)

    # PD residual error (Chia 2022 Table 2: sigma^2 = 0.182, SE 0.00617; proportional SD = sqrt(0.182) = 0.4266)
    propSd_ifngs <- sqrt(0.182); label("Proportional residual error on 21-IFNGS score (fraction)")                                     # Chia 2022 Table 2: sigma^2 = 0.182 (SE 0.00617); proportional form supported by Fig S9C-D CWRES floor
  })

  model({
    # Anifrolumab molecular weight (148 kDa = 0.148 mg/nmol; Chia 2022 Results)
    mwdrug <- 0.148

    # Reference body weight from upstream SLE popPK backbone (Almquist 2022 Table S2)
    wtref <- 69.1

    # 1. Derived covariate and time-varying clearance terms
    f_ifngs <- cov_ifngslow_cl^(1 - BGENE21_HIGH)
    cl_t50  <- exp(lcl_t50)
    f_emp   <- exp((cl_time_max + etacl_time_max) * t / (cl_t50 + t))

    # 2. Individual PK parameters
    cl           <- exp(lcl + etalcl) * f_ifngs * (WT / wtref)^cov_wt_cl * f_emp
    vc           <- exp(lvc + etalvc) * (WT / wtref)^cov_wt_vc
    q            <- exp(lq)
    vp           <- exp(lvp)
    kss          <- exp(lkss)
    rbase_target <- exp(lrbase_target + etalrbase_target)
    kdeg         <- exp(lkdeg)
    kint         <- kdeg

    # 3. Individual PD parameters (Chia 2022 Table 2 and Supplement Methods)
    imax  <- exp(limax)
    ic50  <- exp(lic50 + etalic50)
    rbase <- exp(lrbase + etalrbase)
    kout  <- exp(lkout)
    kin   <- rbase * kout

    # 4. Working concentrations and QSS-TMDD terms (Chia 2022 Supplement Methods)
    cdrug_ugmL <- central / vc
    cdrug_nM   <- cdrug_ugmL / mwdrug
    cperi_ugmL <- peripheral1 / vp
    target_total_nM   <- target_total / vc
    complex_nM <- target_total_nM * cdrug_nM / (kss + cdrug_nM)
    qss_denom  <- 1 + target_total_nM * kss / (kss + cdrug_nM)^2

    ab_loss_total <- cl * cdrug_ugmL +
                     kint * complex_nM * vc * mwdrug +
                     q * (cdrug_ugmL - cperi_ugmL)

    # 5. ODE system: QSS-TMDD PK + 21-IFNGS indirect-response PD (inhibition of production)
    d/dt(central)      <- -ab_loss_total / qss_denom
    d/dt(peripheral1)  <-  q * (cdrug_ugmL - cperi_ugmL)
    d/dt(target_total) <-  kdeg * (rbase_target * vc - target_total)
    target_total(0)    <-  rbase_target * vc

    d/dt(effect) <- kin * (1 - imax * cdrug_nM / (ic50 + cdrug_nM)) - kout * effect
    effect(0)    <- rbase

    # 6. Observations and residual error
    Cc <- cdrug_ugmL
    Cc ~ add(addSd) + prop(propSd)

    ifngs <- effect
    ifngs ~ prop(propSd_ifngs)
  })
}
