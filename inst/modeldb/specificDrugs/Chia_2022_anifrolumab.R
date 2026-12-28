Chia_2022_anifrolumab <- function() {
  description <- "Population PK/PD model for intravenous anifrolumab (anti-IFNAR1 IgG1-kappa) in IFNGS-high adults with moderate-to-severe systemic lupus erythematosus (Chia 2022, pooled TULIP-1 and TULIP-2): the two-compartment QSS-TMDD popPK model of Almquist 2022 (fixed) drives an indirect-response model in which free anifrolumab inhibits the production of the 21-gene type I interferon gene signature (21-IFNGS) through an Imax/IC50 function, with exponential IIV on IC50 and baseline 21-IFNGS and log-normal residual error."
  reference <- paste(
    "Chia YL, Tummala R, Mai TH, Rouse T, Streicher K, White WI, Morand EF,",
    "Furie RA. Relationship Between Anifrolumab Pharmacokinetics,",
    "Pharmacodynamics, and Efficacy in Patients With Moderate to Severe",
    "Systemic Lupus Erythematosus. J Clin Pharmacol. 2022;62(9):1094-1105.",
    "doi:10.1002/jcph.2054. PK layer: Almquist J, Kuruvilla D, Mai T,",
    "Tummala R, White WI, Tang W, Roskos L, Chia YL. Nonlinear Population",
    "Pharmacokinetics of Anifrolumab in Healthy Volunteers and Patients With",
    "Systemic Lupus Erythematosus. J Clin Pharmacol. 2022;62(9):1106-1120.",
    "doi:10.1002/jcph.2055.",
    sep = " "
  )
  vignette <- "Chia_2022_anifrolumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  # The 21-gene IFN gene signature state; same name and meaning as in
  # Volkova_2025_SLE_ifn_qsp.R, which also declares it paper-specific.
  paper_specific_compartments <- c("ifngs")

  compartmentData <- list(
    central = list(analyte = "anifrolumab (free)", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "anifrolumab (free)", units = "mg", specimen = "tissue", verified = TRUE),
    total_target = list(
      analyte = "IFNAR1 receptor (free + anifrolumab-bound)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    ifngs = list(
      analyte = "21-gene type I interferon gene signature score (fold change relative to 30 pooled healthy controls)",
      units = "unitless fold change",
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
      notes = "Time-fixed (baseline). PK layer only: power covariate on linear CL and Vc normalised to 69.1 kg (Almquist 2022 Table 1). Chia 2022 Table 1 median body weight in IFNGS-high patients 67.6 kg (IQR 58.0-82.3).",
      source_name = "BLWGHT"
    ),
    BGENE21_HIGH = list(
      description = "Baseline type I interferon gene signature test status (IFNGS-high vs IFNGS-low)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (IFNGS-high)",
      notes = "PK layer only: 1 = IFNGS-high by the 4-gene (IFI27, IFI44, IFI44L, RSAD2) screening test (reference; factor on CL = 1); 0 = IFNGS-low (CL multiplied by e_ifngslow_cl = 0.793; Almquist 2022 Table 1). The PK/PD model was fitted to IFNGS-high patients only (Chia 2022 Methods, PK/PD Analysis), so the PD layer is defined only for BGENE21_HIGH = 1.",
      source_name = "BGENEFLG"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 646L,
    n_subjects_by_arm = c(placebo = 289L, anifrolumab_150mg = 70L, anifrolumab_300mg = 287L),
    n_studies = 2L,
    studies = "Phase 3 TULIP-1 (NCT02446912; placebo, anifrolumab 150 mg or 300 mg IV Q4W) and TULIP-2 (NCT02446899; placebo or anifrolumab 300 mg IV Q4W), 48 weeks of dosing, 52-week assessment.",
    age_median = "40 years (IQR 32-49) in IFNGS-high patients (Chia 2022 Table 1)",
    age_range = "18-70 years (inclusion criterion)",
    weight_median = "67.6 kg (IQR 58.0-82.3) in IFNGS-high patients (Chia 2022 Table 1)",
    sex_female_pct = 92.5,
    race_ethnicity = "IFNGS-high fraction by race: White 78.3%, Black/African American 86.1%, Asian 95.2%, Other/missing 92.9% (Chia 2022 Table 1); race composition of the PK/PD subset not reported.",
    disease_state = "Moderate-to-severe SLE despite standard therapy (SLEDAI-2K >= 6), IFNGS-high by the 4-gene screening test; median baseline 21-IFNGS score 15.1 (IQR 8.8-22.4).",
    dose_range = "Anifrolumab 150 mg or 300 mg IV every 4 weeks for 48 weeks; placebo.",
    regions = "Global (Asia Pacific, Europe, Latin America, North America, rest of world).",
    ifngs_high_pct = 100,
    notes = "PK/PD modelling population: 646 IFNGS-high patients with baseline and >= 1 post-baseline 21-IFNGS measurement before discontinuation (and >= 1 quantifiable PK sample in the anifrolumab arms). 21-IFNGS sampled at baseline and weeks 12, 24, 36, 52; PK at pre-dose weeks 0, 12, 24, 36, 48, post-infusion weeks 0 and 48, and week 52 (Chia 2022 Methods and Results)."
  )

  ini({
    # ---- PK layer: Almquist 2022 SLE popPK model (Table 1), held fixed ----
    # Chia 2022 Methods ('Pharmacokinetic Measures and Modeling') uses the SLE
    # popPK model (refs 20-21; journal version Almquist 2022) for the
    # individual anifrolumab exposure; its structure is reproduced in the Chia
    # 2022 Supplementary Methods. Values are not re-estimated in Chia 2022.
    lcl <- fixed(log(0.193)); label("Linear clearance, IFNGS-high reference subject at 69.1 kg (L/day)") # Almquist 2022 Table 1: CL = 0.193 L/day
    lvc <- fixed(log(2.93)); label("Central volume of distribution at 69.1 kg (L)") # Almquist 2022 Table 1: Vc = 2.93 L
    lq <- fixed(log(0.937)); label("Inter-compartmental clearance (L/day)") # Almquist 2022 Table 1: Q = 0.937 L/day
    lvp <- fixed(log(3.30)); label("Peripheral volume of distribution (L)") # Almquist 2022 Table 1: Vp = 3.30 L
    lkss <- fixed(log(0.712)); label("Quasi-steady-state binding constant Kss (nmol/L)") # Almquist 2022 Table 1: Kss = 0.712 nmol/L
    lrbase_target <- fixed(log(0.0999)); label("Baseline total IFNAR1 concentration R0 (nmol/L)") # Almquist 2022 Table 1: R0 = 0.0999 nmol/L
    kdeg <- fixed(77.4); label("IFNAR1 degradation rate constant, equal to the complex internalisation rate kint (1/day)") # Almquist 2022 supplement appendix: kdeg = kint = 77.4 1/day, fixed
    e_ifngslow_cl <- fixed(0.793); label("Multiplicative factor on CL for IFNGS-low subjects (unitless)") # Almquist 2022 Table 1: F_IFNGS-low = 0.793
    e_wt_cl <- fixed(0.601); label("Power exponent of (WT/69.1) on CL (unitless)") # Almquist 2022 Table 1: BW on CL = 0.601
    e_wt_vc <- fixed(0.764); label("Power exponent of (WT/69.1) on Vc (unitless)") # Almquist 2022 Table 1: BW on Vc = 0.764
    tmax <- fixed(-0.155); label("Maximal change in log(CL) over time (unitless)") # Almquist 2022 Table 1: Tmax = -0.155
    tc50 <- fixed(380); label("Time to half-maximal change in log(CL) (day)") # Almquist 2022 Table 1: TC50 = 380 days

    # ---- PD layer: indirect response, inhibition of 21-IFNGS production ----
    limax <- log(0.94); label("Maximum fractional inhibition of 21-IFNGS production (fraction)") # Chia 2022 Table 2: Imax = 0.94 (SE 0.00355)
    lic50 <- log(6.56); label("Free anifrolumab concentration producing half-maximal inhibition (nmol/L)") # Chia 2022 Table 2: IC50 = 6.56 nM (SE 0.90)
    lrbase_ifngs <- log(13.1); label("Baseline 21-IFNGS fold change GS0 = kin/kout (unitless)") # Chia 2022 Table 2: GS0 = 13.1 (SE 0.395)
    lkout <- log(0.746); label("First-order elimination rate constant of the 21-IFNGS (1/day)") # Chia 2022 Table 2: kout = 0.746 1/d (SE 0.479)

    # ---- IIV ----
    # PK layer (Almquist 2022 Table 1, fixed). etatmax is additive on tmax.
    etalcl ~ fixed(0.109) # Almquist 2022 Table 1: omega^2 CL = 0.109
    etalvc ~ fixed(0.0723) # Almquist 2022 Table 1: omega^2 Vc = 0.0723
    etalrbase_target ~ fixed(0.0882) # Almquist 2022 Table 1: omega^2 R0 = 0.0882
    etatmax ~ fixed(0.146) # Almquist 2022 Table 1: omega^2 Tmax = 0.146 (additive)
    # PD layer (Chia 2022 Table 2), exponential.
    etalic50 ~ 2.80 # Chia 2022 Table 2: Var(eta IC50) = 2.80 (SE 0.381)
    etalrbase_ifngs ~ 0.466 # Chia 2022 Table 2: Var(eta GS0) = 0.466 (SE 0.0309)

    # ---- Residual error ----
    # PK layer (Almquist 2022 Table 1, fixed; additive SD 20.1 ng/mL = 0.0201 ug/mL)
    propSd <- fixed(0.305); label("Proportional residual error on anifrolumab concentration (fraction)") # Almquist 2022 Table 1: proportional SD = 0.305
    addSd <- fixed(0.0201); label("Additive residual error on anifrolumab concentration (ug/mL)") # Almquist 2022 Table 1: additive SD = 20.1 ng/mL
    # PD layer: sigma^2 = 0.182 on the log scale (log-axis GOF, Figure S9), SD = sqrt(0.182)
    expSd_ifngs <- 0.4266; label("Log-scale residual error SD on 21-IFNGS (unitless)") # Chia 2022 Table 2: sigma^2 = 0.182 (SE 0.00617); sqrt = 0.4266
  })

  model({
    # Anifrolumab molecular weight 148 kDa = 0.148 mg/nmol (Chia 2022 Results:
    # IC80 computed from IC50 'and the anifrolumab molecular weight of 148 kDa').
    mwdrug <- 0.148
    wtref <- 69.1 # kg; Almquist 2022 reference body weight

    # ---- PK (Almquist 2022; Chia 2022 Supplementary Methods) ----
    f_ifngs <- e_ifngslow_cl^(1 - BGENE21_HIGH)
    f_emp <- exp((tmax + etatmax) * t / (tc50 + t)) # time-varying CL factor
    cl <- exp(lcl + etalcl) * f_ifngs * (WT / wtref)^e_wt_cl * f_emp
    vc <- exp(lvc + etalvc) * (WT / wtref)^e_wt_vc
    q <- exp(lq)
    vp <- exp(lvp)
    kss <- exp(lkss)
    rbase_target <- exp(lrbase_target + etalrbase_target)
    kint <- kdeg

    cdrug_ugmL <- central / vc # free anifrolumab, ug/mL
    cdrug_nM <- cdrug_ugmL / mwdrug # free anifrolumab, nmol/L
    cperi_ugmL <- peripheral1 / vp
    crtot_nM <- total_target / vc # total IFNAR1, nmol/L

    # Supplementary Methods: [Ab.R] = Rtot * Ab / (Kss + Ab) and the QSS
    # partition denominator 1 + d[Ab.R]/dAb = 1 + Rtot * Kss / (Kss + Ab)^2
    complex_nM <- crtot_nM * cdrug_nM / (kss + cdrug_nM)
    qss_denom <- 1 + crtot_nM * kss / (kss + cdrug_nM)^2
    ab_total_loss <- cl * cdrug_ugmL +
      kint * complex_nM * vc * mwdrug +
      q * (cdrug_ugmL - cperi_ugmL)

    # ---- PD (Chia 2022 Supplementary Methods; Table 2) ----
    imax <- exp(limax)
    ic50 <- exp(lic50 + etalic50) # nmol/L
    rbase_ifngs <- exp(lrbase_ifngs + etalrbase_ifngs)
    kout <- exp(lkout)
    kin <- kout * rbase_ifngs # GS0 = kin / kout
    inh <- imax * cdrug_nM / (ic50 + cdrug_nM)

    # Supplementary Methods: dRtot/dt = ksyn - kdeg*Rtot - (kint - kdeg)*[Ab.R];
    # with kint = kdeg the complex term vanishes and ksyn = kdeg * R0.
    d/dt(central) <- -ab_total_loss / qss_denom
    d/dt(peripheral1) <- q * (cdrug_ugmL - cperi_ugmL)
    d/dt(total_target) <- kdeg * (rbase_target * vc - total_target)
    d/dt(ifngs) <- kin * (1 - inh) - kout * ifngs
    total_target(0) <- rbase_target * vc
    ifngs(0) <- rbase_ifngs

    # Percent neutralization of the 21-IFNGS relative to the individual baseline
    ifngs_neut <- 100 * (1 - ifngs / rbase_ifngs)

    Cc <- cdrug_ugmL
    Cc ~ add(addSd) + prop(propSd)
    ifngs ~ lnorm(expSd_ifngs)
  })
}
