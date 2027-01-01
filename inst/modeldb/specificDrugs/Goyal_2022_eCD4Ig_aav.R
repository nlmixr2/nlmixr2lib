Goyal_2022_eCD4Ig_aav <- function() {
  description <- paste(
    "Preclinical (rhesus macaque). Mechanistic model of AAV-mediated",
    "production of the HIV entry inhibitor eCD4Ig and its anti-drug-antibody",
    "(ADA) response, model MA1 of Goyal et al. (2022), fitted to serum eCD4Ig",
    "and ADA from 8 uninfected rhesus macaques given a single dose of",
    "2.5e13 AAV1 vectors encoding rhesus eCD4Ig (plus AAV-TPST2). Six ODE",
    "states: circulating AAV vectors 'vaav' (VAAV) transduce a constant pool",
    "of target muscle cells (TAAV = 3.7e12) at rate betaAAV to give transduced",
    "cells 'iaav' (IAAV), which produce eCD4Ig 'central' (Ab) at rate pAAV;",
    "AAV vectors are cleared at dAAV and transduced cells at deltaAAV plus",
    "NK-mediated deltaN*ENK. eCD4Ig distributes to tissue 'peripheral1' (At)",
    "and is cleared at cb and by ADA ('ada', Ad) at rate kbd saturating in the",
    "eCD4Ig concentration (b50). ADA ('ada') has basal production lambdad,",
    "clearance cd, a delayed (tau) saturating induction r(t)*Ab/(d50*fb+Ab)",
    "and a delayed saturating exhaustion s(t)*Ab/(e50*fb+Ab). NK-like immune",
    "cells 'nk' (ENK) have basal production lambdaN, clearance cN and a",
    "saturating expansion zeta*ENK*IAAV/(n50+IAAV). fb = 60*WT (mL) is the",
    "blood volume and Cc = Ab/fb the eCD4Ig concentration. Switches are",
    "r(t) = 0 for t < tau else rd and s(t) = 0 for t < tau else sd. Typical",
    "values only: parameters are the medians of the 8 individual fits",
    "(Supplementary Table S11); the paper tabulated no population random-effect",
    "SDs, so IIV and residual SDs are fixed(0). At steady state the eCD4Ig",
    "production rate pAAV*IAAV is the quantity the paper calls lambdaA",
    "(median ~1e4.8 ug/day).",
    sep = " "
  )

  reference <- paste(
    "Goyal A, Gardner M, Mayer BT, Jerome KR, Farzan M, Schiffer JT,",
    "Cardozo-Ojeda EF. Estimation of the in vivo neutralization potency of",
    "eCD4Ig and conditions for AAV-mediated production for SHIV long-term",
    "remission. Sci Adv. 2022;8(2):eabj5666. doi:10.1126/sciadv.abj5666.",
    "Structure and fixed constants: Methods 'PK model of eCD4Ig and ADA",
    "response from eCD4Ig administration in the form of AAV vector' and",
    "Supplementary Table S10 (model MA1). Estimated parameters: medians of",
    "Supplementary Table S11 (8 individual fits).",
    sep = " "
  )

  vignette <- "Goyal_2022_eCD4Ig_shiv_remission"

  paper_specific_compartments <- c("vaav", "iaav", "ada", "nk")

  paper_specific_parameters <- c(
    "prod_ecd4ig",
    "kexhaustion_ada",
    "cells50_nk_expansion",
    "cells_target_muscle",
    "VAAV0"
  )

  units <- list(
    time = "day",
    dosing = "no infusion; AAV given as the vaav initial condition (2.5e13 vectors)",
    concentration = paste(
      "ug/mL for eCD4Ig Cc = central/fb (observed as log10); ELISA absorbance",
      "for ADA (observed as log10); vector copies for vaav; cells for iaav, nk"
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight, used only to set blood volume fb = 60 * WT (mL)",
      units = "kg",
      source_name = "W",
      type = "continuous",
      notes = "Rhesus macaques; the authors assumed W = 8 kg for all animals (Table S10)."
    )
  )

  compartmentData <- list(
    vaav = list(analyte = "AAV1-eCD4Ig vectors", units = "vector copies", specimen = "serum", verified = TRUE),
    iaav = list(analyte = "AAV-transduced muscle cells", units = "cells", specimen = "tissue", verified = TRUE),
    central = list(analyte = "eCD4Ig (blood)", units = "ug", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "eCD4Ig (tissue)", units = "ug", specimen = "tissue", verified = TRUE),
    ada = list(analyte = "anti-eCD4Ig drug antibody", units = "ELISA absorbance", specimen = "serum", verified = TRUE),
    nk = list(analyte = "NK-like immune effector cells", units = "cells", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "rhesus macaque (Macaca mulatta)",
    n_subjects = 8L,
    disease_state = "uninfected (healthy)",
    dose_range = "single dose of 2.5e13 AAV1 vectors encoding rhesus eCD4Ig (with 0.5e13 AAV-TPST2)",
    notes = paste(
      "Serum eCD4Ig and ADA sampled biweekly to week 52. AAV produces the",
      "rhesus version of eCD4Ig, whereas the infusion cohorts (model M9) used",
      "human-based eCD4Ig."
    )
  )

  ini({
    # --- Estimated parameters: medians of the 8 fits (Table S11) ---
    k12 <- fixed(156.3)
    label("Blood-to-tissue transfer rate kbt (1/day)") # Table S11 median: kbt = 156.3
    km_ada_elimination <- fixed(1.6)
    label("eCD4Ig concentration for half-maximal ADA-mediated clearance b50 (ug/mL)") # Table S11 median: b50 = 1.6
    kprod_ada_max <- fixed(311.15)
    label("Maximum ADA production rate rd (not stated)") # Table S11 median: rd = 311.15
    kprod_ada_baseline <- fixed(9.1)
    label("Basal ADA production rate lambdad (not stated)") # Table S11 median: lambda_d = 9.1
    tlag_ada <- fixed(17.3)
    label("Delay before ADA induction/exhaustion tau (day)") # Table S11 median: tau = 17.3
    ec50_ada_feedback <- fixed(33.55)
    label("eCD4Ig concentration for half-maximal ADA-production feedback d50 (ug/mL)") # Table S11 median: d50 = 33.55
    kinfect_aav <- fixed(0.295e-24)
    label("AAV transduction rate betaAAV (not stated)") # Table S11 median: beta_AAV = 0.295e-24
    kkill_transduced_nk <- fixed(0.21)
    label("NK-mediated transduced-cell death rate deltaN (1/cell/day)") # Table S11 median: delta_N = 0.21
    prod_ecd4ig <- fixed(14.3e3)
    label("eCD4Ig production rate per transduced cell pAAV (ug/cell/day)") # Table S11 median: p_AAV = 14.3e3
    kexhaustion_ada <- fixed(117.65)
    label("Maximum ADA exhaustion rate sd (not stated)") # Table S11 median: s_d = 117.65
    ec50_ada_exhaustion <- fixed(1.5e-6)
    label("eCD4Ig concentration for half-maximal ADA exhaustion e50 (ug/mL)") # Table S11 median: e_50 = 1.5e-6
    kgrow_nk <- fixed(0.475)
    label("NK expansion rate zeta (1/cell/day)") # Table S11 median: zeta = 0.475
    cells50_nk_expansion <- fixed(150)
    label("Transduced-cell level for half-maximal NK expansion n50 (cells)") # Table S11 median: n_50 = 1.5e2

    # --- Per-animal-constant estimates (effectively fixed in the fit) ---
    k21 <- fixed(0.37)
    label("Tissue-to-blood transfer rate ktb (1/day)") # Table S11: ktb = 0.37 (all animals)
    kel_ada_mediated <- fixed(0.07)
    label("Maximum ADA-mediated eCD4Ig clearance rate kbd (1/day)") # Table S11: kbd = 0.07 (all animals)

    # --- Fixed constants (Table S10 / S11 captions) ---
    kel <- fixed(0.37)
    label("eCD4Ig blood clearance rate cb (1/day)") # Table S11 caption: c_b = 0.37 (fixed from step 1)
    kel_ada <- fixed(0.0495)
    label("ADA clearance rate cd (1/day)") # Table S11 caption: c_d = 0.0495 (fixed)
    kel_aav_vector <- fixed(8.28)
    label("AAV vector clearance rate dAAV (1/day)") # Table S10: d_AAV = 24 * 0.69/2 = 8.28 (2 h half-life)
    kdeath_transduced <- fixed(0.0003)
    label("Transduced-cell natural death rate deltaAAV (1/day)") # Table S10: delta_AAV = 0.0003 (~10 y)
    kprod_nk <- fixed(0.0001)
    label("Basal NK-cell production rate lambdaN (cells/day)") # Table S10: lambda_N = 0.0001
    kdeath_nk <- fixed(0.04929)
    label("NK-cell clearance rate cN (1/day)") # Table S10: c_N = 0.69/14 = 0.04929 (14 d half-life)
    cells_target_muscle <- fixed(3.7e12)
    label("Constant target muscle-cell pool TAAV (cells)") # Table S10: T_AAV = 3.7e12
    VAAV0 <- fixed(2.5e13)
    label("Administered AAV vector dose VAAV(0) (not stated)") # Table S10: V_AAV(0) = 2.5e13

    addSd_log10_Cc <- fixed(0)
    label("Additive residual SD on log10 eCD4Ig; not reported (log10 ug/mL)")
    addSd_log10_ada <- fixed(0)
    label("Additive residual SD on log10 ADA; not reported (not stated)")
  })

  model({
    fb <- 60 * WT

    rt <- kprod_ada_max * (t >= tlag_ada)
    st <- kexhaustion_ada * (t >= tlag_ada)

    d/dt(vaav) <- -kinfect_aav * vaav * cells_target_muscle - kel_aav_vector * vaav
    d/dt(iaav) <- kinfect_aav * vaav * cells_target_muscle - kdeath_transduced * iaav - kkill_transduced_nk * nk * iaav
    d/dt(central) <- prod_ecd4ig * iaav - k12 * central + k21 * peripheral1 -
      kel_ada_mediated * central * ada / (1 + central / (km_ada_elimination * fb)) -
      kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(ada) <- kprod_ada_baseline + rt * central / (ec50_ada_feedback * fb + central) -
      st * central / (ec50_ada_exhaustion * fb + central) - kel_ada * ada
    d/dt(nk) <- kprod_nk + kgrow_nk * nk * iaav / (cells50_nk_expansion + iaav) - kdeath_nk * nk

    vaav(0) <- VAAV0
    iaav(0) <- 0
    ada(0) <- kprod_ada_baseline / kel_ada # Ad(0) = lambda_d / c_d
    nk(0) <- kprod_nk / kdeath_nk # ENK(0) = lambda_N / c_N

    Cc <- central / fb
    lambdaA <- prod_ecd4ig * iaav # instantaneous eCD4Ig production rate (ug/day)

    log10_Cc <- log10(Cc)
    log10_ada <- log10(ada)
    log10_Cc ~ add(addSd_log10_Cc)
    log10_ada ~ add(addSd_log10_ada)
  })
}
