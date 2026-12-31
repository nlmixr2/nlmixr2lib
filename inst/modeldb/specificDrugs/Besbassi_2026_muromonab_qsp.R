# PK-driven quantitative systems pharmacology (QSP) model of cytokine
# release syndrome (CRS) across T cell-activating therapies, published by
# Besbassi 2026 (CPT Pharmacometrics Syst Pharmacol, doi:10.1002/psp4.70376).
#
# A single LOCKED 17-parameter downstream cytokine-amplification network
# (macrophage-gated STAT3 IL-6 positive feedback) is applied to three
# mechanistically distinct T cell engagers; only the drug-specific PK and
# T cell activation parameters differ between drugs (Table 1). This file
# carries MUROMONAB-CD3 (dev code OKT3, an anti-CD3 monoclonal antibody;
# the BLIND, held-out validation case excluded from all calibration). Its
# siblings Besbassi_2026_blinatumomab_qsp.R (calibration agent) and
# Besbassi_2026_theralizumab_qsp.R (TGN1412, development case) carry the
# same locked network with their own drug-specific parameters. All three
# point at one vignette.
#
# SOURCES. Drug-specific PK + T cell parameters: main-text Table 1. The 17
# locked cytokine-network parameters: Table S9. Fixed structural constants
# and cytokine baselines: Table S10. The complete 11-state ODE system
# (10 dynamical states; the 11th, cumulative IL-6, is a diagnostic output
# that enters no right-hand side and is omitted) is in Supplement S1.4,
# recovered via pdftotext -layout because the JATS converter dropped the
# equation images. Equation numbers S3-S18 below cite that section.
#
# Deterministic: the base model has no IIV and no residual error (the paper
# reports point predictions; its illustrative virtual populations add
# log-normal IIV only, reproduced in the vignette). All parameters are
# therefore wrapped in fixed().

Besbassi_2026_muromonab_qsp <- function() {
  description <- "QSP. PK-driven cytokine release syndrome (CRS) model for muromonab-CD3 (development code OKT3, an anti-CD3 monoclonal antibody) used to treat transplant rejection; the BLIND, held-out validation case of Besbassi 2026 (excluded from the calibration objective and all parameter selection). Ten ODE states: drug (one-compartment PK), four T cell activation states (resting, activated, cytokine-producing, exhausted), and five cytokines (IFN-gamma, TNF-alpha, IL-6, IL-1beta, IL-10). The anti-CD3 mechanism is encoded as polyclonal activation capped by rapid activation-induced cell death (high exhaustion kexhaust = 0.08 1/h, low Tact,max = 5000 cells/uL), which gives a peak-and-decline cytokine profile and moderate (Grade 2) CRS. The 17 downstream cytokine-network parameters are locked (identical across all three drug classes); only the PK and T cell activation parameters are OKT3-specific. Deterministic (no IIV, no residual error)."
  reference <- paste(
    "Besbassi H (2026).",
    "A PK-Driven Quantitative Systems Pharmacology Model Predicts",
    "Cytokine Release Syndrome Severity Across T Cell-Activating Therapies",
    "via a Locked Cytokine Amplification Network.",
    "CPT Pharmacometrics Syst Pharmacol.",
    "doi:10.1002/psp4.70376.",
    "Drug-specific parameters from Table 1; locked cytokine-network",
    "parameters from Table S9; fixed constants and cytokine baselines",
    "from Table S10; full ODE system from Supplementary Methods S1.4.",
    sep = " "
  )
  vignette <- "Besbassi_2026_cytokine_release_syndrome"

  paper_specific_parameters <- c(
    "kmacrecruit",
    "lec50act",
    "lec50mac",
    "lic50il10",
    "lkdeathact",
    "lkdeathcyt",
    "lkdeathexh",
    "lkdegifng",
    "lkdegil10",
    "lkdegil1b",
    "lkdegil6",
    "lkdegtnf",
    "lk_tcell_activated_tcell_producing",
    "lkexhaust",
    "lkmrecruit",
    "lkprodifng",
    "lkprodil10mac",
    "lkprodil1bmac",
    "lkprodil6mac",
    "lkprodtnf",
    "lkprolif",
    "lkturn",
    "lmacpool",
    "ltactmax",
    "ltrestss",
    "f_il6_prod_tcell"
  )
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "nM (drug Cc); pg/mL (cytokines); cells/uL (T cell states)"
  )
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "muromonab-CD3 (OKT3)", units = "mg", specimen = "plasma", verified = TRUE),
    tcell_resting = list(analyte = "resting T cells", units = "cells/uL", specimen = "whole blood", verified = TRUE),
    tcell_activated = list(
      analyte = "activated T cells",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    tcell_producing = list(
      analyte = "cytokine-producing T cells",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    tcell_exhausted = list(
      analyte = "exhausted T cells",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    ifng = list(analyte = "interferon gamma", units = "pg/mL", specimen = "plasma", verified = TRUE),
    tnf = list(analyte = "tumour necrosis factor alpha", units = "pg/mL", specimen = "plasma", verified = TRUE),
    il6 = list(analyte = "interleukin-6", units = "pg/mL", specimen = "plasma", verified = TRUE),
    il1b = list(analyte = "interleukin-1beta", units = "pg/mL", specimen = "plasma", verified = TRUE),
    il10 = list(analyte = "interleukin-10", units = "pg/mL", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 35L,
    disease_state = "transplant recipients receiving anti-CD3 OKT3 (first-dose systemic reaction / CRS in almost all recipients)",
    dose_range = "5 mg IV bolus (OKT3 clinical dose); plateau dose-response explored over 0.5-20 mg",
    notes = paste(
      "Mechanistic proof-of-concept QSP model, not a population fit. OKT3 was",
      "the blind, held-out validation: excluded from the calibration objective",
      "and from all parameter-selection steps, then tested unchanged on the",
      "network locked from blinatumomab and TGN1412. OKT3 clinical studies did",
      "not measure IL-6, so predicted peak IL-6 (671 pg/mL) was compared with",
      "an author-defined moderate-CRS band of 200-2000 pg/mL; predicted peak",
      "TNF-alpha (174 pg/mL) lies within the measured first-dose range",
      "(90-3300 pg/mL, n = 35 patients). OKT3 half-life ~18 h (Hooks);",
      "CL = 0.02 L/h is a known simplification, Vcentral = 3.5 L a",
      "one-compartment approximation (Table 1 footnote e). CRS is driven by",
      "AICD kinetics (rapid loss of circulating CD3+ T cells, Abramowicz).",
      sep = " "
    )
  )

  paper_specific_compartments <- c("tcell_resting", "tcell_activated", "tcell_producing", "tcell_exhausted")

  ini({
    # ---------------------------------------------------------------
    # Drug-specific PK (Table 1, column 'OKT3'; footnote e).
    # The state `central` is drug MASS in mg; Cc converts to nM in
    # model() using the molecular weight, so the Hill EC50,act (nM) and
    # the PK are dimensionally consistent.
    # ---------------------------------------------------------------
    lcl <- fixed(log(0.02))
    label("Clearance (L/h)") # Table 1, CL OKT3 = 0.02 L/h (simplification; t1/2 ~18 h, Hooks)
    lvc <- fixed(log(3.5))
    label("Central volume of distribution (L)") # Table 1, Vcentral = 3.5 L
    lmw <- fixed(log(150000))
    label("Molecular weight, for mg->nM conversion of Cc (Da)") # Table 1, MW OKT3 = 150,000 Da

    # ---------------------------------------------------------------
    # Drug-specific T cell activation parameters (Table 1, 'OKT3').
    # ---------------------------------------------------------------
    lec50act <- fixed(log(2.0))
    label("Drug concentration for half-maximal T cell activation, EC50,act (nM)") # Table 1, EC50,act = 2.0 nM
    hill <- fixed(1.5)
    label("Hill coefficient of the T cell activation function, nH (unitless)") # Table 1, nH = 1.5
    lkact <- fixed(log(0.30))
    label("Resting -> activated T cell activation rate constant, kact (1/h)") # Table 1, kact = 0.30 1/h
    lkprolif <- fixed(log(0.03))
    label("Activated T cell proliferation rate constant, kprolif (1/h)") # Table 1, kprolif = 0.03 1/h
    lkexhaust <- fixed(log(0.08))
    label("Cytokine-producing -> exhausted (AICD) rate constant, kexhaust (1/h)") # Table 1, kexhaust = 0.08 1/h (AICD; rapid CD3+ T cell loss, Abramowicz)
    lk_tcell_activated_tcell_producing <- fixed(log(0.06))
    label("Activated -> cytokine-producing differentiation rate constant, kdiff (1/h)") # Table 1, kdiff = 0.06 1/h
    ltactmax <- fixed(log(5000))
    label("Logistic ceiling on activated T cells, Tact,max (cells/uL)") # Table 1, Tact,max = 5000 cells/uL

    # ---------------------------------------------------------------
    # LOCKED 17-parameter cytokine network (Table S9; identical across
    # all three drugs). The 5 calibrated parameters are marked [calib]
    # (kfb, macpool, kprodil6mac, kdegil6, ec50mac); the other 12 were
    # fixed a priori from the literature (Table S9 footnotes).
    # ---------------------------------------------------------------
    lkprodifng <- fixed(log(0.30))
    label("IFN-gamma production rate constant from cytokine-producing T cells (pg*uL/(mL*h*cells))") # Table S9, k_prod,IFNg = 0.30
    lkprodtnf <- fixed(log(0.15))
    label("TNF-alpha production rate constant, macrophage and T cell source (pg*uL/(mL*h*cells))") # Table S9, k_prod,TNFa = 0.15
    lkprodil6mac <- fixed(log(0.108))
    label("Macrophage IL-6 production rate constant [calib] (pg*uL/(mL*h*cells))") # Table S9, k_prod,IL6,mac = 0.108
    lmacpool <- fixed(log(465))
    label("Baseline macrophage pool size [calib] (cells/uL)") # Table S9, mac_pool = 465
    lksyn_il6_feedback <- fixed(log(0.528))
    label("IL-6 STAT3 positive-feedback gain [calib] (1/h)") # Table S9, k_fb = 0.528
    lkm_il6_feedback <- fixed(log(50))
    label("IL-6 feedback half-saturation constant, Km,fb (pg/mL)") # Table S9, Km,fb = 50
    lec50mac <- fixed(log(48.6))
    label("Macrophage activation EC50 on (IFN-gamma + TNF-alpha) [calib] (pg/mL)") # Table S9, EC50,mac = 48.6
    lkdegil6 <- fixed(log(0.519))
    label("IL-6 degradation rate constant [calib] (1/h)") # Table S9, k_deg,IL6 = 0.519
    lkdegtnf <- fixed(log(0.70))
    label("TNF-alpha degradation rate constant (1/h)") # Table S9, k_deg,TNFa = 0.70
    lkdegifng <- fixed(log(0.30))
    label("IFN-gamma degradation rate constant (1/h)") # Table S9, k_deg,IFNg = 0.30
    lkdegil1b <- fixed(log(0.40))
    label("IL-1beta degradation rate constant (1/h)") # Table S9, k_deg,IL1b = 0.40
    lkdegil10 <- fixed(log(0.35))
    label("IL-10 degradation rate constant (1/h)") # Table S9, k_deg,IL10 = 0.35
    lic50il10 <- fixed(log(50))
    label("IL-10 anti-inflammatory suppression IC50 (pg/mL)") # Table S9, IC50,IL10 = 50
    lkprodil1bmac <- fixed(log(0.002))
    label("Macrophage IL-1beta production rate constant (pg*uL/(mL*h*cells))") # Table S9, k_prod,IL1b,mac = 0.002
    lkprodil10mac <- fixed(log(0.01))
    label("Macrophage IL-10 production rate constant (pg*uL/(mL*h*cells))") # Table S9, k_prod,IL10,mac = 0.01
    kmacrecruit <- fixed(5.0)
    label("Macrophage recruitment gain on (IFN-gamma + TNF-alpha), k_mac,recruit (unitless)") # Table S9, k_mac,recruit = 5.0
    lkmrecruit <- fixed(log(1000))
    label("Macrophage recruitment half-saturation constant, Km,recruit (pg/mL)") # Table S9, Km,recruit = 1000

    # ---------------------------------------------------------------
    # Fixed structural constants shared across all drugs (Table S10),
    # and the cytokine physiological baselines (which are also the
    # homeostatic source levels and, for IL-6, the feedback threshold).
    # ---------------------------------------------------------------
    lkdeathact <- fixed(log(0.010))
    label("Activated T cell turnover rate constant, kdeath,act (1/h)") # Table S10, k_death,act = 0.010
    lkdeathcyt <- fixed(log(0.008))
    label("Cytokine-producing T cell turnover rate constant, kdeath,cyt (1/h)") # Table S10, k_death,cyt = 0.008
    lkdeathexh <- fixed(log(0.002))
    label("Exhausted T cell clearance rate constant, kdeath,exh (1/h)") # Table S10, k_death,exh = 0.002
    lkturn <- fixed(log(0.001))
    label("Resting T cell homeostatic turnover rate constant, kturn (1/h)") # Table S10, k_turn = 0.001
    ltrestss <- fixed(log(1000))
    label("Resting T cell homeostatic set point, Trest,ss (cells/uL)") # Table S10, Trest,ss = 1000
    f_il6_prod_tcell <- fixed(0.10)
    label("T cell share of IL-6 production, phi_T (fraction)") # Table S10, phi_T = 0.10
    bl_ifng <- fixed(0.5)
    label("Baseline IFN-gamma concentration (pg/mL)") # Table S10, [IFNg]0 = 0.5
    bl_tnf <- fixed(1.0)
    label("Baseline TNF-alpha concentration (pg/mL)") # Table S10, [TNFa]0 = 1.0
    bl_il6 <- fixed(2.0)
    label("Baseline IL-6 concentration; also the STAT3 feedback threshold (pg/mL)") # Table S10, [IL6]0 = 2.0
    bl_il1b <- fixed(0.5)
    label("Baseline IL-1beta concentration (pg/mL)") # Table S10, [IL1b]0 = 0.5
    bl_il10 <- fixed(2.0)
    label("Baseline IL-10 concentration (pg/mL)") # Table S10, [IL10]0 = 2.0
  })

  model({
    # ---- back-transform ----
    cl <- exp(lcl)
    vc <- exp(lvc)
    mw <- exp(lmw)
    ec50act <- exp(lec50act)
    kact <- exp(lkact)
    kprolif <- exp(lkprolif)
    kexhaust <- exp(lkexhaust)
    k_tcell_activated_tcell_producing <- exp(lk_tcell_activated_tcell_producing)
    tactmax <- exp(ltactmax)
    kprodifng <- exp(lkprodifng)
    kprodtnf <- exp(lkprodtnf)
    kprodil6mac <- exp(lkprodil6mac)
    macpool <- exp(lmacpool)
    ksyn_il6_feedback <- exp(lksyn_il6_feedback)
    km_il6_feedback <- exp(lkm_il6_feedback)
    ec50mac <- exp(lec50mac)
    kdegil6 <- exp(lkdegil6)
    kdegtnf <- exp(lkdegtnf)
    kdegifng <- exp(lkdegifng)
    kdegil1b <- exp(lkdegil1b)
    kdegil10 <- exp(lkdegil10)
    ic50il10 <- exp(lic50il10)
    kprodil1bmac <- exp(lkprodil1bmac)
    kprodil10mac <- exp(lkprodil10mac)
    kmrecruit <- exp(lkmrecruit)
    kdeathact <- exp(lkdeathact)
    kdeathcyt <- exp(lkdeathcyt)
    kdeathexh <- exp(lkdeathexh)
    kturn <- exp(lkturn)
    trestss <- exp(ltrestss)

    # ---- micro-constants ----
    kel <- cl / vc

    # ---- initial conditions (Supplement S1.4.7) ----
    # Resting T cells start at the homeostatic set point; the other three
    # T cell states start empty; each cytokine starts at its physiological
    # baseline, which makes all cytokine time-derivatives (except IL-10;
    # see below) vanish at t = 0. The drug compartment starts empty and is
    # dosed from the event table.
    tcell_resting(0) <- trestss
    tcell_activated(0) <- 0
    tcell_producing(0) <- 0
    tcell_exhausted(0) <- 0
    ifng(0) <- bl_ifng
    tnf(0) <- bl_tnf
    il6(0) <- bl_il6
    il1b(0) <- bl_il1b
    il10(0) <- bl_il10

    # ---- drug concentration (nM): state is mass (mg); 1e6/mw converts
    # mg/L to nM for the molecular weight in Da. ----
    Cc <- central / vc * 1e6 / mw

    # ---- auxiliary functions (Supplement S1.4.2) ----
    # Eq. S3: T cell activation Hill function.
    fact <- Cc^hill / (ec50act^hill + Cc^hill)
    # Eq. S4: macrophage activation fraction, driven by IFN-gamma + TNF-alpha.
    fmac <- (ifng + tnf) / (ec50mac + ifng + tnf)
    # Eq. S5: baseline-subtracted macrophage drive (zero at cytokine baseline),
    # so macrophage-derived production is net of the resting level.
    fmac0 <- (bl_ifng + bl_tnf) / (ec50mac + bl_ifng + bl_tnf)
    dmac <- max(fmac - fmac0, 0)
    # Eq. S6: effective macrophage pool with IFN-gamma/TNF-alpha recruitment.
    macpool_eff <- macpool * (1 + kmacrecruit * (ifng + tnf) / (kmrecruit + ifng + tnf))
    # Eq. S7: IL-10 anti-inflammatory suppression of pro-inflammatory production.
    fil10 <- 1 / (1 + il10 / ic50il10)
    # Eq. S18: macrophage-gated IL-6 STAT3 positive-feedback term. The
    # max() keeps feedback off below the IL-6 baseline threshold; the gate
    # is the RAW fmac (not dmac), per S1.4.5.
    jfeedback <- ksyn_il6_feedback * max(il6 - bl_il6, 0) * (il6 / (km_il6_feedback + il6)) * fmac

    # ---- drug PK (Supplement S1.4.3, Eq. S8) ----
    d/dt(central) <- -kel * central

    # ---- T cell state dynamics (Supplement S1.4.4, Eqs. S9-S12) ----
    d/dt(tcell_resting) <- kturn * (trestss - tcell_resting) -
      kact * fact * tcell_resting
    d/dt(tcell_activated) <- kact * fact * tcell_resting +
      kprolif * tcell_activated * max(1 - tcell_activated / tactmax, 0) -
      k_tcell_activated_tcell_producing * tcell_activated - kdeathact * tcell_activated
    d/dt(tcell_producing) <- k_tcell_activated_tcell_producing * tcell_activated -
      kexhaust * tcell_producing - kdeathcyt * tcell_producing
    d/dt(tcell_exhausted) <- kexhaust * tcell_producing -
      kdeathexh * tcell_exhausted

    # ---- cytokine network (Supplement S1.4.5, Eqs. S13-S17) ----
    # Each cytokine carries a homeostatic source kdeg,X * baseline. The
    # macrophage-derived terms of IFN-gamma, TNF-alpha, IL-6 and IL-1beta
    # use the baseline-subtracted dmac and the IL-10 brake fil10; IL-10
    # itself uses the RAW fmac and no fil10 (it is the anti-inflammatory
    # counter-regulator), so IL-10 is not exactly at steady state at t = 0
    # (a small upward drift), exactly as the printed equations specify.
    d/dt(ifng) <- kdegifng * bl_ifng +
      kprodifng * tcell_producing * fil10 - kdegifng * ifng
    d/dt(tnf) <- kdegtnf * bl_tnf +
      kprodtnf * tcell_producing * fil10 +
      kprodtnf * dmac * macpool_eff * fil10 - kdegtnf * tnf
    d/dt(il6) <- kdegil6 * bl_il6 +
      kprodil6mac * dmac * macpool_eff * fil10 +
      f_il6_prod_tcell * kprodil6mac * tcell_producing * fil10 +
      jfeedback - kdegil6 * il6
    d/dt(il1b) <- kdegil1b * bl_il1b +
      kprodil1bmac * dmac * macpool_eff * fil10 - kdegil1b * il1b
    d/dt(il10) <- kdegil10 * bl_il10 +
      kprodil10mac * fmac * macpool_eff - kdegil10 * il10
  })
}
