Sharan_2014_sunitinib_mouse_qsp <- function() {
  description <- "QSP (preclinical, mouse; deterministic typical-value model). Systems-pharmacology model of circulating angiogenic factors (CAF) after sunitinib: oral one-compartment sunitinib PK (fixed from rat) drives a competitive-binding / Hill inhibition of VEGF-induced VEGFR2 activation (Sv); a five-step Ras-Raf-MEK-ERK-nucleus signal-transduction cascade with two fixed time delays feeds a transcriptional angiogenic signal (ANG); the relative drop in ANG (feedback FB) stimulates host + tumour production of VEGF and PlGF and inhibits sVEGFR2 through indirect-response turnover with a shared Hill coefficient. A linearised Simeoni tumour-growth model (one proliferating pool plus three damaged-cell transit compartments, antiangiogenic growth suppression proportional to FB and a saturable cytotoxic kill) makes tumour size, which scales the tumour VEGF/PlGF/sVEGFR2 production rate. Set tumorOn = 0 to reproduce the non-tumour-bearing host-only fit (Figure 2); tumorOn = 1 adds the A431 xenograft tumour contribution (Figure 3). Equations and parameters follow the authors' published ADAPT and Berkeley Madonna code (Supplementary Information II)."
  reference <- "Sharan S, Woo S. Quantitative insight in utilizing circulating angiogenic factors as biomarkers for antiangiogenic therapy: systems pharmacology approach. CPT Pharmacometrics Syst Pharmacol. 2014;3(11):e139. doi:10.1038/psp.2014.36. PMCID PMC4474166. Parameter values: Table 1 (biomarker and tumour-growth PD) and Supplementary Table S2 (rat PK); structure and fixed constants follow the authors' ADAPT / Berkeley Madonna code (Supplementary Information II)."
  vignette <- "Sharan_2014_sunitinib_angiogenic_factors"

  # Paper-mechanistic states that are not canonical compartments: the
  # normalized Ras/Raf-1/MEK/ERK/nucleus signal-transduction cascade, the
  # transcriptional angiogenic signal, placental growth factor (total plasma),
  # and the host-only split of each circulating angiogenic factor (the tumour
  # contribution is derived as total - host). vegf, svegfr2, cycling_cells and
  # damaged_cells1..3 are canonical.
  paper_specific_compartments <- c(
    "ras",
    "raf1",
    "mek",
    "erk",
    "nuc",
    "ang",
    "plgf",
    "vegf_host",
    "plgf_host",
    "svegfr2_host"
  )

  paper_specific_parameters <- c(
    "lemaxVegf",
    "lkdVegf",
    "lkoutPlgf",
    "lkoutSvegfr2",
    "lkoutVegf",
    "lplgf0",
    "lplgfTmTlast",
    "lsvegfr20",
    "lsvegfr2TmTlast",
    "lvegf0",
    "lvegfTmTlast",
    "lwTlast",
    "tumorOn"
  )
  units <- list(
    time = "day",
    dosing = "mg/kg",
    concentration = "pg/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "sunitinib", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sunitinib", units = "mg/kg", specimen = "plasma", verified = TRUE),
    ras = list(
      analyte = "normalized active Ras signal",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    raf1 = list(
      analyte = "normalized active Raf-1 signal",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    mek = list(
      analyte = "normalized active MEK signal",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    erk = list(
      analyte = "normalized active ERK signal",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    nuc = list(
      analyte = "normalized nuclear signal",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    ang = list(
      analyte = "transcriptional angiogenic signal",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    cycling_cells = list(analyte = "proliferating tumour cells", units = "mm^3", specimen = "tumor", verified = TRUE),
    damaged_cells1 = list(
      analyte = "damaged tumour cells (transit 1)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "damaged tumour cells (transit 2)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "damaged tumour cells (transit 3)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    ),
    vegf = list(analyte = "total plasma VEGF", units = "pg/mL", specimen = "plasma", verified = TRUE),
    vegf_host = list(analyte = "host-derived plasma VEGF", units = "pg/mL", specimen = "plasma", verified = TRUE),
    plgf = list(analyte = "total plasma PlGF", units = "pg/mL", specimen = "plasma", verified = TRUE),
    plgf_host = list(analyte = "host-derived plasma PlGF", units = "pg/mL", specimen = "plasma", verified = TRUE),
    svegfr2 = list(analyte = "total plasma sVEGFR2", units = "ng/mL", specimen = "plasma", verified = TRUE),
    svegfr2_host = list(analyte = "host-derived plasma sVEGFR2", units = "ng/mL", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "mouse",
    n_subjects = NA_integer_,
    disease_state = "Non-tumour-bearing mice (host-derived CAF) and A431 epidermoid-carcinoma xenograft mice (tumour + host CAF); literature-digitised data (Ebos 2007)",
    dose_range = "Sunitinib 7.5-120 mg/kg/day PO (biomarker experiments); 20-80 mg/kg/day PO (A431 xenograft tumour growth)",
    notes = "Deterministic typical-value systems model fitted to mean literature data; no between-subject variability was estimated (the %CV in Table 1 are estimation precision, not IIV). Preclinical sunitinib PK was fixed from a one-compartment oral rat model (Supplementary Table S2). The drug concentration driving signalling and tumour kill is the total (not protein-binding-corrected) mouse plasma concentration. tumorOn is a structural switch: 0 = non-tumour-bearing host-only model (Figure 2), 1 = A431 xenograft model (Figure 3)."
  )

  ini({
    # ---- Structural switch -------------------------------------------------
    tumorOn <- fixed(1)
    label("Tumour-contribution switch: 1 = xenograft, 0 = non-tumour-bearing (unitless)") # Methods: non-tumour-bearing fit sets tumour contribution to zero

    # ---- Sunitinib PK (rat, fixed; Supplementary Table S2) -----------------
    lka <- fixed(log(7.58)); label("Sunitinib absorption rate constant ka (1/day)") # Suppl. Table S2: ka = 7.58 1/day; ADAPT code ka = 7.58166192
    lkel <- fixed(log(2.11)); label("Sunitinib elimination rate constant ke (1/day)") # Suppl. Table S2: ke = 2.11 1/day; ADAPT code ke = 2.115665232
    lvc <- fixed(log(7.49)); label("Sunitinib apparent volume of distribution V/F (L/kg)") # Suppl. Table S2: V/F = 7.49 L/kg; ADAPT code V_F = 7497.18 mL/kg

    # ---- Ligand-receptor interaction and anti-VEGF signal (Table 1) --------
    lemaxVegf <- fixed(log(445.6)); label("Maximum VEGFR activation capacity Emax_VEGF (unitless)") # Table 1: Emax_VEGF = 445.6
    lkdVegf <- fixed(log(131)); label("VEGF-VEGFR affinity constant Kd_VEGF (pg/mL)") # Table 1: Kd_VEGF = 131 pg/mL
    lic50 <- fixed(log(2.065)); label("Sunitinib concentration for 50% VEGFR-signal inhibition IC50 (ug/mL)") # Table 1: IC50 = 2.065 ug/mL
    lhill_inhibition <- fixed(log(3.143)); label("Hill coefficient for signal inhibition by sunitinib n1 (unitless)") # Table 1: n1 = 3.143

    # ---- Signal-transduction time delays (Table 1) -------------------------
    lmtt_signal <- fixed(log(0.001)); label("Signal-transduction time delay tau1 (day)") # Table 1: tau1 = 0.001 day (fixed)
    lmtt_ang <- fixed(log(1.327)); label("Transcriptional-feedback time delay tau2 (day)") # Table 1: tau2 = 1.327 day

    # ---- Feedback regulation of CAF turnover (Table 1) ---------------------
    lemax_feedback_vegf <- fixed(log(10.2)); label("Maximum feedback stimulation of VEGF alpha (unitless)") # Table 1: alpha = 10.2
    lemax_feedback_plgf <- fixed(log(21.87)); label("Maximum feedback stimulation of PlGF beta (unitless)") # Table 1: beta = 21.87
    limax_feedback <- fixed(log(0.6237)); label("Maximum feedback inhibition of sVEGFR2 gamma (unitless)") # Table 1: gamma = 0.62; ADAPT/Madonna code gamma = 0.6237
    lec50_feedback_vegf <- fixed(log(0.5297)); label("Feedback-stimulation constant for VEGF alpha50 (unitless)") # Table 1: alpha50 = 0.53; code 0.5297
    lec50_feedback_plgf <- fixed(log(0.5012)); label("Feedback-stimulation constant for PlGF beta50 (unitless)") # Table 1: beta50 = 0.501; code 0.5012
    lic50_feedback <- fixed(log(0.4247)); label("Feedback-inhibition constant for sVEGFR2 gamma50 (unitless)") # Table 1: gamma50 = 0.425; code 0.4247
    lhill_feedback <- fixed(log(6)); label("Hill coefficient for feedback regulation n2 (unitless)") # Table 1: n2 = 6 (fixed)

    # ---- CAF turnover rate constants (Table 1) -----------------------------
    lkoutVegf <- fixed(log(4.807)); label("VEGF degradation rate constant Kout_VEGF (1/day)") # Table 1: Kout_VEGF = 4.807 1/day
    lkoutPlgf <- fixed(log(4.445)); label("PlGF degradation rate constant Kout_PlGF (1/day)") # Table 1: Kout_PlGF = 4.445 1/day
    lkoutSvegfr2 <- fixed(log(0.3729)); label("sVEGFR2 degradation rate constant Kout_sVEGFR2 (1/day)") # Table 1: Kout_sVEGFR2 = 0.373; code 0.3729

    # ---- Host CAF baselines (Table 1, fixed) -------------------------------
    lvegf0 <- fixed(log(40)); label("Host VEGF baseline in mice VEGF0 (pg/mL)") # Table 1: VEGF0 = 40 pg/mL (fixed)
    lplgf0 <- fixed(log(40)); label("Host PlGF baseline in mice PlGF0 (pg/mL)") # Table 1: PlGF0 = 40 pg/mL (fixed); ADAPT SYMBOL block has 30, main text and Table 1 say 40
    lsvegfr20 <- fixed(log(70)); label("Host sVEGFR2 baseline in mice sVEGFR2_0 (ng/mL)") # Table 1: sVEGFR2_0 = 70 ng/mL (fixed)

    # ---- Tumour growth (Table 1, fixed) ------------------------------------
    ltumor_exp_growth <- fixed(log(0.3602)); label("Exponential tumour growth rate k0 (1/day)") # Table 1: k0 = 0.36; code 0.3602
    ltumor_lin_growth <- fixed(log(94.386)); label("Linear tumour growth rate k1 (mm^3/day)") # Table 1: k1 = 94.38; code 94.386184
    lrbase_tumor_volume <- fixed(log(0.1)); label("Tumour volume at treatment initiation Wt0 (mm^3)") # Table 1: Wt0 = 0.1 mm^3 (fixed)
    lkkill <- fixed(log(0.2719)); label("Maximum sunitinib cell-killing rate k2 (1/day)") # Table 1: k2 = 0.272; code 0.2719
    lec50_kill <- fixed(log(1.602)); label("Sunitinib concentration for 50% maximum cell killing k2_50 (ug/mL)") # Table 1: k2_50 = 1.602 ug/mL
    lslope_feedback <- fixed(log(0.4238)); label("Antiangiogenic growth-suppression sensitivity W1 (unitless)") # Table 1: W1 = 0.424; code 0.4238
    ldamage_transit <- fixed(log(4.942)); label("First-order transduction rate for cell death k3 (1/day)") # Table 1: k3 = 4.942 1/day
    lhill_kill <- fixed(log(5)); label("Hill coefficient for cell killing n3 (unitless)") # Table 1: n3 = 5 (fixed)
    pow_growth_switch <- fixed(20); label("Exponential-to-linear tumour-growth transition sharpness psi (unitless)") # Methods: psi = 20 (fixed; Simeoni 2004)

    # ---- Tumour-contributed CAF at xenograft termination (fixed) -----------
    lvegfTmTlast <- fixed(log(40)); label("Human (tumour) VEGF in control xenograft plasma at termination (pg/mL)") # Methods: VEGF_(tm)_tlast = 40 pg/ml (human-specific ELISA, SKOV3 control)
    lplgfTmTlast <- fixed(log(40)); label("Tumour PlGF in control xenograft plasma at termination (pg/mL)") # Berkeley Madonna code: PlGF_tm_tlast = 40 pg/ml
    lsvegfr2TmTlast <- fixed(log(70)); label("Tumour sVEGFR2 in control xenograft plasma at termination (ng/mL)") # Berkeley Madonna code: sVEGFR2_tm_tlast = 70 ng/ml
    lwTlast <- fixed(log(1600)); label("Control tumour volume at study termination w_tlast (mm^3)") # Methods: w_tlast = 1,600 mm^3
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    vc <- exp(lvc)
    emaxVegf <- exp(lemaxVegf)
    kdVegf <- exp(lkdVegf)
    ic50 <- exp(lic50)
    hill_inhibition <- exp(lhill_inhibition)
    mtt_signal <- exp(lmtt_signal)
    mtt_ang <- exp(lmtt_ang)
    emax_feedback_vegf <- exp(lemax_feedback_vegf)
    emax_feedback_plgf <- exp(lemax_feedback_plgf)
    imax_feedback <- exp(limax_feedback)
    ec50_feedback_vegf <- exp(lec50_feedback_vegf)
    ec50_feedback_plgf <- exp(lec50_feedback_plgf)
    ic50_feedback <- exp(lic50_feedback)
    hill_feedback <- exp(lhill_feedback)
    koutVegf <- exp(lkoutVegf)
    koutPlgf <- exp(lkoutPlgf)
    koutSvegfr2 <- exp(lkoutSvegfr2)
    vegf0 <- exp(lvegf0)
    plgf0 <- exp(lplgf0)
    svegfr20 <- exp(lsvegfr20)
    tumor_exp_growth <- exp(ltumor_exp_growth)
    tumor_lin_growth <- exp(ltumor_lin_growth)
    rbase_tumor_volume <- exp(lrbase_tumor_volume)
    kkill <- exp(lkkill)
    ec50_kill <- exp(lec50_kill)
    slope_feedback <- exp(lslope_feedback)
    damage_transit <- exp(ldamage_transit)
    hill_kill <- exp(lhill_kill)
    vegfTmTlast <- exp(lvegfTmTlast)
    plgfTmTlast <- exp(lplgfTmTlast)
    svegfr2TmTlast <- exp(lsvegfr2TmTlast)
    wTlast <- exp(lwTlast)

    # Host zero-order production rates (Eq. 13): Ksyn = Kout * baseline.
    ksynVegfH <- koutVegf * vegf0
    ksynPlgfH <- koutPlgf * plgf0
    ksynSvegfr2H <- koutSvegfr2 * svegfr20

    # Intrinsic tumour production rate per unit tumour volume (Eq. 20).
    ksynVegf0Tm <- koutVegf * vegfTmTlast / wTlast
    ksynPlgf0Tm <- koutPlgf * plgfTmTlast / wTlast
    ksynSvegfr20Tm <- koutSvegfr2 * svegfr2TmTlast / wTlast

    # Baseline total VEGF used for the steady-state VEGFR signal Sv0 (Eq. 1a,
    # 11a). The tumour starts near zero so this is essentially the host value.
    vegfTmInit <- ksynVegf0Tm / koutVegf * rbase_tumor_volume * tumorOn
    vegf0_total <- vegf0 + vegfTmInit

    # Sunitinib PK (total mouse plasma concentration, ug/mL).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    conc <- central / vc

    # Ligand-receptor interaction and sunitinib inhibition (Eq. 1, 1a).
    inhib <- conc^hill_inhibition / (ic50^hill_inhibition + conc^hill_inhibition)
    sv <- emaxVegf * vegf / (kdVegf + vegf) * (1 - inhib)
    sv0 <- emaxVegf * vegf0_total / (kdVegf + vegf0_total)

    # Signal transduction (Eq. 2-7); states normalized to 1 at baseline, ANG
    # to tau2/tau1.
    d/dt(ras) <- (1 / mtt_signal) * (sv / sv0 - ras)
    d/dt(raf1) <- (1 / mtt_signal) * (ras - raf1)
    d/dt(mek) <- (1 / mtt_signal) * (raf1 - mek)
    d/dt(erk) <- (1 / mtt_signal) * (mek - erk)
    d/dt(nuc) <- (1 / mtt_signal) * (erk - nuc)
    d/dt(ang) <- (1 / mtt_signal) * nuc - (1 / mtt_ang) * ang
    ras(0) <- 1
    raf1(0) <- 1
    mek(0) <- 1
    erk(0) <- 1
    nuc(0) <- 1
    ang(0) <- mtt_ang / mtt_signal

    # Transcriptional feedback signal (Eq. 12); ANG0 = tau2/tau1.
    ang0 <- mtt_ang / mtt_signal
    fb <- (ang0 - ang) / ang0

    # Linearised Simeoni tumour growth (Eq. 14-18); gated by tumorOn.
    w <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3
    kill <- kkill * conc^hill_kill / (ec50_kill^hill_kill + conc^hill_kill)
    growth <- tumor_exp_growth * cycling_cells / (1 + (tumor_exp_growth / tumor_lin_growth * w)^pow_growth_switch)^(1 / pow_growth_switch) * (1 - slope_feedback * fb)
    d/dt(cycling_cells) <- tumorOn * (growth - kill * cycling_cells)
    d/dt(damaged_cells1) <- tumorOn * (kill * cycling_cells - damage_transit * damaged_cells1)
    d/dt(damaged_cells2) <- tumorOn * damage_transit * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- tumorOn * damage_transit * (damaged_cells2 - damaged_cells3)
    cycling_cells(0) <- rbase_tumor_volume

    # Tumour production rate scales with tumour volume (Eq. 19).
    ksynVegfTm <- ksynVegf0Tm * w * tumorOn
    ksynPlgfTm <- ksynPlgf0Tm * w * tumorOn
    ksynSvegfr2Tm <- ksynSvegfr20Tm * w * tumorOn

    # Feedback-driven CAF modulation (Eq. 8-10). abs() guards the even Hill
    # power against transient negative feedback from solver error (fb >= 0 for
    # a dosed profile).
    stimVegf <- 1 + emax_feedback_vegf * abs(fb)^hill_feedback / (ec50_feedback_vegf^hill_feedback + abs(fb)^hill_feedback)
    stimPlgf <- 1 + emax_feedback_plgf * abs(fb)^hill_feedback / (ec50_feedback_plgf^hill_feedback + abs(fb)^hill_feedback)
    inhSvegfr2 <- 1 - imax_feedback * abs(fb)^hill_feedback / (ic50_feedback^hill_feedback + abs(fb)^hill_feedback)

    d/dt(vegf) <- (ksynVegfH + ksynVegfTm) * stimVegf - koutVegf * vegf
    d/dt(vegf_host) <- ksynVegfH * stimVegf - koutVegf * vegf_host
    d/dt(plgf) <- (ksynPlgfH + ksynPlgfTm) * stimPlgf - koutPlgf * plgf
    d/dt(plgf_host) <- ksynPlgfH * stimPlgf - koutPlgf * plgf_host
    d/dt(svegfr2) <- (ksynSvegfr2H + ksynSvegfr2Tm) * inhSvegfr2 - koutSvegfr2 * svegfr2
    d/dt(svegfr2_host) <- ksynSvegfr2H * inhSvegfr2 - koutSvegfr2 * svegfr2_host
    vegf(0) <- vegf0_total
    vegf_host(0) <- vegf0
    plgf(0) <- plgf0 + (ksynPlgf0Tm / koutPlgf * rbase_tumor_volume) * tumorOn
    plgf_host(0) <- plgf0
    svegfr2(0) <- svegfr20 + (ksynSvegfr20Tm / koutSvegfr2 * rbase_tumor_volume) * tumorOn
    svegfr2_host(0) <- svegfr20

    # Outputs: drug concentration (ug/mL), total plasma CAF, and the tumour
    # contribution (total - host) for each factor.
    Cc <- conc
    vegfTumor <- vegf - vegf_host
    plgfTumor <- plgf - plgf_host
    svegfr2Tumor <- svegfr2 - svegfr2_host
    tumorVolume <- w
  })
}
