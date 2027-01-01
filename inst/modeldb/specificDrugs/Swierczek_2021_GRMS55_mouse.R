Swierczek_2021_GRMS55_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Semi-mechanistic PK/PD/disease-progression model",
    "of the PDE7A/PDE4B inhibitor GRMS-55 in concanavalin A (ConA)-induced",
    "autoimmune hepatitis in female BALB/c mice. PK: one-compartment model",
    "with first-order absorption after intraperitoneal dosing and",
    "first-order elimination (apparent volume per kg). PD: a ConA signal",
    "precursor feeds four transit-compartment pathways (1, 7, 6 and 1",
    "precursors) that stimulate TNF-alpha, IFN-gamma, IL-6 and IL-10",
    "production in indirect-response pools; GRMS-55 inhibits the first",
    "precursor of the TNF-alpha, IFN-gamma and IL-6 pathways (Imax fixed",
    "to 1), and IFN-gamma linearly inhibits the disease-state IL-10",
    "production. Disease progression: ALT and AST indirect-response pools",
    "whose production is stimulated by the TNF-alpha and IFN-gamma",
    "elevations above baseline (power 1.5 for ALT, linear for AST).",
    "Naive-pooled fit to mean data (ADAPT 5, weighted least squares); no",
    "IIV and no residual-error model reported."
  )
  reference <- paste(
    "Swierczek A, Pociecha K, Plutecka H, Slusarczyk M, Chlon-Rzepa G,",
    "Wyska E. PK/PD Modeling of the PDE7 Inhibitor-GRMS-55 in a Mouse",
    "Model of Autoimmune Hepatitis. Pharmaceutics. 2021;13(5):597.",
    "doi:10.3390/pharmaceutics13050597."
  )
  vignette <- "Swierczek_2021_GRMS55_mouse"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "mg/L (GRMS-55); ng/L (tnf, ifng, il6, il10); IU/L (alt, ast)"
  )

  covariateData <- list()

  # GRMS-55 is dosed into `depot` (IP) and the ConA challenge is a unit bolus
  # into `signal` (the hypothetical first precursor T1). Both are declared so
  # the dose-history read tad(signal) resolves; the usual GRMS-55 route is
  # listed first.
  dosing <- c("depot", "signal")

  # The ConA challenge is a unit bolus into `signal`, the paper's hypothetical
  # first precursor T1 (Equation 3 sets T1 to 1 at the moment of the IV ConA
  # dose). The ten chain states below are the paper's T1a, T1b-T7b, T1c and
  # T1d-T6d; they have no register entries.
  paper_specific_compartments <- c(
    "signal",
    "tnf_transit1",
    paste0("ifng_transit", 1:7),
    "il10_transit1",
    paste0("il6_transit", 1:6)
  )

  compartmentData <- c(
    list(
      depot = list(analyte = "GRMS-55", units = "mg/kg", specimen = "administration site", verified = TRUE),
      central = list(analyte = "GRMS-55", units = "mg/kg", specimen = "serum", verified = TRUE),
      signal = list(
        analyte = "hypothetical ConA-activated precursor of inflammatory mediators (T1)",
        units = "unitless",
        specimen = "not applicable",
        verified = TRUE
      ),
      tnf_transit1 = list(
        analyte = "hypothetical TNF-alpha precursor (T1a)",
        units = "unitless",
        specimen = "not applicable",
        verified = TRUE
      ),
      il10_transit1 = list(
        analyte = "hypothetical IL-10 precursor (T1c)",
        units = "unitless",
        specimen = "not applicable",
        verified = TRUE
      )
    ),
    stats::setNames(
      lapply(1:7, function(i) {
        list(
          analyte = paste0("hypothetical IFN-gamma precursor (T", i, "b)"),
          units = "unitless",
          specimen = "not applicable",
          verified = TRUE
        )
      }),
      paste0("ifng_transit", 1:7)
    ),
    stats::setNames(
      lapply(1:6, function(i) {
        list(
          analyte = paste0("hypothetical IL-6 precursor (T", i, "d)"),
          units = "unitless",
          specimen = "not applicable",
          verified = TRUE
        )
      }),
      paste0("il6_transit", 1:6)
    ),
    list(
      tnf = list(analyte = "TNF-alpha", units = "ng/L", specimen = "serum", verified = TRUE),
      ifng = list(analyte = "IFN-gamma", units = "ng/L", specimen = "serum", verified = TRUE),
      il6 = list(analyte = "IL-6", units = "ng/L", specimen = "serum", verified = TRUE),
      il10 = list(analyte = "IL-10", units = "ng/L", specimen = "serum", verified = TRUE),
      alt = list(analyte = "alanine aminotransferase activity", units = "IU/L", specimen = "serum", verified = TRUE),
      ast = list(analyte = "aspartate aminotransferase activity", units = "IU/L", specimen = "serum", verified = TRUE)
    )
  )

  population <- list(
    species = "mouse (female BALB/c)",
    n_subjects = NA_integer_,
    n_studies = 2,
    age_range = "2-3 months",
    weight_range = "18-23 g",
    sex_female_pct = 100,
    disease_state = "ConA-induced hepatitis (20 mg/kg IV ConA), a model of acute-onset autoimmune hepatitis; healthy animals for the PK study",
    dose_range = "GRMS-55 50 or 100 mg/kg single IP dose (vehicle DMSO:PEG 400:water 25:25:50), 30 min before IV ConA 20 mg/kg",
    regions = "Poland (Jagiellonian University Medical College, Krakow)",
    notes = paste(
      "PK study: single IP doses of 50 and 100 mg/kg, n = 4 mice per",
      "time point, serum sampled at 5, 15, 30, 60, 90 and 120 min",
      "(Section 2.3.1, Figure 3). PK/PD study: vehicle, 50 or 100 mg/kg",
      "GRMS-55 IP, ConA 20 mg/kg IV 30 min later, n = 4-5 mice per time",
      "point, serum sampled at 1, 2, 4, 8 and 24 h after ConA (Section",
      "2.3.4, Figure 4). Destructive sampling: each mouse contributes one",
      "sample, and the model was fitted to naive-pooled data. Baselines",
      "were the mean of 4 healthy mice. The total number of animals is",
      "not reported."
    )
  )

  paper_specific_parameters <- c("pow_tnf_alt", "pow_ifng_alt")

  ini({
    # PK -- Table 1(a). ADAPT 5 WLS on naive-pooled 50 + 100 mg/kg IP data.
    lka <- log(1.49)
    label("First-order absorption rate constant from the IP site ka (1/h)") # Table 1(a), ka = 1.49 1/h (CV 21%)
    lvc <- log(1.81)
    label("Apparent volume of distribution after IP dosing Vd/F (L/kg)") # Table 1(a), Vd/F = 1.81 L/kg (CV 32%)
    lkel <- log(4.59)
    label("First-order elimination rate constant ke (1/h)") # Table 1(a), ke = 4.59 1/h (CV 30%)

    # PD -- Table 1(b)
    lmtt_signal <- log(0.405)
    label("Transit time of each precursor compartment tau (h)") # Table 1(b), tau = 0.405 h (CV 9%)
    lkout_tnf <- log(0.209)
    label("First-order TNF-alpha loss rate constant kout_TNF (1/h)") # Table 1(b), kout_TNF-alpha = 0.209 1/h (CV 17%)
    lkout_ifng <- log(0.234)
    label("First-order IFN-gamma loss rate constant kout_IFN (1/h)") # Table 1(b), kout_IFN-gamma = 0.234 1/h (CV 24%)
    lkout_il6 <- log(0.531)
    label("First-order IL-6 loss rate constant kout_IL6 (1/h)") # Table 1(b), kout_IL-6 = 0.531 1/h (CV 17%)
    lkout_il10 <- log(1.841)
    label("First-order IL-10 loss rate constant kout_IL10 (1/h)") # Table 1(b), kout_IL-10 = 1.841 1/h (CV 57%)
    lic50_tnf <- log(7.97)
    label("GRMS-55 serum concentration for 50% of Imax on the TNF-alpha pathway IC50_TNF (mg/L)") # Table 1(b), IC50_TNF-alpha = 7.97 mg/L (CV 21%)
    lic50_ifng <- log(12.27)
    label("GRMS-55 serum concentration for 50% of Imax on the IFN-gamma pathway IC50_IFN (mg/L)") # Table 1(b), IC50_IFN-gamma = 12.27 mg/L (CV 24%)
    lic50_il6 <- log(13.40)
    label("GRMS-55 serum concentration for 50% of Imax on the IL-6 pathway IC50_IL6 (mg/L)") # Table 1(b), IC50_IL-6 = 13.40 mg/L (CV 28%)
    imax_tnf <- fixed(1)
    label("Maximal inhibition of the TNF-alpha pathway by GRMS-55 Imax_TNF (fraction)") # Section 2.5.1 after Eq. 19: Imax values held at 1 during fitting
    imax_ifng <- fixed(1)
    label("Maximal inhibition of the IFN-gamma pathway by GRMS-55 Imax_IFN (fraction)") # Section 2.5.1 after Eq. 19: Imax values held at 1 during fitting
    imax_il6 <- fixed(1)
    label("Maximal inhibition of the IL-6 pathway by GRMS-55 Imax_IL6 (fraction)") # Section 2.5.1 after Eq. 19: Imax values held at 1 during fitting
    lsstim_signal_tnf <- log(453.9)
    label("Stimulation of TNF-alpha synthesis by the last TNF-alpha precursor S_TNF (unitless)") # Table 1(b), S_TNF-alpha = 453.9 (CV 16%)
    lsstim_signal_ifng <- log(5856)
    label("Stimulation of IFN-gamma synthesis by the last IFN-gamma precursor S_IFN (unitless)") # Table 1(b), S_IFN-gamma = 5856 (CV 17%)
    lsstim_signal_il6 <- log(10320)
    label("Stimulation of IL-6 synthesis by the last IL-6 precursor S_IL6 (unitless)") # Table 1(b), S_IL-6 = 10,320 (CV 13%)
    lsstim_signal_il10 <- log(2.035)
    label("Stimulation of disease-state IL-10 synthesis by the IL-10 precursor S_IL10 (unitless)") # Table 1(b), S_IL-10 = 2.035 (CV 64%)
    lkin_il10_dis <- log(160.8)
    label("Zero-order disease-state IL-10 production rate kin_IL10(dis) (ng/L/h)") # Table 1(b), kin_IL-10(dis) = 160.8 ng/L/h (CV 61%)
    lkinhib_ifng_il10 <- log(0.0002)
    label("Linear inhibition of disease-state IL-10 production by IFN-gamma I_IL10(IFN) (L/ng)") # Table 1(b), I_IL-10(IFN-gamma) = 0.0002 L/ng (CV 36%)

    # Disease progression -- Table 1(c)
    lkout_alt <- log(0.0997)
    label("First-order ALT loss rate constant kout_ALT (1/h)") # Table 1(c), kout_ALT = 0.0997 1/h (CV 28%)
    lkout_ast <- log(0.0817)
    label("First-order AST loss rate constant kout_AST (1/h)") # Table 1(c), kout_AST = 0.0817 1/h (CV 20%)
    lsstim_tnf_alt <- log(0.0072)
    label("Stimulation of ALT production by the TNF-alpha elevation S_ALT(TNF) ((L/ng)^1.5)") # Table 1(c), S_ALT(TNF-alpha) = 0.0072 (CV 84%)
    lsstim_ifng_alt <- log(0.0002)
    label("Stimulation of ALT production by the IFN-gamma elevation S_ALT(IFN) ((L/ng)^1.5)") # Table 1(c), S_ALT(IFN-gamma) = 0.0002 (CV 48%)
    lsstim_tnf_ast <- log(0.7727)
    label("Stimulation of AST production by the TNF-alpha elevation S_AST(TNF) (L/ng)") # Table 1(c), S_AST(TNF-alpha) = 0.7727 L/ng (CV 37%)
    lsstim_ifng_ast <- log(0.0007)
    label("Stimulation of AST production by the IFN-gamma elevation S_AST(IFN) (L/ng)") # Table 1(c), S_AST(IFN-gamma) = 0.0007 L/ng (CV 83%)
    pow_tnf_alt <- fixed(1.5)
    label("Power on the TNF-alpha elevation in ALT stimulation alpha (unitless)") # Table 1(c), alpha = 1.5 (footnote a, fixed); Eq. 16
    pow_ifng_alt <- fixed(1.5)
    label("Power on the IFN-gamma elevation in ALT stimulation beta (unitless)") # Table 1(c), beta = 1.5 (footnote a, fixed); Eq. 16

    # Baselines: the mean of 4 healthy mice (Section 2.5.1); not printed.
    # Digitised by the maintainers from the vehicle-arm fitted curve of
    # Figure 4, on which every pool is proportional to its own baseline (see
    # the vignette, 'Baselines').
    lrbase_tnf <- fixed(log(2.2))
    label("Baseline serum TNF-alpha R0_TNF (ng/L)") # Figure 4a vehicle curve, digitised (not printed)
    lrbase_ifng <- fixed(log(6.0))
    label("Baseline serum IFN-gamma R0_IFN (ng/L)") # Figure 4b vehicle curve, digitised (not printed)
    lrbase_il6 <- fixed(log(12))
    label("Baseline serum IL-6 R0_IL6 (ng/L)") # Figure 4c vehicle curve, digitised (not printed)
    lrbase_il10 <- fixed(log(4.5))
    label("Baseline serum IL-10 R0_IL10 (ng/L)") # Figure 4d vehicle curve, digitised (not printed)
    lrbase_alt <- fixed(log(220))
    label("Baseline serum ALT activity R0_ALT (IU/L)") # Figure 4e vehicle curve, digitised (not printed)
    lrbase_ast <- fixed(log(200))
    label("Baseline serum AST activity R0_AST (IU/L)") # Figure 4f vehicle curve, digitised (not printed)

    # Residual error: the paper fitted naive-pooled means by weighted least
    # squares and reports no variance model, so every SD is held at zero.
    propSd <- fixed(0)
    label("Proportional residual error on serum GRMS-55; not reported (fraction)")
    propSd_tnf <- fixed(0)
    label("Proportional residual error on serum TNF-alpha; not reported (fraction)")
    propSd_ifng <- fixed(0)
    label("Proportional residual error on serum IFN-gamma; not reported (fraction)")
    propSd_il6 <- fixed(0)
    label("Proportional residual error on serum IL-6; not reported (fraction)")
    propSd_il10 <- fixed(0)
    label("Proportional residual error on serum IL-10; not reported (fraction)")
    propSd_alt <- fixed(0)
    label("Proportional residual error on serum ALT; not reported (fraction)")
    propSd_ast <- fixed(0)
    label("Proportional residual error on serum AST; not reported (fraction)")
  })
  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    kel <- exp(lkel)
    mtt_signal <- exp(lmtt_signal)

    kout_tnf <- exp(lkout_tnf)
    kout_ifng <- exp(lkout_ifng)
    kout_il6 <- exp(lkout_il6)
    kout_il10 <- exp(lkout_il10)
    kout_alt <- exp(lkout_alt)
    kout_ast <- exp(lkout_ast)
    ic50_tnf <- exp(lic50_tnf)
    ic50_ifng <- exp(lic50_ifng)
    ic50_il6 <- exp(lic50_il6)
    sstim_signal_tnf <- exp(lsstim_signal_tnf)
    sstim_signal_ifng <- exp(lsstim_signal_ifng)
    sstim_signal_il6 <- exp(lsstim_signal_il6)
    sstim_signal_il10 <- exp(lsstim_signal_il10)
    kin_il10_dis <- exp(lkin_il10_dis)
    kinhib_ifng_il10 <- exp(lkinhib_ifng_il10)
    sstim_tnf_alt <- exp(lsstim_tnf_alt)
    sstim_ifng_alt <- exp(lsstim_ifng_alt)
    sstim_tnf_ast <- exp(lsstim_tnf_ast)
    sstim_ifng_ast <- exp(lsstim_ifng_ast)

    rbase_tnf <- exp(lrbase_tnf)
    rbase_ifng <- exp(lrbase_ifng)
    rbase_il6 <- exp(lrbase_il6)
    rbase_il10 <- exp(lrbase_il10)
    rbase_alt <- exp(lrbase_alt)
    rbase_ast <- exp(lrbase_ast)

    # Eq. 19: production rates fixed by the steady state at baseline
    kin_tnf <- rbase_tnf * kout_tnf
    kin_ifng <- rbase_ifng * kout_ifng
    kin_il6 <- rbase_il6 * kout_il6
    kin_il10 <- rbase_il10 * kout_il10
    kin_alt <- rbase_alt * kout_alt
    kin_ast <- rbase_ast * kout_ast

    # Eqs. 1-2: GRMS-55 PK; the dose (mg/kg) already carries F because the
    # volume is the apparent Vd/F
    Cc <- central / vc

    # Eqs. 4, 6 and 9: GRMS-55 inhibits entry into the first precursor of
    # the TNF-alpha, IFN-gamma and IL-6 pathways
    inh_tnf <- 1 - imax_tnf * Cc / (ic50_tnf + Cc)
    inh_ifng <- 1 - imax_ifng * Cc / (ic50_ifng + Cc)
    inh_il6 <- 1 - imax_il6 * Cc / (ic50_il6 + Cc)

    # Eq. 13: the disease-state IL-10 production starts with the ConA
    # challenge (t >= 0.5 h in the paper, where ConA follows GRMS-55 by
    # 30 min). Before the first ConA dose tad(signal) is undefined and the
    # comparison is false.
    cona_on <- 0
    if (tad(signal) >= 0) cona_on <- 1
    # Eq. 14
    f_il10 <- 1 + il10_transit1 * sstim_signal_il10 - ifng * kinhib_ifng_il10

    # Eqs. 16 and 18: cytokine elevations above baseline drive the
    # transaminases. The deviation is floored at 0 so the fractional power
    # stays defined; the pools never fall below baseline in this model.
    dtnf <- max(tnf - rbase_tnf, 0)
    difng <- max(ifng - rbase_ifng, 0)
    fcyt_alt <- (1 + dtnf^pow_tnf_alt * sstim_tnf_alt) * (1 + difng^pow_ifng_alt * sstim_ifng_alt)
    fcyt_ast <- (1 + dtnf * sstim_tnf_ast) * (1 + difng * sstim_ifng_ast)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Eq. 3: T1 = 1 at the ConA dose, then first-order loss
    d/dt(signal) <- -signal / mtt_signal

    # TNF-alpha pathway, Eqs. 4-5
    d/dt(tnf_transit1) <- (signal * inh_tnf - tnf_transit1) / mtt_signal
    d/dt(tnf) <- (1 + tnf_transit1 * sstim_signal_tnf) * kin_tnf - kout_tnf * tnf

    # IFN-gamma pathway, Eqs. 6-8
    d/dt(ifng_transit1) <- (signal * inh_ifng - ifng_transit1) / mtt_signal
    d/dt(ifng_transit2) <- (ifng_transit1 - ifng_transit2) / mtt_signal
    d/dt(ifng_transit3) <- (ifng_transit2 - ifng_transit3) / mtt_signal
    d/dt(ifng_transit4) <- (ifng_transit3 - ifng_transit4) / mtt_signal
    d/dt(ifng_transit5) <- (ifng_transit4 - ifng_transit5) / mtt_signal
    d/dt(ifng_transit6) <- (ifng_transit5 - ifng_transit6) / mtt_signal
    d/dt(ifng_transit7) <- (ifng_transit6 - ifng_transit7) / mtt_signal
    d/dt(ifng) <- (1 + ifng_transit7 * sstim_signal_ifng) * kin_ifng - kout_ifng * ifng

    # IL-6 pathway, Eqs. 9-11
    d/dt(il6_transit1) <- (signal * inh_il6 - il6_transit1) / mtt_signal
    d/dt(il6_transit2) <- (il6_transit1 - il6_transit2) / mtt_signal
    d/dt(il6_transit3) <- (il6_transit2 - il6_transit3) / mtt_signal
    d/dt(il6_transit4) <- (il6_transit3 - il6_transit4) / mtt_signal
    d/dt(il6_transit5) <- (il6_transit4 - il6_transit5) / mtt_signal
    d/dt(il6_transit6) <- (il6_transit5 - il6_transit6) / mtt_signal
    d/dt(il6) <- (1 + il6_transit6 * sstim_signal_il6) * kin_il6 - kout_il6 * il6

    # IL-10 pathway, Eqs. 12-14 (no GRMS-55 effect)
    d/dt(il10_transit1) <- (signal - il10_transit1) / mtt_signal
    d/dt(il10) <- kin_il10 + cona_on * f_il10 * kin_il10_dis - kout_il10 * il10

    # Disease progression, Eqs. 15-18
    d/dt(alt) <- fcyt_alt * kin_alt - kout_alt * alt
    d/dt(ast) <- fcyt_ast * kin_ast - kout_ast * ast

    tnf(0) <- rbase_tnf
    ifng(0) <- rbase_ifng
    il6(0) <- rbase_il6
    il10(0) <- rbase_il10
    alt(0) <- rbase_alt
    ast(0) <- rbase_ast

    Cc ~ prop(propSd)
    tnf ~ prop(propSd_tnf)
    ifng ~ prop(propSd_ifng)
    il6 ~ prop(propSd_il6)
    il10 ~ prop(propSd_il10)
    alt ~ prop(propSd_alt)
    ast ~ prop(propSd_ast)
  })
}
