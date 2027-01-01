Sayama_2021_sotorasib_qsp <- function() {
  description <- paste(
    "QSP (human virtual population). Sotorasib (AMG 510) arm of the Sayama",
    "2021 KRAS G12C virtual clinical trial in KRAS G12C-mutant NSCLC: oral",
    "three-compartment PK (central, peripheral and tumor) fitted to digitised",
    "mean plasma concentrations after a single 960 mg dose (ESMO 2019),",
    "mass-action KRAS GDP/GTP cycling with irreversible drug binding to mutant",
    "KRAS-GDP (kon estimated from published in vitro data), logic-gate MAPK",
    "(RAF, MEK, ERK) and PI3K/AKT signalling to S6 with four delayed negative",
    "feedback circuits, and logistic tumor growth driven by delayed S6",
    "signal. Signalling parameters are carried unchanged from the ASP2453",
    "mouse xenograft fit (Sayama_2021_ASP2453_mouse_qsp); the 200-patient",
    "virtual population was selected so that the simulated 6-week response",
    "to sotorasib 960 mg QD matched the published waterfall plot.",
    "Deterministic: ini() holds virtual patient 1 and the validation vignette",
    "lists all 200. Doses are sotorasib in mg. The authors run 4 days without",
    "drug to equilibrate the signalling network, then seed the relative tumor",
    "volume with a unit dose into tumor_vol at the first drug dose."
  )
  reference <- paste(
    "Sayama H, Marcantonio D, Nagashima T, Shimazaki M, Minematsu T,",
    "Apgar JF, Burke JM, Wille L, Nagasaka Y, Kirouac DC. Virtual clinical trial",
    "simulations for a novel KRAS G12C inhibitor (ASP2453) in non-small cell",
    "lung cancer. CPT Pharmacometrics Syst Pharmacol. 2021;10(8):864-877.",
    "doi:10.1002/psp4.12661"
  )
  vignette <- "Sayama_2021_krasG12C_qsp"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "mg/L"
  )
  dosing <- c("depot", "tumor_vol")

  # Mechanistic QSP species of this paper; no registered canonical holds them.
  paper_specific_compartments <- c(
    "tumor_drug",
    "ras_gdp",
    "ras_gtp",
    "rasmut_gdp",
    "rasmut_gtp",
    "rasmut_gdpi",
    "fb1",
    "xfb2",
    "fb2",
    "xfb3",
    "fb3",
    "xfb4",
    "fb4",
    "td"
  )
  paper_specific_parameters <- c(
    "gain_fb1",
    "gain_fb2",
    "gain_fb3",
    "gain_fb4",
    "k_rasmut_gdp_rasmut_gtp",
    "k_ras_gdp_ras_gtp",
    "k_rasmut_gtp_rasmut_gdp",
    "k_ras_gtp_ras_gdp",
    "kdelay_s6_growth_signal",
    "lkcentral_tumor",
    "lktumor_central",
    "ras_ss",
    "ras_thalf",
    "rasmut_ss",
    "rtk1_max",
    "w_erk_s6",
    "w_ras_pi3k",
    "f_plasma_bound"
  )

  compartmentData <- list(
    depot = list(analyte = "sotorasib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sotorasib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "sotorasib", units = "mg", specimen = "tissue", verified = TRUE),
    tumor_drug = list(analyte = "sotorasib", units = "mg", specimen = "tumor", verified = TRUE),
    ras_gdp = list(analyte = "wild-type KRAS-GDP", units = "nmol/L", specimen = "tumor", verified = TRUE),
    ras_gtp = list(analyte = "wild-type KRAS-GTP", units = "nmol/L", specimen = "tumor", verified = TRUE),
    rasmut_gdp = list(analyte = "KRAS G12C-GDP", units = "nmol/L", specimen = "tumor", verified = TRUE),
    rasmut_gtp = list(analyte = "KRAS G12C-GTP", units = "nmol/L", specimen = "tumor", verified = TRUE),
    rasmut_gdpi = list(
      analyte = "KRAS G12C-GDP-sotorasib covalent complex",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    fb1 = list(analyte = "DUSP feedback signal", units = "unitless", specimen = "not applicable", verified = TRUE),
    xfb2 = list(
      analyte = "SPRY feedback precursor signal",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    fb2 = list(analyte = "SPRY feedback signal", units = "unitless", specimen = "not applicable", verified = TRUE),
    xfb3 = list(
      analyte = "cMYC feedback precursor signal",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    fb3 = list(analyte = "cMYC feedback signal", units = "unitless", specimen = "not applicable", verified = TRUE),
    xfb4 = list(
      analyte = "AKT-to-cRAF feedback precursor signal",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    fb4 = list(
      analyte = "AKT-to-cRAF feedback signal",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    td = list(analyte = "delayed S6 growth signal", units = "unitless", specimen = "not applicable", verified = TRUE),
    tumor_vol = list(
      analyte = "relative tumor volume",
      units = "fold of volume at first dose",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human (in silico virtual population)",
    n_subjects = 200L,
    disease_state = "Virtual patients with KRAS G12C-mutant non-small cell lung cancer",
    dose_range = "Sotorasib 180-960 mg oral QD (clinical data); 10-1280 mg QD for 6 weeks (simulated)",
    weight_range = "70 kg assumed (Table 2 footnote)",
    notes = paste(
      "Sotorasib PK was fitted to digitised population-mean plasma concentrations",
      "after a single 960 mg dose presented at ESMO 2019 (Figure 6a). The virtual population (n = 200) was resampled by prevalence",
      "weighting from a 1000-member virtual cohort so that untreated 6-week",
      "growth lay between 0.9- and 3-fold and the 6-week sotorasib response",
      "matched the ESMO 2019 waterfall plot of 22 NSCLC patients (Table 3,",
      "Table S2, Figure S1)."
    )
  )

  ini({
    # PK of sotorasib (AMG 510) in humans (Sayama 2021 Table 2, column
    # 'AMG 510 (human)'; 70 kg). The authors' virtual-population file VPOP.mat
    # holds ka = 59.7, Vp = 4.3 and ke = 2.9775.
    lka <- log(58.1); label("Absorption rate constant ka (1/day)") # Table 2 ka = 58.1
    lvc <- log(110); label("Central (blood) volume V1 (L)") # Table 2 V1 = 110
    lvp <- log(4.40); label("Peripheral volume Vp (L)") # Table 2 Vp = 4.40
    lk12 <- log(0.0908); label("Blood-to-peripheral rate constant kp (1/day)") # Table 2 kp = 0.0908
    lkel <- log(2.98); label("Elimination rate constant ke (1/day)") # Table 2 ke = 2.98
    lkcentral_tumor <- fixed(log(0.0059)); label("Blood-to-tumor rate constant k12 (1/day)") # Table 2 k12 = 0.0059 (assumed equal to the ASP2453 xenograft value)
    lktumor_central <- fixed(log(0.0051)); label("Tumor-to-blood rate constant k21 before V1/V2 scaling (1/day)") # Table 2 k21 = 0.0051 (assumed equal to the ASP2453 xenograft value)
    lfdepot <- fixed(log(1)); label("Oral bioavailability Fa (fraction)") # Supplement VPOP.mat: Fa = 1
    v_tumor <- fixed(0.1); label("Tumor volume V2 (L)") # Supplement VPOP.mat: V2 = 0.1 L
    f_plasma_bound <- fixed(0.9926); label("Fraction of sotorasib bound to plasma protein (fraction)") # Table 2 fb = 0.9926 (assumed equal to the ASP2453 human value)
    lkon <- log(12000); label("Association rate constant kon of sotorasib with KRAS G12C-GDP (1/M/s)") # Table 2 kon = 12,000 M-1 s-1 (estimated from published in vitro data)
    mw <- fixed(560.6); label("Sotorasib molecular weight (g/mol)") # Not reported in Sayama 2021; PubChem CID 137278711 (C30H30F2N6O3, 560.6 g/mol). Reproduces the authors' VPOP.mat 6-week sotorasib responses (see vignette)

    # RAS mass-action module (Table 1; Table S1 'published')
    ras_ss <- fixed(4.15e-7); label("Steady-state wild-type KRAS concentration RAS_ss (M)") # Table S1 RAS_ss = 4.15E-7 M
    rasmut_ss <- fixed(4.15e-7); label("Steady-state KRAS G12C concentration RASmut_ss (M)") # Table S1 RASmut_ss = 4.15E-7 M
    ras_thalf <- fixed(1); label("KRAS protein half-life (day)") # Table S1 RAS_thalf = 1 day; Table 1 KRAS half-life 24 h
    k_ras_gdp_ras_gtp <- fixed(166); label("Wild-type KRAS-GDP to GTP rate constant per unit RTK1 signal (1/day)") # Table S1 kf_wt = 166
    k_rasmut_gdp_rasmut_gtp <- fixed(166); label("KRAS G12C-GDP to GTP rate constant (1/day)") # Table S1 kf_mut = 166
    k_ras_gtp_ras_gdp <- fixed(33.2711); label("Wild-type KRAS-GTP to GDP rate constant (1/day)") # Table S1 kr_wt = 33.2711; Table 1 GTP to GDP half-life 30 min
    k_rasmut_gtp_rasmut_gdp <- fixed(33.2711); label("KRAS G12C-GTP to GDP rate constant (1/day)") # Table S1 kr_mut = 33.2711

    # Logic-gate signalling, feedback and tumor growth: Table S1 parameter set
    # 2, the set of virtual patient 1 of the authors' 200-patient virtual
    # population (supplement VPOP.mat), carried unchanged from the mouse fit.
    rtk1_max <- fixed(0.13618071); label("Maximum RTK1 signal RTK1t (unitless)") # Table S1 RTK1t set 2
    gain_fb1 <- fixed(0.981791962); label("Gain of DUSP (FB1) feedback on ERK Gdusp (unitless)") # Table S1 Gdusp set 2
    gain_fb2 <- fixed(0.996585979); label("Gain of SPRY (FB2) feedback on RAF Gspry (unitless)") # Table S1 Gspry set 2
    gain_fb3 <- fixed(0.9998408); label("Gain of cMYC (FB3) feedback on RTK1 G13 (unitless)") # Table S1 G13 set 2
    gain_fb4 <- fixed(0.997453462); label("Gain of AKT-to-cRAF (FB4) feedback on RAF G4 (unitless)") # Table S1 G4 set 2
    hill_raf <- fixed(1.826301804); label("Hill coefficient RAS to RAF k2 (unitless)") # Table S1 k2 set 2
    ec50_raf <- fixed(0.999059865); label("RAS-to-RAF half-maximal signal tau2; fraction of RASmut_ss (fraction)") # Table S1 tau2 set 2
    hill_mek <- fixed(1.397637707); label("Hill coefficient RAF to MEK k3 (unitless)") # Table S1 k3 set 2
    ec50_mek <- fixed(0.844018329); label("RAF-to-MEK half-maximal signal tau3 (unitless)") # Table S1 tau3 set 2
    hill_erk <- fixed(0.740402981); label("Hill coefficient MEK to ERK k4 (unitless)") # Table S1 k4 set 2
    ec50_erk <- fixed(0.389538073); label("MEK-to-ERK half-maximal signal tau4 (unitless)") # Table S1 tau4 set 2
    hill_s6 <- fixed(2.921048336); label("Hill coefficient ERK+AKT to S6 k6 (unitless)") # Table S1 k6 set 2
    ec50_s6 <- fixed(0.80313913); label("ERK+AKT-to-S6 half-maximal signal tau6 (unitless)") # Table S1 tau6 set 2
    w_erk_s6 <- fixed(0.976298999); label("Weight of ERK versus AKT input to S6 wOR (fraction)") # Table S1 wOR set 2
    hill_pi3k <- fixed(1); label("Hill coefficient RAS to PI3K k7 (unitless)") # Table S1 k7 = 1 (published)
    ec50_pi3k <- fixed(0.25); label("RAS-to-PI3K half-maximal signal tau7; fraction of RASmut_ss (fraction)") # Table S1 tau7 = 0.25 (published)
    w_ras_pi3k <- fixed(1); label("Weight of RAS input to PI3K wRAS (unitless)") # Table S1 wRAS = 1 (published)
    hill_akt <- fixed(1); label("Hill coefficient PI3K to AKT k8 (unitless)") # Table S1 k8 = 1 (published)
    ec50_akt <- fixed(0.25); label("PI3K-to-AKT half-maximal signal tau8 (unitless)") # Table S1 tau8 = 0.25 (published)
    hill_fb1 <- fixed(2.888459878); label("Hill coefficient of DUSP (FB1) feedback kFB1 (unitless)") # Table S1 kFB1 set 2
    ec50_fb1 <- fixed(0.504899995); label("Half-maximal DUSP (FB1) feedback signal tauFB1 (unitless)") # Table S1 tauFB1 set 2
    hill_fb2 <- fixed(2.275009556); label("Hill coefficient of SPRY (FB2) feedback kFB2 (unitless)") # Table S1 kFB2 set 2
    ec50_fb2 <- fixed(1.902409839); label("Half-maximal SPRY (FB2) feedback signal tauFB2 (unitless)") # Table S1 tauFB2 set 2
    hill_fb3 <- fixed(2.999463056); label("Hill coefficient of cMYC (FB3) feedback kFB3 (unitless)") # Table S1 kFB3 set 2
    ec50_fb3 <- fixed(0.975309002); label("Half-maximal cMYC (FB3) feedback signal tauFB3 (unitless)") # Table S1 tauFB3 set 2
    hill_fb4 <- fixed(2.890638761); label("Hill coefficient of AKT-to-cRAF (FB4) feedback kFB4 (unitless)") # Table S1 kFB4 set 2
    ec50_fb4 <- fixed(1.110587589); label("Half-maximal AKT-to-cRAF (FB4) feedback signal tauFB4 (unitless)") # Table S1 tauFB4 set 2
    kprod_fb1 <- fixed(10.00123117); label("Production rate constant of DUSP (FB1) r1 (1/day)") # Table S1 r1 set 2
    kprod_fb2 <- fixed(553.0056731); label("Production rate constant of SPRY (FB2) r2 (1/day)") # Table S1 r2 set 2
    kprod_fb3 <- fixed(926.6780765); label("Production rate constant of cMYC (FB3) r3 (1/day)") # Table S1 r3 set 2
    kprod_fb4 <- fixed(2.097390398); label("Production rate constant of AKT-to-cRAF (FB4) r4 (1/day)") # Table S1 r4 set 2
    kdeg_fb1 <- fixed(99.97082955); label("Degradation rate constant of DUSP (FB1) deg1 (1/day)") # Table S1 deg1 set 2
    kdeg_fb2 <- fixed(0.869747594); label("Degradation and delay rate constant of SPRY (FB2) deg2 (1/day)") # Table S1 deg2 set 2
    kdeg_fb3 <- fixed(9.997950258); label("Degradation and delay rate constant of cMYC (FB3) deg3 (1/day)") # Table S1 deg3 set 2
    kdeg_fb4 <- fixed(1.003156552); label("Degradation and delay rate constant of AKT-to-cRAF (FB4) deg4 (1/day)") # Table S1 deg4 set 2
    kdelay_s6_growth_signal <- fixed(2); label("Rate constant of the delayed S6 growth signal r5 (1/day)") # Table S1 r5 set 2
    hill_growth <- fixed(1.965730117); label("Hill coefficient of delayed S6 signal on growth kg (unitless)") # Table S1 kg set 2
    ec50_growth <- fixed(1e-04); label("Half-maximal delayed S6 signal for growth taug (unitless)") # Table S1 taug set 2
    lkgrow_tumor <- fixed(log(0.08532908907)); label("Maximal tumor proliferation rate constant umax (1/day)") # Supplement VPOP.mat phiVPOP row 1 umax (0.1 x the mouse estimate, log-normally randomised)
    lkdeath <- fixed(log(0.02436966663)); label("Tumor death rate constant dmax (1/day)") # Supplement VPOP.mat phiVPOP row 1 dmax (0.2 x the mouse estimate, log-normally randomised)
    tsmax <- fixed(40); label("Maximum relative tumor volume Vmax (unitless)") # Table S1 Vmax set 2

    # Deterministic QSP model: no residual error was estimated.
    propSd <- fixed(0); label("Proportional residual error on plasma sotorasib Cc; not estimated (fraction)")
    propSd_Ctumor <- fixed(0); label("Proportional residual error on tumor sotorasib Ctumor; not estimated (fraction)")
    propSd_tumor_vol <- fixed(0); label("Proportional residual error on relative tumor volume; not estimated (fraction)")
  })
  model({
    # PK (Sayama 2021 PK equations; reactions PK1a-PK4 of the SimBiology code)
    ka <- exp(lka)
    vc <- exp(lvc)
    vp <- exp(lvp)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- k12 * vc / vp
    kct <- exp(lkcentral_tumor)
    ktc <- exp(lktumor_central) * vc / v_tumor
    fdepot <- exp(lfdepot)

    # Covalent binding: kon (1/M/s) converted to 1/M/day; drug states in mg,
    # RAS states in nmol/L of tumor volume.
    kon_day <- exp(lkon) * 86400
    ctumor_molar <- tumor_drug / v_tumor * 1e-3 / mw
    kbind <- kon_day * (1 - f_plasma_bound) * ctumor_molar

    # RAS turnover: kdeg = log(2)/RAS_thalf and synthesis = RAS_ss * kdeg
    # (code rules kdeg_calculation, ksynth_calc, ksynth_mut_calculation).
    kdeg <- log(2) / ras_thalf
    ras_ref <- rasmut_ss * 1e9
    ksyn <- ras_ss * 1e9 * kdeg
    ksyn_mut <- ras_ref * kdeg

    # Logic-gate signalling. Each gate is HillEQ(x, k, tau) =
    # max(0, x)^k / (tau^k + max(0, x)^k), with bottom = 0 and top = 1 (Table
    # S1). RTK2 is identically 0 (RTK2b = RTK2t = 0) and is omitted.
    fb1p <- max(0, fb1)
    fb2p <- max(0, fb2)
    fb3p <- max(0, fb3)
    fb4p <- max(0, fb4)
    ras_total <- max(0, ras_gtp + rasmut_gtp)
    rtk1 <- rtk1_max * (1 - gain_fb3 * fb3p^hill_fb3 / (ec50_fb3^hill_fb3 + fb3p^hill_fb3))
    raf <- ras_total^hill_raf / ((ec50_raf * ras_ref)^hill_raf + ras_total^hill_raf) *
      (1 - gain_fb2 * fb2p^hill_fb2 / (ec50_fb2^hill_fb2 + fb2p^hill_fb2)) *
      (1 - gain_fb4 * fb4p^hill_fb4 / (ec50_fb4^hill_fb4 + fb4p^hill_fb4))
    rafp <- max(0, raf)
    mek <- rafp^hill_mek / (ec50_mek^hill_mek + rafp^hill_mek)
    erk <- mek^hill_erk / (ec50_erk^hill_erk + mek^hill_erk) *
      (1 - gain_fb1 * fb1p^hill_fb1 / (ec50_fb1^hill_fb1 + fb1p^hill_fb1))
    pi3k_in <- w_ras_pi3k * ras_total
    pi3k <- pi3k_in^hill_pi3k / ((ec50_pi3k * ras_ref)^hill_pi3k + pi3k_in^hill_pi3k)
    akt <- pi3k^hill_akt / (ec50_akt^hill_akt + pi3k^hill_akt)
    s6_in <- max(0, w_erk_s6 * erk + (1 - w_erk_s6) * akt)
    s6 <- s6_in^hill_s6 / (ec50_s6^hill_s6 + s6_in^hill_s6)
    tdp <- max(0, td)
    growth_signal <- tdp^hill_growth / (ec50_growth^hill_growth + tdp^hill_growth)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- fdepot * ka * depot - kel * central - k12 * central + k21 * peripheral1 -
      kct * central + ktc * tumor_drug
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(tumor_drug) <- kct * central - ktc * tumor_drug -
      kon_day * (1 - f_plasma_bound) * rasmut_gdp * 1e-9 * tumor_drug

    d/dt(ras_gdp) <- ksyn - kdeg * ras_gdp - k_ras_gdp_ras_gtp * rtk1 * ras_gdp + k_ras_gtp_ras_gdp * ras_gtp
    d/dt(ras_gtp) <- k_ras_gdp_ras_gtp * rtk1 * ras_gdp - k_ras_gtp_ras_gdp * ras_gtp - kdeg * ras_gtp
    d/dt(rasmut_gdp) <- ksyn_mut - kdeg * rasmut_gdp - k_rasmut_gdp_rasmut_gtp * rasmut_gdp + k_rasmut_gtp_rasmut_gdp * rasmut_gtp -
      kbind * rasmut_gdp
    d/dt(rasmut_gtp) <- k_rasmut_gdp_rasmut_gtp * rasmut_gdp - k_rasmut_gtp_rasmut_gdp * rasmut_gtp - kdeg * rasmut_gtp
    d/dt(rasmut_gdpi) <- kbind * rasmut_gdp - kdeg * rasmut_gdpi

    d/dt(fb1) <- kprod_fb1 * erk - kdeg_fb1 * fb1
    d/dt(xfb2) <- kprod_fb2 * erk - kdeg_fb2 * xfb2
    d/dt(fb2) <- kdeg_fb2 * xfb2 - kdeg_fb2 * fb2
    d/dt(xfb3) <- kprod_fb3 * erk - kdeg_fb3 * xfb3
    d/dt(fb3) <- kdeg_fb3 * xfb3 - kdeg_fb3 * fb3
    d/dt(xfb4) <- kprod_fb4 * pi3k - kdeg_fb4 * xfb4
    d/dt(fb4) <- kdeg_fb4 * xfb4 - kdeg_fb4 * fb4

    d/dt(td) <- kdelay_s6_growth_signal * (s6 - td)
    d/dt(tumor_vol) <- (exp(lkgrow_tumor) * growth_signal - exp(lkdeath)) * tumor_vol * (1 - tumor_vol / tsmax)

    # Initial conditions of the authors' code (ASP2453_ParameterTable.csv);
    # KRAS states and tumor_vol start at 0.
    fb1(0) <- 0.7
    xfb2(0) <- 0.7
    fb2(0) <- 0.7
    xfb3(0) <- 0.7
    fb3(0) <- 0.7
    xfb4(0) <- 0.7
    fb4(0) <- 0.7
    td(0) <- 1

    Cc <- central / vc
    Ctumor <- tumor_drug / v_tumor
    Cc ~ prop(propSd)
    Ctumor ~ prop(propSd_Ctumor)
    tumor_vol ~ prop(propSd_tumor_vol)
  })
}
