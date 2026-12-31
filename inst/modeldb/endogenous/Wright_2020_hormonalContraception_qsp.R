Wright_2020_hormonalContraception_qsp <- function() {
  description <- paste(
    "QSP. Wright 2020 mechanistic model of the human menstrual cycle and",
    "hormonal contraception: a 13-state delay differential equation system",
    "coupling a lumped hypothalamus/pituitary model (reserve pools and blood",
    "concentrations of LH and FSH) to an ovarian follicle-development model",
    "(recruited, growing and dominant follicle; two ovulation stages; four",
    "luteal stages). Four auxiliary equations give serum estradiol (E2),",
    "progesterone (P4), the apparent-progesterone signal Papp, and inhibin A",
    "(InhA). Extends Margolskee & Selgrade by two ovarian autocrine effects:",
    "progesterone (Papp) limiting FSH-driven early follicle growth (Eq 5) and",
    "estrogen amplifying progesterone (Eq 16). Exogenous progestin (pdose) and",
    "synthetic estrogen (edose) are added as blood concentrations, acting as",
    "their endogenous analogues, to simulate progestin-only, estrogen-only and",
    "combined contraception. Time in days; a discrete 1.5-day delay on inhibin",
    "A (tau) makes this a DDE, so every rxode2 solve uses",
    "method = 'dop853', maxsteps = 1e7. The cycle is a globally attracting",
    "limit cycle (or, under contraception, a steady state): results are read",
    "after a multi-cycle burn-in and are independent of the initial state.",
    "Deterministic: no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Wright AA, Fayad GN, Selgrade JF, Olufsen MS (2020). Mechanistic model of",
    "hormonal contraception. PLoS Comput Biol 16(6):e1007848.",
    "doi:10.1371/journal.pcbi.1007848. PMCID: PMC7365466. Equations (1)-(17)",
    "and all 46 parameter values are from the main text (Table 1 and the",
    "published, reviewer-corrected Eqs 1-17).",
    sep = " "
  )
  vignette <- "Wright_2020_hormonalContraception_qsp"

  # The 13 states are the model's own biological stages; none maps onto a
  # canonical PK compartment role. rp_lh/rp_fsh are pituitary reserve-pool
  # masses, lh/fsh are blood gonadotropin concentrations, and rcf..lut4 track
  # follicular/luteal tissue mass contributing to ovarian hormone production.
  paper_specific_compartments <- c(
    "rp_lh",
    "lh",
    "rp_fsh",
    "fsh",
    "rcf",
    "grf",
    "domf",
    "sc1",
    "sc2",
    "lut1",
    "lut2",
    "lut3",
    "lut4"
  )
  # Every constant below belongs to this menstrual-cycle model and generalises
  # to no other paper; names follow Table 1 (subscripts rendered with "_").
  paper_specific_parameters <- c(
    "v0_lh",
    "v1_lh",
    "ki_lh_p",
    "krelease_lh",
    "c_lh_papp",
    "c_lh_e",
    "ki_fsh_inha",
    "k_fsh",
    "c_fsh_p",
    "c_fsh_e",
    "a_fsh",
    "b_rcf",
    "ki_rcf_p",
    "pow_inhibition_papp",
    "k_rcf_grf",
    "k_grf_domf",
    "k_domf_sc1",
    "k_lut1_lut2",
    "k_lut2_lut3",
    "k_lut3_lut4",
    "pow_lh_rcf_grf",
    "pow_lh_domf",
    "coef_estradiol_grf",
    "coef_estradiol_domf",
    "coef_estradiol_lut4",
    "prog_base",
    "pdose",
    "edose",
    "k_sc1_sc2",
    "k_sc2_lut1"
  )

  units <- list(
    time = "day",
    dosing = "none (exogenous progestin pdose and estrogen edose are blood-concentration parameters, not dosing events)",
    concentration = "LH/FSH tracked in IU per blood volume; E2 in pg/mL; P4 in ng/mL; InhA in IU/mL (see Table 1 units)"
  )

  covariateData <- list()

  compartmentData <- list(
    rp_lh = list(
      analyte = "pituitary reserve pool of LH (stored mass)",
      units = "IU",
      specimen = "tissue",
      verified = TRUE
    ),
    lh = list(analyte = "blood luteinizing hormone (LH)", units = "IU/mL", specimen = "serum", verified = TRUE),
    rp_fsh = list(
      analyte = "pituitary reserve pool of FSH (stored mass)",
      units = "IU",
      specimen = "tissue",
      verified = TRUE
    ),
    fsh = list(
      analyte = "blood follicle-stimulating hormone (FSH)",
      units = "IU/mL",
      specimen = "serum",
      verified = TRUE
    ),
    rcf = list(analyte = "recruited-follicle mass (FSH-sensitive)", units = "ug", specimen = "tissue", verified = TRUE),
    grf = list(analyte = "growing-follicle mass", units = "ug", specimen = "tissue", verified = TRUE),
    domf = list(analyte = "dominant-follicle mass", units = "ug", specimen = "tissue", verified = TRUE),
    sc1 = list(analyte = "ovulation-stage-1 follicle mass", units = "ug", specimen = "tissue", verified = TRUE),
    sc2 = list(analyte = "ovulation-stage-2 follicle mass", units = "ug", specimen = "tissue", verified = TRUE),
    lut1 = list(analyte = "luteal-stage-1 mass", units = "ug", specimen = "tissue", verified = TRUE),
    lut2 = list(analyte = "luteal-stage-2 mass", units = "ug", specimen = "tissue", verified = TRUE),
    lut3 = list(analyte = "luteal-stage-3 mass", units = "ug", specimen = "tissue", verified = TRUE),
    lut4 = list(analyte = "luteal-stage-4 mass", units = "ug", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 23L,
    n_studies = 3L,
    disease_state = "normally cycling women; model of the menstrual cycle under hormonal contraception",
    dose_range = paste(
      "Progestin pdose in {0, 0.6, 1.3} ng/mL; synthetic estrogen edose in",
      "{0, 40, 92} pg/mL (Table 1). 0 = normal cycle; the low/high progestin",
      "and estrogen and the combined low-dose scenarios are the simulations of",
      "Figs 3-8.",
      sep = " "
    ),
    notes = paste(
      "Parameters were largely kept at the values of Margolskee & Selgrade",
      "(ref 15); the new autocrine parameters (ki_rcf_p, xi, km_papp, mu) and",
      "the contraception-associated parameters (bold in Table 1: km_lh,",
      "ki_fsh_inha, b_rcf, xi, c1, k1, k2, e1, e2, e3, prog_base, p1, p2) were estimated",
      "against normal-cycle data digitised from Welt et al. (ref 25). The LH",
      "and FSH clearance rates (a_lh, a_fsh) are from refs 30 and 29. Estimated",
      "cycle length is 28.65 days. No estimation uncertainty is reported, so",
      "all values enter as fixed constants.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # All 46 constants from Wright 2020 Table 1. Time in DAYS. Values marked
    # "estimated" are bold in Table 1 (fit to normal-cycle data); values
    # marked "new" carry a * in Table 1 (introduced by this model); the rest
    # are inherited from Margolskee & Selgrade (ref 15). No uncertainty is
    # reported for any value, so every parameter is fixed().
    # =====================================================================

    # --- Hypothalamus / pituitary (Eqs 1-4).
    v0_lh <- fixed(500) ; label("Basal LH synthesis rate (IU/day)") # Table 1 V0,LH = 500 IU/day
    v1_lh <- fixed(4500) ; label("E2-stimulated maximal LH synthesis rate (IU/day)") # Table 1 V1,LH = 4500 IU/day
    km_lh <- fixed(175) ; label("E2 for half-maximal LH synthesis, Hill (mL/pg)") # Table 1 KmLH = 175 mL/pg (estimated)
    ki_lh_p <- fixed(12.2) ; label("Papp inhibition constant on LH synthesis (mL/ng)") # Table 1 KiLH,P = 12.2 mL/ng
    krelease_lh <- fixed(2.42) ; label("LH release rate from the reserve pool (1/day)") # Table 1 kLH = 2.42 /day
    c_lh_papp <- fixed(0.26) ; label("Papp promotion of LH release (mL/ng)") # Table 1 cLH,P = 0.26 mL/ng
    c_lh_e <- fixed(0.004) ; label("E2 inhibition of LH release (mL/pg)") # Table 1 cLH,E = 0.004 mL/pg
    kel_lh <- fixed(14) ; label("LH blood clearance rate (1/day)") # Table 1 aLH = 14 /day (ref 30)
    v_fsh <- fixed(375) ; label("Basal FSH synthesis rate (IU/day)") # Table 1 vFSH = 375 IU/day
    tlag_inha <- fixed(1.5) ; label("Inhibin A action delay in FSH synthesis (day)") # Table 1 tau = 1.5 day
    ki_fsh_inha <- fixed(1.75) ; label("InhA inhibition constant on FSH synthesis (IU/mL)") # Table 1 KiFSH,InhA = 1.75 IU/mL (estimated)
    k_fsh <- fixed(1.9) ; label("FSH release rate from the reserve pool (1/day)") # Table 1 kFSH = 1.9 /day
    c_fsh_p <- fixed(12) ; label("Papp promotion of FSH release (mL/ng)") # Table 1 cFSH,P = 12 mL/ng
    c_fsh_e <- fixed(0.0018) ; label("E2^2 inhibition of FSH release (mL^2/pg^2)") # Table 1 cFSH,E = 0.0018 mL^2/pg^2
    a_fsh <- fixed(8.21) ; label("FSH blood clearance rate (1/day)") # Table 1 aFSH,E = 8.21 /day (ref 29); Eq 4 clearance term aFSH
    v_blood <- fixed(2.5) ; label("Blood volume (L)") # Table 1 v = 2.5 L

    # --- Ovarian model (Eqs 5-13).
    b_rcf <- fixed(0.34) ; label("FSH-driven recruited-follicle growth, basal term (ug*L/(IU*day))") # Table 1 b_rcf = 0.34 (estimated)
    ki_rcf_p <- fixed(1) ; label("Papp inhibition constant on recruited-follicle growth (mL/ng)") # Table 1 KiRcF,P = 1 mL/ng (new)
    pow_inhibition_papp <- fixed(2.2) ; label("Hill exponent of Papp inhibition in Eq 5 (unitless)") # Table 1 xi = 2.2 (new, estimated)
    kgrow_rcf_fsh <- fixed(0.25) ; label("FSH-driven recruited-follicle growth, autocatalytic term (L/(IU*day))") # Table 1 c1 = 0.25 (estimated)
    k_rcf_grf <- fixed(0.07) ; label("LH-driven RcF->GrF transition rate ((L/IU)^0.79/day)") # Table 1 c2 = 0.07
    k_grf_domf <- fixed(0.027) ; label("LH-driven GrF->DomF transition rate (L/(IU*day))") # Table 1 c3 = 0.027
    k_domf_sc1 <- fixed(0.51) ; label("LH-driven DomF->ovulation transition rate ((L/IU)^0.02/day)") # Table 1 c4 = 0.51
    k_sc1_sc2 <- fixed(0.5) ; label("Sc1->Sc2 ovulation transition rate (1/day)") # Table 1 d1 = 0.5 /day
    k_sc2_lut1 <- fixed(0.56) ; label("Sc2->Lut1 ovulation transition rate (1/day)") # Table 1 d2 = 0.56 /day
    k_lut1_lut2 <- fixed(0.69) ; label("Lut1->Lut2 luteal transition rate (1/day)") # Table 1 k1 = 0.69 /day (estimated)
    k_lut2_lut3 <- fixed(0.86) ; label("Lut2->Lut3 luteal transition rate (1/day)") # Table 1 k2 = 0.86 /day (estimated)
    k_lut3_lut4 <- fixed(0.85) ; label("Lut3->Lut4 luteal transition rate (1/day)") # Table 1 k3 = 0.85 /day
    kdeg_lut4 <- fixed(0.85) ; label("Lut4 clearance rate (1/day)") # Table 1 k4 = 0.85 /day
    pow_lh_rcf_grf <- fixed(0.79) ; label("LH exponent in the RcF->GrF transition (unitless)") # Table 1 alpha = 0.79
    pow_lh_domf <- fixed(0.02) ; label("LH exponent in the DomF->ovulation transition (unitless)") # Table 1 gamma = 0.02

    # --- Ovarian hormone auxiliary equations (Eqs 14-17).
    e0 <- fixed(30) ; label("Basal estradiol (pg/mL)") # Table 1 e0 = 30 pg/mL
    coef_estradiol_grf <- fixed(0.30) ; label("GrF contribution to estradiol (1/L)") # Table 1 e1 = 0.30 /L (estimated)
    coef_estradiol_domf <- fixed(0.80) ; label("DomF contribution to estradiol (1/L)") # Table 1 e2 = 0.80 /L (estimated)
    coef_estradiol_lut4 <- fixed(1.67) ; label("Lut4 contribution to estradiol (1/L)") # Table 1 e3 = 1.67 /L (estimated)
    prog_base <- fixed(0.8) ; label("Basal progesterone (ng/mL)") # Table 1 prog_base = 0.8 ng/mL (estimated)
    slope_lut3_progesterone <- fixed(0.15) ; label("Lut3 contribution to progesterone (1/kL)") # Table 1 p1 = 0.15 /kL (estimated)
    slope_lut4_progesterone <- fixed(0.13) ; label("Lut4 contribution to progesterone (1/kL)") # Table 1 p2 = 0.13 /kL (estimated)
    km_papp <- fixed(75) ; label("E2 for half-maximal P4-receptor upregulation, Hill (mL/ng)") # Table 1 KmPapp = 75 mL/ng (new)
    hill_papp <- fixed(8) ; label("Hill exponent of the E2 effect in Papp, Eq 16 (unitless)") # Table 1 mu = 8 (new)
    rbase_inha <- fixed(0.4) ; label("Basal inhibin A (IU/mL)") # Table 1 h0 = 0.4 IU/mL
    slope_domf_inha <- fixed(0.009) ; label("DomF contribution to inhibin A (IU/(ug*mL))") # Table 1 h1 = 0.009
    slope_lut2_inha <- fixed(0.029) ; label("Lut2 contribution to inhibin A (IU/(ug*mL))") # Table 1 h2 = 0.029
    slope_lut3_inha <- fixed(0.018) ; label("Lut3 contribution to inhibin A (IU/(ug*mL))") # Table 1 h3 = 0.018

    # --- Exogenous contraceptive concentrations (default 0 = normal cycle).
    pdose <- fixed(0) ; label("Exogenous progestin blood concentration (ng/mL)") # Table 1 pdose in {0, 0.6, 1.3} ng/mL
    edose <- fixed(0) ; label("Exogenous synthetic estrogen blood concentration (pg/mL)") # Table 1 edose in {0, 40, 92} pg/mL
  })

  model({
    # ===================================================================
    # Ovarian hormone auxiliary equations (Eqs 14-17). E2 and P4 include the
    # exogenous doses, which act as the endogenous hormones. Papp (Eq 16) is
    # the "apparent progesterone": P4 scaled by E2-driven receptor expression,
    # used everywhere progesterone acts. estr >= e0 > 0 keeps estr^mu finite.
    # ===================================================================
    estr <- e0 + coef_estradiol_grf * grf + coef_estradiol_domf * domf + coef_estradiol_lut4 * lut4 + edose
    prog <- prog_base + slope_lut3_progesterone * lut3 + slope_lut4_progesterone * lut4 + pdose
    papp <- prog / 2 * (1 + estr^hill_papp / (km_papp^hill_papp + estr^hill_papp))
    inha <- rbase_inha + slope_domf_inha * domf + slope_lut2_inha * lut2 + slope_lut3_inha * lut3

    # Delayed inhibin A, InhA(t - tau), in the FSH synthesis term (Eq 3). The
    # constant h0 is undelayed; the state contributions are delayed by tau.
    # delay() requires an ODE state, so each stage is delayed individually.
    inha_delay <- rbase_inha +
      slope_domf_inha * delay(domf, tlag_inha) +
      slope_lut2_inha * delay(lut2, tlag_inha) +
      slope_lut3_inha * delay(lut3, tlag_inha)

    # LH enters the follicle transitions through non-integer powers (alpha,
    # gamma); guard against solver round-off pushing the state slightly
    # negative, which would make pow() return NaN.
    lh_pos <- max(lh, 0)

    # ===================================================================
    # Hypothalamus / pituitary model (Eqs 1-4). RPLH/RPFSH are reserve-pool
    # masses; lh/fsh are blood concentrations (release scaled by 1/v_blood,
    # linear clearance). E2 drives LH synthesis through a Hill function and
    # inhibits release; Papp inhibits LH synthesis and promotes release;
    # delayed InhA inhibits FSH synthesis; E2^2 inhibits FSH release.
    # ===================================================================
    d/dt(rp_lh) <-
      (v0_lh + v1_lh * estr^8 / (km_lh^8 + estr^8)) / (1 + papp / ki_lh_p) -
      krelease_lh * (1 + c_lh_papp * papp) * rp_lh / (1 + c_lh_e * estr)
    d/dt(lh) <-
      (1 / v_blood) * krelease_lh * (1 + c_lh_papp * papp) * rp_lh / (1 + c_lh_e * estr) -
      kel_lh * lh
    d/dt(rp_fsh) <-
      v_fsh / (1 + inha_delay / ki_fsh_inha) -
      k_fsh * (1 + c_fsh_p * papp) * rp_fsh / (1 + c_fsh_e * estr^2)
    d/dt(fsh) <-
      (1 / v_blood) * k_fsh * (1 + c_fsh_p * papp) * rp_fsh / (1 + c_fsh_e * estr^2) -
      a_fsh * fsh

    # ===================================================================
    # Ovarian model (Eqs 5-13). Papp inhibits FSH-driven RcF growth (Eq 5,
    # the first new autocrine effect); follicular/luteal mass advances through
    # the stages under LH control.
    # ===================================================================
    d/dt(rcf) <-
      (b_rcf + kgrow_rcf_fsh * rcf) * fsh / (1 + papp / ki_rcf_p)^pow_inhibition_papp -
      k_rcf_grf * lh_pos^pow_lh_rcf_grf * rcf
    d/dt(grf) <- k_rcf_grf * lh_pos^pow_lh_rcf_grf * rcf - k_grf_domf * lh * grf
    d/dt(domf) <- k_grf_domf * lh * grf - k_domf_sc1 * lh_pos^pow_lh_domf * domf
    d/dt(sc1) <- k_domf_sc1 * lh_pos^pow_lh_domf * domf - k_sc1_sc2 * sc1
    d/dt(sc2) <- k_sc1_sc2 * sc1 - k_sc2_lut1 * sc2
    d/dt(lut1) <- k_sc2_lut1 * sc2 - k_lut1_lut2 * lut1
    d/dt(lut2) <- k_lut1_lut2 * lut1 - k_lut2_lut3 * lut2
    d/dt(lut3) <- k_lut2_lut3 * lut2 - k_lut3_lut4 * lut3
    d/dt(lut4) <- k_lut3_lut4 * lut3 - kdeg_lut4 * lut4

    # ===================================================================
    # Initial conditions. The model has a globally attracting limit cycle
    # (normal cycle) or steady state (under sufficient contraception), so the
    # asymptotic solution is independent of these values; they are a
    # biologically plausible early-follicular start and the simulation is read
    # only after a multi-cycle burn-in (see the vignette).
    # ===================================================================
    rp_lh(0) <- 200
    lh(0) <- 5
    rp_fsh(0) <- 200
    fsh(0) <- 5
    rcf(0) <- 1
    grf(0) <- 0
    domf(0) <- 0
    sc1(0) <- 0
    sc2(0) <- 0
    lut1(0) <- 0
    lut2(0) <- 0
    lut3(0) <- 0
    lut4(0) <- 0
  })
}
