Gavina_2026_oralContraceptive_qsp <- function() {
  description <- paste(
    "QSP. Menstrual-cycle model with circadian rhythms and oral-contraceptive",
    "pharmacokinetics (Gavina 2026). A 13-state delay-differential-equation",
    "hypothalamic-pituitary-ovarian model (reserve-pool and blood LH and FSH;",
    "recruited, growing and dominant follicle; two periovulatory scaling",
    "stages; four luteal stages) with a 1.5-day inhibin feedback delay, built",
    "on the Gavina 2023 baseline. Cosine circadian modulation is added to the",
    "LH and FSH production terms (Eqs 1, 3) and to serum estradiol (E2) and",
    "progesterone (P4) (Eqs 14, 15). Ethinyl estradiol (EE) and dienogest",
    "(DNG) from the combined oral contraceptive Valette are each described by",
    "a two-compartment first-order-absorption PK model; their plasma",
    "concentrations, scaled by a modified relative binding affinity, add to",
    "E2 and P4 respectively. P4 is the contraceptive readout (anovulation when",
    "max P4 < 3 ng/mL). Deterministic (no IIV or residual error); time in",
    "days, hormone concentrations in ng/mL, drug dose in ug.",
    sep = " "
  )
  reference <- paste(
    "Gavina BL, Lee T, Cawiding O, Choi S, Choi S, Kim S, Kim JK (2026).",
    "Optimizing oral contraceptive timing: Daytime intake reduces doses and",
    "enhances efficacy. PLoS Comput Biol 22(3):e1014040.",
    "doi:10.1371/journal.pcbi.1014040.",
    "Full model and parameters: S1 Text (Tables A, B).",
    "Structural baseline and the parameters it inherits: Gavina et al. (2023)",
    "Toward an optimal contraception dosing strategy, PLoS Comput Biol",
    "19(4):e1010073, doi:10.1371/journal.pcbi.1010073 (S1 Text Table B).",
    "Implementation details (p0 = 0 progesterone baseline, the inhibin Lut2 /",
    "Lut3 stages, the ng/mL internal unit scaling and the exogenous-hormone",
    "coupling) follow the authors' code at",
    "https://github.com/holdon1221/C2D-Opt (res/parameter_values.csv,",
    "src/julia_codes/models/dde_model.jl), which outranks the printed tables",
    "where they differ.",
    sep = " "
  )
  vignette <- "Gavina_2026_oralContraceptive_qsp"

  units <- list(time = "day", dosing = "ug", concentration = "ng/mL")

  dosing <- c("ee_depot", "dng_depot")

  paper_specific_compartments <- c(
    "RPLH",
    "LH",
    "RPFSH",
    "FSH",
    "RcF",
    "GrF",
    "DomF",
    "Sc1",
    "Sc2",
    "Lut1",
    "Lut2",
    "Lut3",
    "Lut4",
    "ee_depot",
    "ee_central",
    "ee_periph",
    "dng_depot",
    "dng_central",
    "dng_periph"
  )
  paper_specific_parameters <- c(
    "a_fsh",
    "a_lh",
    "acro_e2",
    "acro_fsh",
    "acro_lh",
    "acro_p4",
    "alpha1_dng",
    "alpha1_ee",
    "b_rcf",
    "beta1_dng",
    "beta1_ee",
    "kgrow_rcf",
    "k_rcf_grf",
    "k_grf_domf",
    "k_domf_sc1",
    "c_fsh_estradiol",
    "c_fsh_progesterone",
    "c_lh_estradiol",
    "c_lh_progesterone",
    "d_sc1",
    "d_sc2",
    "slope_grf_e2",
    "slope_domf_e2",
    "slope_lut4_e2",
    "exp_domf_ov",
    "exp_rcf_grf",
    "f_dng",
    "f_ee",
    "rbase_inhibin",
    "slope_domf_inhibin",
    "slope_lut2_inhibin",
    "slope_lut3_inhibin",
    "init_domf",
    "init_fsh",
    "init_grf",
    "init_lh",
    "init_lut1",
    "init_lut2",
    "init_lut3",
    "init_lut4",
    "init_rcf",
    "init_rpfsh",
    "init_rplh",
    "init_sc1",
    "init_sc2",
    "k_lut3_lut4",
    "kdeg_lut4",
    "k_fsh",
    "k_lh",
    "ki_fsh_inh",
    "ki_lh_p",
    "slope_lut3_p4",
    "slope_lut4_p4",
    "rba_dng",
    "rba_ee",
    "v0_lh",
    "v1_lh",
    "w_fsh",
    "k_lut1_lut2",
    "k_lut2_lut3"
  )

  compartmentData <- list(
    RPLH = list(
      analyte = "luteinizing hormone (pituitary reserve pool)",
      units = "IU",
      specimen = "not applicable",
      verified = TRUE
    ),
    LH = list(analyte = "luteinizing hormone (blood)", units = "IU/L", specimen = "plasma", verified = TRUE),
    RPFSH = list(
      analyte = "follicle-stimulating hormone (pituitary reserve pool)",
      units = "IU",
      specimen = "not applicable",
      verified = TRUE
    ),
    FSH = list(analyte = "follicle-stimulating hormone (blood)", units = "IU/L", specimen = "plasma", verified = TRUE),
    RcF = list(analyte = "recruited-stage follicular mass", units = "ug", specimen = "not applicable", verified = TRUE),
    GrF = list(analyte = "growing-stage follicular mass", units = "ug", specimen = "not applicable", verified = TRUE),
    DomF = list(analyte = "dominant-stage follicular mass", units = "ug", specimen = "not applicable", verified = TRUE),
    Sc1 = list(
      analyte = "periovulatory scaling stage 1 (ovulation) mass",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    Sc2 = list(
      analyte = "periovulatory scaling stage 2 (luteinization) mass",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    Lut1 = list(analyte = "first luteal-stage mass", units = "ug", specimen = "not applicable", verified = TRUE),
    Lut2 = list(analyte = "second luteal-stage mass", units = "ug", specimen = "not applicable", verified = TRUE),
    Lut3 = list(analyte = "third luteal-stage mass", units = "ug", specimen = "not applicable", verified = TRUE),
    Lut4 = list(analyte = "fourth luteal-stage mass", units = "ug", specimen = "not applicable", verified = TRUE),
    ee_depot = list(analyte = "ethinyl estradiol", units = "ug", specimen = "administration site", verified = TRUE),
    ee_central = list(analyte = "ethinyl estradiol", units = "ug", specimen = "plasma", verified = TRUE),
    ee_periph = list(analyte = "ethinyl estradiol", units = "ug", specimen = "plasma", verified = TRUE),
    dng_depot = list(analyte = "dienogest", units = "ug", specimen = "administration site", verified = TRUE),
    dng_central = list(analyte = "dienogest", units = "ug", specimen = "plasma", verified = TRUE),
    dng_periph = list(analyte = "dienogest", units = "ug", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 9,
    disease_state = "normally cycling women (follicular-phase circadian calibration cohort, aged 19-29 years)",
    dose_range = paste(
      "Combined oral contraceptive Valette (market dose 30 ug EE + 2000 ug",
      "DNG), 21 consecutive daily days followed by a 7-day break; doses and",
      "intake time of day are varied in the dosing-time analyses.",
      sep = " "
    ),
    notes = paste(
      "Not fitted to individual data. Baseline menstrual-cycle parameters and",
      "initial conditions are the calibrated values of Gavina et al. 2023",
      "(ultimately the Margolskee-Selgrade 2011 and Harris-Selgrade delay",
      "models), whose initial state is the first day of the 28-day Welt et",
      "al. 1999 dataset. The eight circadian parameters were fitted by",
      "least-squares to normalized follicular-phase hormone rhythms of nine",
      "normally cycling women (Rahman et al. 2019, digitized); the twelve EE",
      "and DNG PK parameters were fitted to Valette concentration-time data",
      "from the Swedish MPA Public Assessment Report. The relative binding",
      "affinities were set to 1.7 (EE) and 0.01 (DNG) to reproduce Valette's",
      "contraceptive effect. Deterministic: no between-subject variability or",
      "residual error is reported.",
      sep = " "
    )
  )

  ini({
    # All values are fixed: the model is a deterministic QSP system that was
    # calibrated / optimized, not fitted to individual data with mixed
    # effects. Values are the authors' code constants
    # (github.com/holdon1221/C2D-Opt, res/parameter_values.csv), which carry
    # more precision than the printed tables and settle the internal unit
    # system (E2 and P4 in ng/mL, not the pg/mL of the printed Table A). The
    # printed-table location is quoted after each line. Time is in days, so
    # every rate constant is per day.

    # --- Hypothalamic-pituitary block (Gavina 2026 Table A / 2023 Table B) ---
    v0_lh <- fixed(550.03); label("LH non-induced maximal synthesis rate (IU/day)") # 2026 Table A V0,LH 550.03
    v1_lh <- fixed(3329.19); label("LH E2-induced maximal synthesis rate (IU/day)") # 2026 Table A V1,LH 3329.19
    km_lh <- fixed(0.13605); label("E2 at half-maximal LH synthesis (ng/mL)") # 2026 Table A kmLH 136.05 pg/mL = 0.13605 ng/mL
    ki_lh_p <- fixed(6.78); label("P4 inhibition constant for LH synthesis (ng/mL)") # 2026 Table A kiLH,P 6.78
    k_lh <- fixed(0.9661); label("LH release rate to blood (1/day)") # 2026 Table A kLH 0.9661
    c_lh_progesterone <- fixed(1.98); label("P4 stimulation constant for LH release (mL/ng)") # 2026 Table A cLH,P 1.98
    c_lh_estradiol <- fixed(6.0); label("E2 inhibition constant for LH release (mL/ng)") # 2026 Table A cLH,E 0.0060 mL/pg = 6.0 mL/ng
    v_blood <- fixed(2.5); label("Blood distribution volume for LH and FSH (L)") # 2023 S1 Table B v 2.50
    a_lh <- fixed(14.0); label("LH blood clearance rate (1/day)") # 2026 Table A alphaLH 14.0
    ki_fsh_inh <- fixed(16.83); label("Inhibin inhibition constant for FSH synthesis (IU/mL)") # 2026 Table A KiFSH,Inh 16.83
    w_fsh <- fixed(9.21); label("P4 inhibition constant for FSH synthesis (ng/mL)") # 2026 Table A w 9.21
    k_fsh <- fixed(14.59); label("FSH release rate to blood (1/day)") # 2026 Table A kFSH 14.59
    c_fsh_progesterone <- fixed(52.31); label("P4 stimulation constant for FSH release (mL/ng)") # 2026 Table A cFSH,P 52.31
    c_fsh_estradiol <- fixed(15100.0); label("E2-squared inhibition constant for FSH release ((mL/ng)^2)") # 2026 Table A cFSH,E 0.0151 (mL/pg)^2 = 15100 (mL/ng)^2
    v_fsh <- fixed(294.9); label("FSH maximal synthesis rate (IU/day)") # 2026 Table A VFSH 294.90
    a_fsh <- fixed(8.21); label("FSH blood clearance rate (1/day)") # 2026 Table A alphaFSH 8.21

    # --- Ovarian block (follicular / luteal transitions; 2023 Table B) -------
    b_rcf <- fixed(0.0453); label("Inactive-to-recruited follicle transition factor (L*ug/(IU*day))") # 2026 Table A b 0.0453
    kgrow_rcf <- fixed(0.1036); label("Recruited-follicle self-growth factor (L/(IU*day))") # 2026 Table A c1 0.1036
    q_rcf <- fixed(5.11); label("P4 inhibition constant for recruited-follicle growth (ng/mL)") # 2026 Table A q 5.11
    k_rcf_grf <- fixed(0.0577); label("Recruited-to-growing follicle transfer factor ((L/IU)^0.9505/day)") # 2026 Table A c2 0.0577
    k_grf_domf <- fixed(0.017); label("Growing-to-dominant follicle transfer factor (L/(IU*day))") # 2026 Table A c3 0.0170
    k_domf_sc1 <- fixed(1.14); label("Dominant-follicle-to-ovulation transfer factor ((L/IU)^0.1615/day)") # 2026 Table A c4 1.14
    d_sc1 <- fixed(0.7537); label("Scaling stage 1 to stage 2 transfer rate (1/day)") # 2026 Table A d1 0.7537 (Sc1->Sc2)
    d_sc2 <- fixed(0.6866); label("Scaling stage 2 to luteal 1 transfer rate (1/day)") # 2026 Table A d2 0.6866 (Sc2->Lut1)
    k_lut1_lut2 <- fixed(0.6699); label("Luteal 1 to luteal 2 transfer rate (1/day)") # 2026 Table A k1 0.6699
    k_lut2_lut3 <- fixed(0.6388); label("Luteal 2 to luteal 3 transfer rate (1/day)") # 2026 Table A k2 0.6388
    k_lut3_lut4 <- fixed(0.9191); label("Luteal 3 to luteal 4 transfer rate (1/day)") # 2026 Table A k3 0.9191
    kdeg_lut4 <- fixed(1.88); label("Luteal 4 degradation rate (1/day)") # 2026 Table A k4 1.88
    exp_rcf_grf <- fixed(0.9505); label("LH exponent for recruited-to-growing transition (unitless)") # 2026 Table A alpha 0.9505
    exp_domf_ov <- fixed(0.1615); label("LH exponent for dominant-to-ovulation transition (unitless)") # 2026 Table A gamma 0.1615

    # --- Quasi-steady-state hormone outputs (Eqs 14-16) ---------------------
    rbase_e2 <- fixed(0.0576); label("Minimum E2 level (ng/mL)") # 2026 Table A e0 57.60 pg/mL = 0.0576 ng/mL
    slope_grf_e2 <- fixed(2.69e-5); label("Growing-follicle contribution to E2 (ng/(mL*ug))") # 2026 Table A e1 0.0269 /L in pg/mL -> 2.69e-5 in ng/mL
    slope_domf_e2 <- fixed(0.0004196); label("Dominant-follicle contribution to E2 (ng/(mL*ug))") # 2026 Table A e2 0.4196 /L in pg/mL -> 4.196e-4 ng/mL
    slope_lut4_e2 <- fixed(0.0004923); label("Luteal-4 contribution to E2 (ng/(mL*ug))") # 2026 Table A e3 0.4923 /L in pg/mL -> 4.923e-4 ng/mL
    slope_lut3_p4 <- fixed(0.0032); label("Luteal-3 contribution to P4 (ng/(mL*ug))") # 2026 Table A p1 0.0032
    slope_lut4_p4 <- fixed(0.1188); label("Luteal-4 contribution to P4 (ng/(mL*ug))") # 2026 Table A p2 0.1188
    rbase_inhibin <- fixed(0.6606); label("Minimum inhibin level (IU/mL)") # 2026 Table A h0 0.6606
    slope_domf_inhibin <- fixed(0.0193); label("Dominant-follicle contribution to inhibin (IU/(mL*ug))") # 2026 Table A h1 0.0193
    slope_lut2_inhibin <- fixed(0.0159); label("Luteal-2 contribution to inhibin (IU/(mL*ug))") # code dde_model.jl Inh = h0 + h1 DomF + h2 Lut2 + h3 Lut3; 2026 Eq 16; Table A mislabels the stage as Lut3
    slope_lut3_inhibin <- fixed(0.0119); label("Luteal-3 contribution to inhibin (IU/(mL*ug))") # code dde_model.jl; 2026 Eq 16 h3 Lut3; Table A mislabels the stage as Lut4
    # p0 (minimum P4) is written in printed Eq 15 but tabulated in neither
    # Gavina 2026 nor 2023; the authors' code omits the term, i.e. p0 = 0.

    # --- Inhibin feedback delay --------------------------------------------
    tau_inh <- fixed(1.5); label("Inhibin feedback time delay (day)") # 2026 Table A tau 1.5

    # --- Circadian amplitudes and acrophases (2026 Table A, estimated) ------
    # Paper Table A labels; the code CSV stores them in a permuted order but
    # applies the same amplitude/acrophase to the same equation.
    amp_lh <- fixed(0.2242); label("LH circadian amplitude (unitless)") # 2026 Table A theta1 0.2242
    acro_lh <- fixed(0.5730); label("LH circadian acrophase (day)") # 2026 Table A theta2 0.5730
    amp_fsh <- fixed(0.1130); label("FSH circadian amplitude (unitless)") # 2026 Table A theta3 0.1130
    acro_fsh <- fixed(0.5480); label("FSH circadian acrophase (day)") # 2026 Table A theta4 0.5480
    amp_e2 <- fixed(0.0473); label("E2 circadian amplitude (unitless)") # 2026 Table A theta5 0.0473
    acro_e2 <- fixed(0.0915); label("E2 circadian acrophase (day)") # 2026 Table A theta6 0.0915
    amp_p4 <- fixed(0.0807); label("P4 circadian amplitude (unitless)") # 2026 Table A theta7 0.0807
    acro_p4 <- fixed(0.3487); label("P4 circadian acrophase (day)") # 2026 Table A theta8 0.3487

    # --- Ethinyl estradiol (EE) two-compartment PK (2026 Table A, estimated)-
    f_ee <- fixed(0.65); label("EE oral bioavailability (fraction)") # 2026 Table A F*EE 0.65
    ka_ee <- fixed(21.07051969967); label("EE absorption rate constant (1/day)") # code CSV k_a_E2 (2026 Table A 21.0705)
    k21_ee <- fixed(4.61122242436); label("EE peripheral-to-central transfer rate (1/day)") # code CSV k_21_E2 (2026 Table A 4.6112)
    alpha1_ee <- fixed(21.07082859459); label("EE distribution macro rate constant (1/day)") # code CSV alpha1_E2 (2026 Table A 21.0708)
    beta1_ee <- fixed(1.31895505995); label("EE elimination macro rate constant (1/day)") # code CSV beta1_E2 (2026 Table A 1.3190)
    vc_ee <- fixed(74568.3752429444); label("EE central volume of distribution (mL)") # code CSV V_c_E2 (2026 Table A 74568.38)
    rba_ee <- fixed(1.7); label("Modified relative binding affinity of EE for the E2 pathway (unitless)") # 2026 Methods r1 1.7

    # --- Dienogest (DNG) two-compartment PK (2026 Table A, estimated) -------
    f_dng <- fixed(0.90); label("DNG oral bioavailability (fraction)") # 2026 Table A F*DNG 0.90
    ka_dng <- fixed(37.31412943223); label("DNG absorption rate constant (1/day)") # code CSV k_a_P4 (2026 Table A 37.3141)
    k21_dng <- fixed(9.3056974076); label("DNG peripheral-to-central transfer rate (1/day)") # code CSV k_21_P4 (2026 Table A 9.3057)
    alpha1_dng <- fixed(14.84183803122); label("DNG distribution macro rate constant (1/day)") # code CSV alpha1_P4 (2026 Table A 14.8418)
    beta1_dng <- fixed(1.7489827014); label("DNG elimination macro rate constant (1/day)") # code CSV beta1_P4 (2026 Table A 1.7490)
    vc_dng <- fixed(22072.72982252732); label("DNG central volume of distribution (mL)") # code CSV V_c_P4 (2026 Table A 22072.73)
    rba_dng <- fixed(0.01); label("Modified relative binding affinity of DNG for the P4 pathway (unitless)") # 2026 Methods r2 0.01

    # --- Initial conditions (first day of the Welt cycle; 2026 Table B) -----
    init_rplh <- fixed(167.57); label("Initial reserve-pool LH (IU)") # 2026 Table B RPLH 167.57
    init_lh <- fixed(11.81); label("Initial blood LH (IU/L)") # 2026 Table B LH 11.81
    init_rpfsh <- fixed(14.48); label("Initial reserve-pool FSH (IU)") # 2026 Table B RPFSH 14.48
    init_fsh <- fixed(11.41); label("Initial blood FSH (IU/L)") # 2026 Table B FSH 11.41
    init_rcf <- fixed(2.10); label("Initial recruited follicular mass (ug)") # 2026 Table B RcF 2.10
    init_grf <- fixed(4.12); label("Initial growing follicular mass (ug)") # 2026 Table B GrF 4.12
    init_domf <- fixed(0.46); label("Initial dominant follicular mass (ug)") # 2026 Table B DomF 0.46
    init_sc1 <- fixed(1.06); label("Initial scaling-stage-1 mass (ug)") # 2026 Table B Sc1 1.06
    init_sc2 <- fixed(1.67); label("Initial scaling-stage-2 mass (ug)") # 2026 Table B Sc2 1.67
    init_lut1 <- fixed(4.16); label("Initial luteal-1 mass (ug)") # 2026 Table B Lut1 4.16
    init_lut2 <- fixed(13.03); label("Initial luteal-2 mass (ug)") # 2026 Table B Lut2 13.03
    init_lut3 <- fixed(16.48); label("Initial luteal-3 mass (ug)") # 2026 Table B Lut3 16.48
    init_lut4 <- fixed(10.29); label("Initial luteal-4 mass (ug)") # 2026 Table B Lut4 10.29
  })

  model({
    # --- EE and DNG disposition micro-constants from the reported macro-
    #     constants: ke = alpha1*beta1 / k21, k12 = alpha1 + beta1 - k21 - ke.
    ke_ee <- alpha1_ee * beta1_ee / k21_ee
    k12_ee <- alpha1_ee + beta1_ee - k21_ee - ke_ee
    ke_dng <- alpha1_dng * beta1_dng / k21_dng
    k12_dng <- alpha1_dng + beta1_dng - k21_dng - ke_dng

    # --- Circadian multipliers (1 + amp*cos(2 pi (t - acrophase))) ----------
    circ_lh <- 1 + amp_lh * cos(2 * pi * (t - acro_lh))
    circ_fsh <- 1 + amp_fsh * cos(2 * pi * (t - acro_fsh))
    circ_e2 <- 1 + amp_e2 * cos(2 * pi * (t - acro_e2))
    circ_p4 <- 1 + amp_p4 * cos(2 * pi * (t - acro_p4))

    # --- Exogenous drug concentrations (central amount / central volume).
    #     Internal drug concentration is ug/mL; the authors scale it by
    #     1000 (code dde_model.jl, eta*1e3*exo) so that r1/r2 * conc is in
    #     ng/mL and adds to the ng/mL endogenous E2 and P4.
    conc_ee <- 1000 * ee_central / vc_ee # EE plasma concentration (ng/mL)
    conc_dng <- 1000 * dng_central / vc_dng # DNG plasma concentration (ng/mL)
    e2exo <- rba_ee * conc_ee
    p4exo <- rba_dng * conc_dng

    # --- Quasi-steady-state serum hormones (Eqs 14, 15, 16) -----------------
    E2 <- (rbase_e2 + slope_grf_e2 * GrF + slope_domf_e2 * DomF + slope_lut4_e2 * Lut4) * circ_e2 + e2exo
    P4 <- (slope_lut3_p4 * Lut3 + slope_lut4_p4 * Lut4) * circ_p4 + p4exo
    Inh <- rbase_inhibin + slope_domf_inhibin * DomF + slope_lut2_inhibin * Lut2 + slope_lut3_inhibin * Lut3

    # Delayed inhibin (Eq 3 feedback). Inhibin is a linear combination of
    # states, so Inh(t - tau) equals h0 plus the same coefficients on the
    # delayed states (exact, no approximation).
    inh_delayed <- rbase_inhibin + slope_domf_inhibin * delay(DomF, tau_inh) +
      slope_lut2_inhibin * delay(Lut2, tau_inh) + slope_lut3_inhibin * delay(Lut3, tau_inh)

    lh_pow_a <- LH^exp_rcf_grf
    lh_pow_g <- LH^exp_domf_ov

    # --- Pituitary / hypothalamic dynamics (Eqs 1-4) ------------------------
    d/dt(RPLH) <- (v0_lh + v1_lh * E2^8 / (km_lh^8 + E2^8)) / (1 + P4 / ki_lh_p) * circ_lh -
      k_lh * (1 + c_lh_progesterone * P4) * RPLH / (1 + c_lh_estradiol * E2)
    d/dt(LH) <- (1 / v_blood) * k_lh * (1 + c_lh_progesterone * P4) * RPLH / (1 + c_lh_estradiol * E2) - a_lh * LH
    d/dt(RPFSH) <- v_fsh / (1 + inh_delayed / ki_fsh_inh + P4 / w_fsh) * circ_fsh -
      k_fsh * (1 + c_fsh_progesterone * P4) * RPFSH / (1 + c_fsh_estradiol * E2^2)
    d/dt(FSH) <- (1 / v_blood) * k_fsh * (1 + c_fsh_progesterone * P4) * RPFSH / (1 + c_fsh_estradiol * E2^2) - a_fsh * FSH

    # --- Follicular and luteal dynamics (Eqs 5-13) --------------------------
    d/dt(RcF) <- (b_rcf + kgrow_rcf * RcF) * FSH / (1 + P4 / q_rcf) - k_rcf_grf * lh_pow_a * RcF
    d/dt(GrF) <- k_rcf_grf * lh_pow_a * RcF - k_grf_domf * LH * GrF
    d/dt(DomF) <- k_grf_domf * LH * GrF - k_domf_sc1 * lh_pow_g * DomF
    d/dt(Sc1) <- k_domf_sc1 * lh_pow_g * DomF - d_sc1 * Sc1
    d/dt(Sc2) <- d_sc1 * Sc1 - d_sc2 * Sc2
    d/dt(Lut1) <- d_sc2 * Sc2 - k_lut1_lut2 * Lut1
    d/dt(Lut2) <- k_lut1_lut2 * Lut1 - k_lut2_lut3 * Lut2
    d/dt(Lut3) <- k_lut2_lut3 * Lut2 - k_lut3_lut4 * Lut3
    d/dt(Lut4) <- k_lut3_lut4 * Lut3 - kdeg_lut4 * Lut4

    # --- EE two-compartment oral PK -----------------------------------------
    d/dt(ee_depot) <- -ka_ee * ee_depot
    d/dt(ee_central) <- ka_ee * ee_depot - (ke_ee + k12_ee) * ee_central + k21_ee * ee_periph
    d/dt(ee_periph) <- k12_ee * ee_central - k21_ee * ee_periph
    f(ee_depot) <- f_ee

    # --- DNG two-compartment oral PK ----------------------------------------
    d/dt(dng_depot) <- -ka_dng * dng_depot
    d/dt(dng_central) <- ka_dng * dng_depot - (ke_dng + k12_dng) * dng_central + k21_dng * dng_periph
    d/dt(dng_periph) <- k12_dng * dng_central - k21_dng * dng_periph
    f(dng_depot) <- f_dng

    # --- Initial conditions -------------------------------------------------
    RPLH(0) <- init_rplh
    LH(0) <- init_lh
    RPFSH(0) <- init_rpfsh
    FSH(0) <- init_fsh
    RcF(0) <- init_rcf
    GrF(0) <- init_grf
    DomF(0) <- init_domf
    Sc1(0) <- init_sc1
    Sc2(0) <- init_sc2
    Lut1(0) <- init_lut1
    Lut2(0) <- init_lut2
    Lut3(0) <- init_lut3
    Lut4(0) <- init_lut4
  })
}
