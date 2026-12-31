Nishiyama_2019_cimetidine_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, transporter-mediated, segmented nephron).",
    "Cimetidine after a single oral dose in healthy adults, built as the",
    "perpetrator arm of a metformin drug-drug-interaction analysis. The",
    "structure is the companion metformin model of the same paper with",
    "three simplifications the authors state explicitly: the gastric",
    "transit compartment is removed and the three intestinal segments are",
    "collapsed into one with an absorption lag time; the five hepatic",
    "units are collapsed into a single extracellular / hepatocyte pair",
    "with LINEAR (not Michaelis-Menten) uptake; and the plasma and",
    "erythrocyte spaces are merged into one blood compartment with a",
    "blood-to-plasma ratio. The kidney keeps the full nephron -- a",
    "glomerulus, three proximal-tubule segments, a distal tubule and a",
    "collecting duct, each with vascular, cellular and urinary-lumen",
    "spaces -- with basolateral OCT2 and OAT3 uptake, luminal MATE",
    "efflux, and passive diffusion resolved into ionised and unionised",
    "components. Unlike metformin, cimetidine (pKa 6.9) is only partly",
    "ionised at physiological pH, so every passive-permeability and",
    "Nernst term is split by the Henderson-Hasselbalch fractions at the",
    "local pH, and the ionised species diffuses at a fraction lambda of",
    "the unionised rate. No parameter was fitted: all values are taken",
    "from published sources and used as reported, so the paper reports no",
    "between-subject variability and no residual-error model and propSd",
    "is a placeholder."
  )
  reference <- paste(
    "Nishiyama K, Toshimoto K, Lee W, Ishiguro N, Bister B, Sugiyama Y.",
    "Physiologically-Based Pharmacokinetic Modeling Analysis for",
    "Quantitative Prediction of Renal Transporter-Mediated Interactions",
    "Between Metformin and Cimetidine.",
    "CPT Pharmacometrics Syst Pharmacol. 2019;8(6):396-406.",
    "doi:10.1002/psp4.12398.",
    "Erratum: CPT Pharmacometrics Syst Pharmacol. 2020;9:606-608.",
    "doi:10.1002/psp4.12539.",
    "The ODE system is transcribed from the 'Model equations for",
    "cimetidine' section of Supplementary Material S2",
    "(PSP4-8-396-s008.pdf) and the 'Development of the cimetidine PBPK",
    "model' section of the Supplemental Text (PSP4-8-396-s007.pdf).",
    "Drug parameters are Table S4 (PSP4-8-396-s006.pdf), body physiology",
    "is Table S2 (PSP4-8-396-s004.pdf) and kidney physiology is Table S3",
    "(PSP4-8-396-s005.pdf). The transporter Km and Vmax values are",
    "themselves taken by the authors from Burt HJ et al.,",
    "Eur J Pharm Sci. 2016;88:70-82, scaled by a relative activity factor.",
    "See the vignette Errata for the transcription corrections applied to",
    "the published equation list.",
    sep = " "
  )
  vignette <- "Nishiyama_2019_metformin_cimetidine"
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")
  dosing <- "intestine"

  covariateData <- list()

  # Compartment vocabulary. `urine` is canonical
  # (data-raw/registers/compartments/). `is_liver` (hepatic
  # extracellular / sinusoidal space) and `int_liver` (hepatocyte space)
  # are the unsegmented forms of the `is_liver<n>` / `int_liver<n>` stems
  # used by the registered models of this same Sugiyama-laboratory
  # framework (Toshimoto_2017_irinotecan_pbpk.R,
  # Tsuchitani_2024_telmisartan_pbpk.R, Aoki_2024_bosentan_pbpk.R). The
  # nephron stems match the companion Nishiyama_2019_metformin_pbpk.R:
  # `glom_*` glomerulus, `pt1..3_*` proximal-tubule segments, `dt_*`
  # distal tubule, `cd_*` collecting duct, with `_b` (vascular blood),
  # `_c` (tubular cell) and `_u` (urinary lumen) spaces. Metformin's
  # `_p` / `_e` plasma / erythrocyte split does not appear here because
  # the cimetidine model merges them into one blood space.
  paper_specific_compartments <- c(
    "intestine",
    "a_feces",
    "a_metab",
    "blood",
    "muscle",
    "skin",
    "adipose",
    "is_liver",
    "int_liver",
    "glom_b",
    "glom_urine",
    "pt1_b",
    "pt2_b",
    "pt3_b",
    "pt1_c",
    "pt2_c",
    "pt3_c",
    "pt1_urine",
    "pt2_urine",
    "pt3_urine",
    "dt_b",
    "dt_c",
    "dt_urine",
    "cd_b",
    "cd_c",
    "cd_urine"
  )
  paper_specific_parameters <- c(
    "ratio_pd_ion_union",
    "sa_urine_cd",
    "sa_urine_dt",
    "sa_urine_pt",
    "ph_urine_pt",
    "ph_urine_dt",
    "ph_urine_cd",
    "volt_urine_pt",
    "volt_urine_dt",
    "volt_urine_cd",
    "perm_pampa",
    "r_oct2",
    "sa_r_pt",
    "sa_r_dt",
    "sa_r_cd",
    "volt_h",
    "volt_vpt",
    "volt_vdt",
    "volt_vcd",
    "ph_cell"
  )

  compartmentData <- list(
    intestine = list(analyte = "cimetidine", units = "ug", specimen = "administration site", verified = TRUE),
    a_feces = list(analyte = "cimetidine", units = "ug", specimen = "faeces", verified = TRUE),
    blood = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    muscle = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    is_liver = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    int_liver = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    a_metab = list(analyte = "cimetidine", units = "ug", specimen = "not applicable", verified = TRUE),
    glom_b = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    glom_urine = list(analyte = "cimetidine", units = "ug", specimen = "urine", verified = TRUE),
    pt1_b = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    pt2_b = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    pt3_b = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    pt1_c = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    pt2_c = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    pt3_c = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    pt1_urine = list(analyte = "cimetidine", units = "ug", specimen = "urine", verified = TRUE),
    pt2_urine = list(analyte = "cimetidine", units = "ug", specimen = "urine", verified = TRUE),
    pt3_urine = list(analyte = "cimetidine", units = "ug", specimen = "urine", verified = TRUE),
    dt_b = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    dt_c = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    dt_urine = list(analyte = "cimetidine", units = "ug", specimen = "urine", verified = TRUE),
    cd_b = list(analyte = "cimetidine", units = "ug", specimen = "whole blood", verified = TRUE),
    cd_c = list(analyte = "cimetidine", units = "ug", specimen = "tissue", verified = TRUE),
    cd_urine = list(analyte = "cimetidine", units = "ug", specimen = "urine", verified = TRUE),
    urine = list(analyte = "cimetidine", units = "ug", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "healthy adults",
    dose_range = "400 mg cimetidine, single oral dose",
    notes = paste(
      "The simulation was compared against the published 400 mg oral",
      "single-dose profile of Grahnen et al. 1979",
      "(Eur J Clin Pharmacol 16:335-340). Body physiology is the standard",
      "70 kg adult of Davies & Morris 1993 (Table S2), so subject counts,",
      "demographics and covariate distributions do not enter the model."
    )
  )

  ini({
    # ---------------------------------------------------------------
    # Physicochemical and absorption -- Table S4. None of the cimetidine
    # parameters was fitted in this paper: Table S4 cites Burt 2016 for
    # the compound layer, so every value is held constant.
    # ---------------------------------------------------------------
    pka <- fixed(6.9)
    label("Acid dissociation constant (unitless)") # Table S4: pKa 6.9
    ratio_pd_ion_union <- fixed(0.1)
    label("Passive diffusion of the ionised relative to the unionised species (unitless)") # Supplemental Text: lambda set to 0.1 after Yoshikado 2017
    lka <- fixed(log(0.70))
    label("Intestinal absorption rate constant (1/h)") # Table S4: ka 0.70 /h
    ltlag <- fixed(log(0.15))
    label("Intestinal absorption lag time (h)") # Table S4: Tlag 0.15 h
    fafg <- fixed(0.92)
    label("Intestinal availability Fa x Fg (fraction)") # Table S4: FaFg 0.92

    # ---------------------------------------------------------------
    # Distribution -- Table S4. The Kp values are referenced to BLOOD,
    # not plasma, because the cimetidine model carries a single blood
    # compartment.
    # ---------------------------------------------------------------
    fu <- fixed(0.80)
    label("Unbound fraction in plasma (fraction)") # Table S4: fu,cim 0.80
    bpr <- fixed(0.97)
    label("Blood-to-plasma concentration ratio (unitless)") # Table S4: Rb 0.97
    kp_muscle <- fixed(0.86)
    label("Muscle-to-blood concentration ratio (unitless)") # Table S4: Kp,muscle 0.86
    kp_skin <- fixed(0.72)
    label("Skin-to-blood concentration ratio (unitless)") # Table S4: Kp,skin 0.72
    kp_adipose <- fixed(0.24)
    label("Adipose-to-blood concentration ratio (unitless)") # Table S4: Kp,adipose 0.24

    # ---------------------------------------------------------------
    # Liver -- Table S4. Uptake is linear, so there is no hepatic Km.
    # ---------------------------------------------------------------
    ps_act <- fixed(12.0)
    label("Hepatic active uptake clearance (L/h)") # Table S4: PSact 12.0 L/h
    ratio_ps_dif_active <- fixed(1.16)
    label("Hepatic passive-to-active uptake clearance ratio (unitless)") # Table S4: Rdif 1.16
    cl_met_h <- fixed(11.3)
    label("Hepatic metabolic intrinsic clearance (L/h)") # Table S4: CLmet 11.3 L/h

    # ---------------------------------------------------------------
    # Kidney -- Table S4. The Vmax values already carry the relative
    # activity factor of Burt 2016, so they are whole-organ maxima.
    # ---------------------------------------------------------------
    perm_pampa <- fixed(7.9e-5)
    label("Passive permeability from the PAMPA assay (m/h)") # Table S4: Pd 7.9e-5 m/h
    r_oct2 <- fixed(1.32)
    label("OCT2 influx-to-efflux clearance ratio (unitless)") # Table S4: ROCT2,inf/eff 1.32
    km_oct2_um <- fixed(72.6)
    label("OCT2 Michaelis constant for cimetidine (umol/L)") # Table S4: Km,OCT2 72.6 umol/L
    vmax_oct2_umol <- fixed(7265)
    label("OCT2 maximum transport rate (umol/h)") # Table S4: Vmax,OCT2 7,265 umol/h
    km_oat3_um <- fixed(161)
    label("OAT3 Michaelis constant for cimetidine (umol/L)") # Table S4: Km,OAT3 161 umol/L
    vmax_oat3_umol <- fixed(4124)
    label("OAT3 maximum transport rate (umol/h)") # Table S4: Vmax,OAT3 4,124 umol/h
    km_mate_um <- fixed(7.7)
    label("MATE Michaelis constant for cimetidine (umol/L)") # Table S4: Km,MATE 7.7 umol/L
    vmax_mate_umol <- fixed(453)
    label("MATE maximum transport rate (umol/h)") # Table S4: Vmax,MATE 453 umol/h

    # ---------------------------------------------------------------
    # Body physiology -- Table S2 (shared with the metformin model).
    # ---------------------------------------------------------------
    v_blood <- fixed(5.20)
    label("Blood volume (L)") # Table S2: Vblood 5.20 L
    v_hepatocyte <- fixed(1.22)
    label("Hepatocyte volume (L)") # Table S2: VHC 1.22 L
    v_liver_extracellular <- fixed(0.469)
    label("Hepatic extracellular volume (L)") # Table S2: VEH 0.469 L
    v_muscle <- fixed(35.0)
    label("Muscle volume (L)") # Table S2: Vmuscle 35.0 L
    v_skin <- fixed(7.80)
    label("Skin volume (L)") # Table S2: Vskin 7.80 L
    v_adipose <- fixed(10.0)
    label("Adipose volume (L)") # Table S2: Vadipose 10.0 L
    v_kidney <- fixed(0.28)
    label("Kidney volume (L)") # Table S2: Vr 0.28 L
    q_liver <- fixed(87.0)
    label("Hepatic blood flow (L/h)") # Table S2: Qh 87.0 L/h
    q_muscle <- fixed(45.0)
    label("Muscle blood flow (L/h)") # Table S2: Qmuscle 45.0 L/h
    q_skin <- fixed(18.0)
    label("Skin blood flow (L/h)") # Table S2: Qskin 18.0 L/h
    q_adipose <- fixed(15.6)
    label("Adipose blood flow (L/h)") # Table S2: Qadipose 15.6 L/h

    # ---------------------------------------------------------------
    # Kidney physiology -- Table S3 (shared with the metformin model).
    # ---------------------------------------------------------------
    q_kidney <- fixed(74.4)
    label("Renal blood flow (L/h)") # Table S3: Qr 74.4 L/h
    gfr <- fixed(7.50)
    label("Glomerular filtration rate (L/h)") # Table S3: QGFR 7.50 L/h
    q_urine <- fixed(0.06)
    label("Urine flow (L/h)") # Table S3: Qurine 0.06 L/h
    sa_r_pt <- fixed(0.81)
    label("Proximal-tubule basolateral surface area (m^2)") # Table S3: proximal tubule vessel 0.81 m^2
    sa_urine_pt <- fixed(6.1)
    label("Proximal-tubule luminal surface area (m^2)") # Table S3: proximal tubule lumen 6.1 m^2
    sa_r_dt <- fixed(0.21)
    label("Distal-tubule basolateral surface area (m^2)") # Table S3: distal tubule vessel 0.21 m^2
    sa_urine_dt <- fixed(0.21)
    label("Distal-tubule luminal surface area (m^2)") # Table S3: distal tubule lumen 0.21 m^2
    sa_r_cd <- fixed(0.045)
    label("Collecting-duct basolateral surface area (m^2)") # Table S3: collecting duct vessel 0.045 m^2
    sa_urine_cd <- fixed(0.045)
    label("Collecting-duct luminal surface area (m^2)") # Table S3: collecting duct lumen 0.045 m^2
    volt_h <- fixed(-40)
    label("Hepatocyte plasma-membrane potential (mV)") # Table S1: membrane potential -40 mV
    volt_vpt <- fixed(-70)
    label("Proximal-tubule basolateral membrane potential (mV)") # Table S3: proximal tubule vessel -70 mV
    volt_urine_pt <- fixed(-60)
    label("Proximal-tubule luminal membrane potential (mV)") # Table S3: proximal tubule lumen -60 mV
    volt_vdt <- fixed(-60)
    label("Distal-tubule basolateral membrane potential (mV)") # Table S3: distal tubule vessel -60 mV
    volt_urine_dt <- fixed(-50)
    label("Distal-tubule luminal membrane potential (mV)") # Table S3: distal tubule lumen -50 mV
    volt_vcd <- fixed(-70)
    label("Collecting-duct basolateral membrane potential (mV)") # Table S3: collecting duct vessel -70 mV
    volt_urine_cd <- fixed(-30)
    label("Collecting-duct luminal membrane potential (mV)") # Table S3: collecting duct lumen -30 mV
    ph_blood <- fixed(7.4)
    label("Vascular pH (unitless)") # Table S3: vessel pH 7.4
    ph_cell <- fixed(7.2)
    label("Tubular-cell pH (unitless)") # Table S3: cell pH 7.2
    ph_urine_pt <- fixed(7.0)
    label("Proximal-tubule luminal pH (unitless)") # Table S3: proximal tubule lumen pH 7.0
    ph_urine_dt <- fixed(6.7)
    label("Distal-tubule luminal pH (unitless)") # Table S3: distal tubule lumen pH 6.7
    ph_urine_cd <- fixed(6.4)
    label("Collecting-duct luminal pH (unitless)") # Table S3: collecting duct lumen pH 6.4

    propSd <- fixed(0.1)
    label("Proportional residual error (fraction)") # not reported; placeholder
  })

  model({
    fara <- 96485 # Faraday constant, C/mol
    rgas <- 8.314 # gas constant, J/(mol K)
    tabs <- 310 # body temperature, K
    zval <- 1 # cimetidine valence when protonated
    mw <- 252.34 # cimetidine free base, g/mol; converts Km and Vmax from umol to ug

    ka <- exp(lka)
    tlag <- exp(ltlag)

    # --- Henderson-Hasselbalch ionised / unionised fractions at each pH
    #     (Suppl. S2, cimetidine 'Other calculations').
    fr_ion <- 1 / (1 + 10^(ph_blood - pka))
    fr_union <- fr_ion * 10^(ph_blood - pka)
    fc_ion <- 1 / (1 + 10^(ph_cell - pka))
    fc_union <- fc_ion * 10^(ph_cell - pka)
    f_urine_ion_pt <- 1 / (1 + 10^(ph_urine_pt - pka))
    f_urine_union_pt <- f_urine_ion_pt * 10^(ph_urine_pt - pka)
    f_urine_ion_dt <- 1 / (1 + 10^(ph_urine_dt - pka))
    f_urine_union_dt <- f_urine_ion_dt * 10^(ph_urine_dt - pka)
    f_urine_ion_cd <- 1 / (1 + 10^(ph_urine_cd - pka))
    f_urine_union_cd <- f_urine_ion_cd * 10^(ph_urine_cd - pka)

    nh <- zval * volt_h / 1000 * fara / (rgas * tabs)
    enh <- exp(nh)
    nvpt <- zval * volt_vpt / 1000 * fara / (rgas * tabs)
    envpt <- exp(nvpt)
    nu_urine_pt <- zval * volt_urine_pt / 1000 * fara / (rgas * tabs)
    enu_urine_pt <- exp(nu_urine_pt)
    nvdt <- zval * volt_vdt / 1000 * fara / (rgas * tabs)
    envdt <- exp(nvdt)
    nu_urine_dt <- zval * volt_urine_dt / 1000 * fara / (rgas * tabs)
    enu_urine_dt <- exp(nu_urine_dt)
    nvcd <- zval * volt_vcd / 1000 * fara / (rgas * tabs)
    envcd <- exp(nvcd)
    nu_urine_cd <- zval * volt_urine_cd / 1000 * fara / (rgas * tabs)
    enu_urine_cd <- exp(nu_urine_cd)

    # --- Liver: linear uptake, Suppl. Text eqs. (5) and (7) ---
    gamma_h <- (fr_union + ratio_pd_ion_union * fr_ion) / (fc_union + enh * ratio_pd_ion_union * fc_ion)
    ps_h_difinf <- ratio_ps_dif_active * ps_act
    ps_h_difeff <- ps_h_difinf / gamma_h

    # --- Kidney passive diffusion. Pd is measured on the mixture present
    #     at blood pH, so it is first resolved into a unionised
    #     permeability and an ionised permeability lambda times smaller;
    #     each membrane then recombines them at the local pH, with the
    #     ionised component carrying the Goldman potential factor.
    pd_union <- perm_pampa / (fr_ion * ratio_pd_ion_union + fr_union)
    pd_ion <- pd_union * ratio_pd_ion_union
    ps_r_pt_difinf <- pd_union * sa_r_pt * 1000 * fr_union +
      pd_ion * sa_r_pt * 1000 * nvpt / (envpt - 1) * fr_ion
    gamma_r_pt <- (ratio_pd_ion_union * fr_ion + fr_union) / (envpt * ratio_pd_ion_union * fc_ion + fc_union)
    ps_r_pt_difeff <- ps_r_pt_difinf / gamma_r_pt
    ps_urine_pt_difinf <- pd_union * sa_urine_pt * 1000 * f_urine_union_pt +
      pd_ion * sa_urine_pt * 1000 * nu_urine_pt / (enu_urine_pt - 1) * f_urine_ion_pt
    gamma_urine_pt <- (ratio_pd_ion_union * f_urine_ion_pt + f_urine_union_pt) / (enu_urine_pt * ratio_pd_ion_union * fc_ion + fc_union)
    ps_urine_pt_difeff <- ps_urine_pt_difinf / gamma_urine_pt
    ps_r_dt_difinf <- pd_union * sa_r_dt * 1000 * fr_union +
      pd_ion * sa_r_dt * 1000 * nvdt / (envdt - 1) * fr_ion
    gamma_r_dt <- (ratio_pd_ion_union * fr_ion + fr_union) / (envdt * ratio_pd_ion_union * fc_ion + fc_union)
    ps_r_dt_difeff <- ps_r_dt_difinf / gamma_r_dt
    ps_urine_dt_difinf <- pd_union * sa_urine_dt * 1000 * f_urine_union_dt +
      pd_ion * sa_urine_dt * 1000 * nu_urine_dt / (enu_urine_dt - 1) * f_urine_ion_dt
    gamma_urine_dt <- (ratio_pd_ion_union * f_urine_ion_dt + f_urine_union_dt) / (enu_urine_dt * ratio_pd_ion_union * fc_ion + fc_union)
    ps_urine_dt_difeff <- ps_urine_dt_difinf / gamma_urine_dt
    ps_r_cd_difinf <- pd_union * sa_r_cd * 1000 * fr_union +
      pd_ion * sa_r_cd * 1000 * nvcd / (envcd - 1) * fr_ion
    gamma_r_cd <- (ratio_pd_ion_union * fr_ion + fr_union) / (envcd * ratio_pd_ion_union * fc_ion + fc_union)
    ps_r_cd_difeff <- ps_r_cd_difinf / gamma_r_cd
    ps_urine_cd_difinf <- pd_union * sa_urine_cd * 1000 * f_urine_union_cd +
      pd_ion * sa_urine_cd * 1000 * nu_urine_cd / (enu_urine_cd - 1) * f_urine_ion_cd
    gamma_urine_cd <- (ratio_pd_ion_union * f_urine_ion_cd + f_urine_union_cd) / (enu_urine_cd * ratio_pd_ion_union * fc_ion + fc_union)
    ps_urine_cd_difeff <- ps_urine_cd_difinf / gamma_urine_cd

    # --- Transporter Km and Vmax converted from umol to ug. The
    #     published conversion line additionally multiplies both by the
    #     unbound and ionised fractions; because that factor cancels in
    #     Vmax / Km it changes only where the carrier saturates, and as
    #     printed it is dimensionally inconsistent with the unbound,
    #     ionised driving concentrations used below. The in vitro Km is
    #     therefore used on its own scale. See vignette Errata.
    km_oct2 <- km_oct2_um * mw
    vmax_oct2 <- vmax_oct2_umol * mw
    km_oat3 <- km_oat3_um * mw
    vmax_oat3 <- vmax_oat3_umol * mw
    km_mate <- km_mate_um * mw
    vmax_mate <- vmax_mate_umol * mw

    q_urine1 <- gfr
    dqu <- (gfr - q_urine) / 5
    q_urine2 <- q_urine1 - dqu
    q_urine3 <- q_urine2 - dqu
    q_urine4 <- q_urine3 - dqu
    q_urine5 <- q_urine4 - dqu
    q_urine6 <- q_urine
    qr1 <- q_kidney - q_urine1
    qr2 <- qr1 + dqu
    qr3 <- qr2 + dqu
    qr4 <- qr3 + dqu
    qr5 <- qr4 + dqu
    qr6 <- q_kidney - q_urine6

    vr_b <- 0.30 * v_kidney
    vr_cell <- 0.24 * v_kidney
    vr_urine <- 0.46 * v_kidney
    v_glom_b <- 5 / 129 * vr_b
    v_pt_b <- 17 / 129 * vr_b
    v_dt_b <- 11 / 129 * vr_b
    v_cd_b <- 62 / 129 * vr_b
    v_glom_urine <- 5 / 129 * vr_urine
    v_pt_urine <- 17 / 129 * vr_urine
    v_dt_urine <- 11 / 129 * vr_urine
    v_cd_urine <- 62 / 129 * vr_urine
    v_pt_c <- 17 / 124 * vr_cell
    v_dt_c <- 11 / 124 * vr_cell
    v_cd_c <- 62 / 124 * vr_cell

    c_blood <- blood / v_blood
    c_muscle <- muscle / v_muscle
    c_skin <- skin / v_skin
    c_adipose <- adipose / v_adipose
    c_eh <- is_liver / v_liver_extracellular
    c_hc <- int_liver / v_hepatocyte
    c_glom_b <- glom_b / v_glom_b
    c_glom_urine <- glom_urine / v_glom_urine
    c_pt1_b <- pt1_b / (v_pt_b / 3)
    c_pt2_b <- pt2_b / (v_pt_b / 3)
    c_pt3_b <- pt3_b / (v_pt_b / 3)
    c_pt1_c <- pt1_c / (v_pt_c / 3)
    c_pt2_c <- pt2_c / (v_pt_c / 3)
    c_pt3_c <- pt3_c / (v_pt_c / 3)
    c_pt1_urine <- pt1_urine / (v_pt_urine / 3)
    c_pt2_urine <- pt2_urine / (v_pt_urine / 3)
    c_pt3_urine <- pt3_urine / (v_pt_urine / 3)
    c_dt_b <- dt_b / v_dt_b
    c_dt_c <- dt_c / v_dt_c
    c_dt_urine <- dt_urine / v_dt_urine
    c_cd_b <- cd_b / v_cd_b
    c_cd_c <- cd_c / v_cd_c
    c_cd_urine <- cd_urine / v_cd_urine

    # --- Unbound, ionised concentrations drive the renal carriers ---
    c_pt1_b_ionized_unbound <- fu * fr_ion * c_pt1_b / bpr
    c_pt2_b_ionized_unbound <- fu * fr_ion * c_pt2_b / bpr
    c_pt3_b_ionized_unbound <- fu * fr_ion * c_pt3_b / bpr
    c_pt1_c_ionized_unbound <- fc_ion * c_pt1_c
    c_pt2_c_ionized_unbound <- fc_ion * c_pt2_c
    c_pt3_c_ionized_unbound <- fc_ion * c_pt3_c
    jo2_1 <- vmax_oct2 / 3 * (c_pt1_b_ionized_unbound / (km_oct2 + c_pt1_b_ionized_unbound) - c_pt1_c_ionized_unbound * envpt / r_oct2 / (km_oct2 + c_pt1_c_ionized_unbound))
    jo2_2 <- vmax_oct2 / 3 * (c_pt2_b_ionized_unbound / (km_oct2 + c_pt2_b_ionized_unbound) - c_pt2_c_ionized_unbound * envpt / r_oct2 / (km_oct2 + c_pt2_c_ionized_unbound))
    jo2_3 <- vmax_oct2 / 3 * (c_pt3_b_ionized_unbound / (km_oct2 + c_pt3_b_ionized_unbound) - c_pt3_c_ionized_unbound * envpt / r_oct2 / (km_oct2 + c_pt3_c_ionized_unbound))
    joat_1 <- vmax_oat3 / 3 * c_pt1_b_ionized_unbound / (km_oat3 + c_pt1_b_ionized_unbound)
    joat_2 <- vmax_oat3 / 3 * c_pt2_b_ionized_unbound / (km_oat3 + c_pt2_b_ionized_unbound)
    joat_3 <- vmax_oat3 / 3 * c_pt3_b_ionized_unbound / (km_oat3 + c_pt3_b_ionized_unbound)
    jmate_1 <- vmax_mate / 3 * c_pt1_c_ionized_unbound / (km_mate + c_pt1_c_ionized_unbound)
    jmate_2 <- vmax_mate / 3 * c_pt2_c_ionized_unbound / (km_mate + c_pt2_c_ionized_unbound)
    jmate_3 <- vmax_mate / 3 * c_pt3_c_ionized_unbound / (km_mate + c_pt3_c_ionized_unbound)

    # --- Absorption: one intestinal compartment emptying at ka / FaFg,
    #     of which ka is absorbed and the remainder lost to faeces.
    d/dt(intestine) <- -ka / fafg * intestine
    alag(intestine) <- tlag
    d/dt(a_feces) <- ka * (1 - fafg) / fafg * intestine

    d/dt(blood) <- q_liver * c_eh + qr6 * c_cd_b - q_liver * c_blood - q_kidney * c_blood -
      q_muscle * (c_blood - c_muscle / kp_muscle) -
      q_skin * (c_blood - c_skin / kp_skin) -
      q_adipose * (c_blood - c_adipose / kp_adipose)
    d/dt(muscle) <- q_muscle * (c_blood - c_muscle / kp_muscle)
    d/dt(skin) <- q_skin * (c_blood - c_skin / kp_skin)
    d/dt(adipose) <- q_adipose * (c_blood - c_adipose / kp_adipose)

    d/dt(is_liver) <- ka * intestine + q_liver * (c_blood - c_eh) + ps_h_difeff * c_hc -
      fu * (ps_h_difinf + ps_act) * c_eh / bpr
    d/dt(int_liver) <- fu * (ps_h_difinf + ps_act) * c_eh / bpr -
      ps_h_difeff * c_hc - cl_met_h * c_hc
    d/dt(a_metab) <- cl_met_h * c_hc

    d/dt(glom_b) <- q_kidney * c_blood - qr1 * c_glom_b - fu * q_urine1 * c_glom_b / bpr
    d/dt(glom_urine) <- gfr * (fu * c_glom_b / bpr - c_glom_urine)

    d/dt(pt1_b) <- qr1 * c_glom_b + ps_r_pt_difeff / 3 * c_pt1_c - jo2_1 - joat_1 -
      ps_r_pt_difinf / 3 * fu * c_pt1_b / bpr - qr2 * c_pt1_b
    d/dt(pt2_b) <- qr2 * c_pt1_b + ps_r_pt_difeff / 3 * c_pt2_c - jo2_2 - joat_2 -
      ps_r_pt_difinf / 3 * fu * c_pt2_b / bpr - qr3 * c_pt2_b
    d/dt(pt3_b) <- qr3 * c_pt2_b + ps_r_pt_difeff / 3 * c_pt3_c - jo2_3 - joat_3 -
      ps_r_pt_difinf / 3 * fu * c_pt3_b / bpr - qr4 * c_pt3_b
    d/dt(pt1_c) <- jo2_1 + joat_1 + ps_r_pt_difinf / 3 * fu * c_pt1_b / bpr +
      ps_urine_pt_difinf / 3 * c_pt1_urine - ps_r_pt_difeff / 3 * c_pt1_c -
      jmate_1 - ps_urine_pt_difeff / 3 * c_pt1_c
    d/dt(pt2_c) <- jo2_2 + joat_2 + ps_r_pt_difinf / 3 * fu * c_pt2_b / bpr +
      ps_urine_pt_difinf / 3 * c_pt2_urine - ps_r_pt_difeff / 3 * c_pt2_c -
      jmate_2 - ps_urine_pt_difeff / 3 * c_pt2_c
    d/dt(pt3_c) <- jo2_3 + joat_3 + ps_r_pt_difinf / 3 * fu * c_pt3_b / bpr +
      ps_urine_pt_difinf / 3 * c_pt3_urine - ps_r_pt_difeff / 3 * c_pt3_c -
      jmate_3 - ps_urine_pt_difeff / 3 * c_pt3_c
    d/dt(pt1_urine) <- q_urine1 * c_glom_urine + jmate_1 + ps_urine_pt_difeff / 3 * c_pt1_c -
      ps_urine_pt_difinf / 3 * c_pt1_urine - q_urine2 * c_pt1_urine
    d/dt(pt2_urine) <- q_urine2 * c_pt1_urine + jmate_2 + ps_urine_pt_difeff / 3 * c_pt2_c -
      ps_urine_pt_difinf / 3 * c_pt2_urine - q_urine3 * c_pt2_urine
    d/dt(pt3_urine) <- q_urine3 * c_pt2_urine + jmate_3 + ps_urine_pt_difeff / 3 * c_pt3_c -
      ps_urine_pt_difinf / 3 * c_pt3_urine - q_urine4 * c_pt3_urine

    d/dt(dt_b) <- qr4 * c_pt3_b + ps_r_dt_difeff * c_dt_c -
      ps_r_dt_difinf * fu * c_dt_b / bpr - qr5 * c_dt_b
    d/dt(dt_c) <- ps_r_dt_difinf * fu * c_dt_b / bpr + ps_urine_dt_difinf * c_dt_urine -
      ps_r_dt_difeff * c_dt_c - ps_urine_dt_difeff * c_dt_c
    d/dt(dt_urine) <- q_urine4 * c_pt3_urine + ps_urine_dt_difeff * c_dt_c - ps_urine_dt_difinf * c_dt_urine - q_urine5 * c_dt_urine

    d/dt(cd_b) <- qr5 * c_dt_b + ps_r_cd_difeff * c_cd_c -
      ps_r_cd_difinf * fu * c_cd_b / bpr - qr6 * c_cd_b
    d/dt(cd_c) <- ps_r_cd_difinf * fu * c_cd_b / bpr + ps_urine_cd_difinf * c_cd_urine -
      ps_r_cd_difeff * c_cd_c - ps_urine_cd_difeff * c_cd_c
    d/dt(cd_urine) <- q_urine5 * c_dt_urine + ps_urine_cd_difeff * c_cd_c - ps_urine_cd_difinf * c_cd_urine - q_urine6 * c_cd_urine
    d/dt(urine) <- q_urine6 * c_cd_urine

    # --- Observations. Cc is plasma, which is what Figure 2i plots;
    #     Cb is the whole-blood concentration the ODEs carry.
    Cc <- c_blood / bpr
    Cb <- c_blood
    Cc ~ prop(propSd)
  })
}
