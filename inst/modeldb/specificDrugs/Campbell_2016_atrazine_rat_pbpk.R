Campbell_2016_atrazine_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat, female Sprague-Dawley). PBPK (whole-body,",
    "flow-limited, eleven tissues per chemical) toxicokinetic model for",
    "atrazine (ATZ) and its chlorotriazine metabolites",
    "deisopropylatrazine (DIA), deethylatrazine (DEA) and",
    "diaminochlorotriazine (DACT), re-parameterised by Campbell et al.",
    "2016 from McMullin et al. 2007. Oral uptake is a two-compartment",
    "empirical model (Oral 1 = insoluble ATZ bound to methylcellulose or",
    "food; Oral 2 = dissolved ATZ with first-order gut metabolism to DIA",
    "and DEA). Each of the four chemicals distributes flow-limited into",
    "liver, brain, pituitary, hypothalamus, fat, mammary, gonad, adrenal",
    "and lumped rapidly/slowly perfused tissues (all tissue:blood",
    "partition coefficients 0.7). Hepatic oxidation of ATZ to DIA/DEA and",
    "of DIA/DEA to DACT is saturable (Michaelis-Menten) with competitive",
    "inhibition among ATZ, DIA and DEA; each chemical also undergoes a",
    "first-order thiol/conjugation (other) clearance from liver. DIA, DEA",
    "and DACT are cleared into urine; DACT additionally binds covalently",
    "to serum albumin (rat only) to reproduce the 14C total-radioactivity",
    "terminal phase. Deterministic typical-value model: the publication",
    "reports no IIV and no residual error, so every parameter is fixed().",
    "Validated against 4-day repeated gavage (3/10/50 mg/kg/day) and",
    "dietary (30/100/500 ppm) plasma time-courses (Figs 5-6).",
    sep = " "
  )
  reference <- paste(
    "Campbell JL Jr, Andersen ME, Hinderliter PM, Yi KD, Pastoor TP,",
    "Breckenridge CB, Clewell HJ 3rd. PBPK Model for Atrazine and Its",
    "Chlorotriazine Metabolites in Rat and Human.",
    "Toxicol Sci. 2016 Mar;150(2):441-453. doi:10.1093/toxsci/kfw014.",
    "PMID:26794140; PMCID:PMC4809456.",
    "Physiological parameters Table 1; in vitro metabolism Table 2;",
    "oral-uptake and metabolic rate constants Table 3; steady-state",
    "human plasma/urine and biomonitoring equivalents Table 5; the ACSL",
    "model code is Supplementary Appendix 1.",
    sep = " "
  )
  vignette <- "Campbell_2016_atrazine"

  dosing <- c("or1_atra", "or2_atra", "or2_dia", "or2_dea", "or2_dact")

  paper_specific_compartments <- c(
    "or1_atra",
    "or2_atra",
    "or2_dia",
    "or2_dea",
    "or2_dact",
    "atra_blood",
    "atra_liver",
    "atra_brain",
    "atra_pit",
    "atra_hypo",
    "atra_fat",
    "atra_mamm",
    "atra_gonad",
    "atra_adrenal",
    "atra_rp",
    "atra_sp",
    "dia_blood",
    "dia_liver",
    "dia_brain",
    "dia_pit",
    "dia_hypo",
    "dia_fat",
    "dia_mamm",
    "dia_gonad",
    "dia_adrenal",
    "dia_rp",
    "dia_sp",
    "dea_blood",
    "dea_liver",
    "dea_brain",
    "dea_pit",
    "dea_hypo",
    "dea_fat",
    "dea_mamm",
    "dea_gonad",
    "dea_adrenal",
    "dea_rp",
    "dea_sp",
    "dact_blood",
    "dact_liver",
    "dact_brain",
    "dact_pit",
    "dact_hypo",
    "dact_fat",
    "dact_mamm",
    "dact_gonad",
    "dact_adrenal",
    "dact_rp",
    "dact_sp",
    "dact_alb",
    "dact_alb_elim",
    "ae_dia",
    "ae_dea",
    "ae_dact"
  )

  compartmentData <- list(
    or1_atra = list(
      analyte = "Atrazine, insoluble (methylcellulose/food-bound) oral pool",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    or2_atra = list(
      analyte = "Atrazine, free (dissolved) oral pool with gut metabolism",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    or2_dia = list(
      analyte = "Deisopropylatrazine (DIA), free oral pool",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    or2_dea = list(
      analyte = "Deethylatrazine (DEA), free oral pool",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    or2_dact = list(
      analyte = "Diaminochlorotriazine (DACT), free oral pool",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    atra_blood = list(
      analyte = "Atrazine, blood (venous = arterial pool)",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    atra_liver = list(analyte = "Atrazine, liver", units = "umol", specimen = "tissue", verified = TRUE),
    atra_brain = list(analyte = "Atrazine, brain", units = "umol", specimen = "tissue", verified = TRUE),
    atra_pit = list(analyte = "Atrazine, pituitary", units = "umol", specimen = "tissue", verified = TRUE),
    atra_hypo = list(analyte = "Atrazine, hypothalamus", units = "umol", specimen = "tissue", verified = TRUE),
    atra_fat = list(analyte = "Atrazine, fat", units = "umol", specimen = "tissue", verified = TRUE),
    atra_mamm = list(analyte = "Atrazine, mammary", units = "umol", specimen = "tissue", verified = TRUE),
    atra_gonad = list(
      analyte = "Atrazine, gonad (testes/ovaries)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    atra_adrenal = list(analyte = "Atrazine, adrenal", units = "umol", specimen = "tissue", verified = TRUE),
    atra_rp = list(analyte = "Atrazine, rapidly perfused tissue", units = "umol", specimen = "tissue", verified = TRUE),
    atra_sp = list(analyte = "Atrazine, slowly perfused tissue", units = "umol", specimen = "tissue", verified = TRUE),
    dia_blood = list(
      analyte = "Deisopropylatrazine (DIA), blood (venous = arterial pool)",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    dia_liver = list(
      analyte = "Deisopropylatrazine (DIA), liver",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dia_brain = list(
      analyte = "Deisopropylatrazine (DIA), brain",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dia_pit = list(
      analyte = "Deisopropylatrazine (DIA), pituitary",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dia_hypo = list(
      analyte = "Deisopropylatrazine (DIA), hypothalamus",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dia_fat = list(analyte = "Deisopropylatrazine (DIA), fat", units = "umol", specimen = "tissue", verified = TRUE),
    dia_mamm = list(
      analyte = "Deisopropylatrazine (DIA), mammary",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dia_gonad = list(
      analyte = "Deisopropylatrazine (DIA), gonad (testes/ovaries)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dia_adrenal = list(
      analyte = "Deisopropylatrazine (DIA), adrenal",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dia_rp = list(
      analyte = "Deisopropylatrazine (DIA), rapidly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dia_sp = list(
      analyte = "Deisopropylatrazine (DIA), slowly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dea_blood = list(
      analyte = "Deethylatrazine (DEA), blood (venous = arterial pool)",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    dea_liver = list(analyte = "Deethylatrazine (DEA), liver", units = "umol", specimen = "tissue", verified = TRUE),
    dea_brain = list(analyte = "Deethylatrazine (DEA), brain", units = "umol", specimen = "tissue", verified = TRUE),
    dea_pit = list(analyte = "Deethylatrazine (DEA), pituitary", units = "umol", specimen = "tissue", verified = TRUE),
    dea_hypo = list(
      analyte = "Deethylatrazine (DEA), hypothalamus",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dea_fat = list(analyte = "Deethylatrazine (DEA), fat", units = "umol", specimen = "tissue", verified = TRUE),
    dea_mamm = list(analyte = "Deethylatrazine (DEA), mammary", units = "umol", specimen = "tissue", verified = TRUE),
    dea_gonad = list(
      analyte = "Deethylatrazine (DEA), gonad (testes/ovaries)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dea_adrenal = list(
      analyte = "Deethylatrazine (DEA), adrenal",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dea_rp = list(
      analyte = "Deethylatrazine (DEA), rapidly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dea_sp = list(
      analyte = "Deethylatrazine (DEA), slowly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dact_blood = list(
      analyte = "Diaminochlorotriazine (DACT), blood (venous = arterial pool)",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    dact_liver = list(
      analyte = "Diaminochlorotriazine (DACT), liver",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dact_brain = list(
      analyte = "Diaminochlorotriazine (DACT), brain",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dact_pit = list(
      analyte = "Diaminochlorotriazine (DACT), pituitary",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dact_hypo = list(
      analyte = "Diaminochlorotriazine (DACT), hypothalamus",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dact_fat = list(
      analyte = "Diaminochlorotriazine (DACT), fat",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dact_mamm = list(
      analyte = "Diaminochlorotriazine (DACT), mammary",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dact_gonad = list(
      analyte = "Diaminochlorotriazine (DACT), gonad (testes/ovaries)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dact_adrenal = list(
      analyte = "Diaminochlorotriazine (DACT), adrenal",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dact_rp = list(
      analyte = "Diaminochlorotriazine (DACT), rapidly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dact_sp = list(
      analyte = "Diaminochlorotriazine (DACT), slowly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    dact_alb = list(
      analyte = "Diaminochlorotriazine (DACT) covalently bound to serum albumin",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    dact_alb_elim = list(
      analyte = "Diaminochlorotriazine (DACT), cumulative albumin-bound amount eliminated",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    ae_dia = list(
      analyte = "Deisopropylatrazine (DIA), cumulative amount excreted in urine",
      units = "umol",
      specimen = "urine",
      verified = TRUE
    ),
    ae_dea = list(
      analyte = "Deethylatrazine (DEA), cumulative amount excreted in urine",
      units = "umol",
      specimen = "urine",
      verified = TRUE
    ),
    ae_dact = list(
      analyte = "Diaminochlorotriazine (DACT), cumulative amount excreted in urine",
      units = "umol",
      specimen = "urine",
      verified = TRUE
    )
  )

  paper_specific_parameters <- c(
    "clr_dactc",
    "clr_deac",
    "clr_diac",
    "kalbc",
    "kaor2_atrac",
    "kaor2_dactc",
    "kaor2_deac",
    "kaor2_diac",
    "kdaalbc",
    "kelim_atrac",
    "kelim_dactc",
    "kelim_deac",
    "kelim_diac",
    "kor1_or2c",
    "qhtlc",
    "qpitc",
    "vhtlc",
    "vmaxc_atra_dea",
    "vmaxc_atra_dia",
    "vmaxc_dea",
    "vmaxc_dia",
    "vpitc"
  )
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "ug/L",
    amount = "umol",
    weight = "kg"
  )

  population <- list(
    species = "rat (female Sprague-Dawley)",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = "healthy",
    dose_range = paste(
      "Validation: 4 daily oral gavage doses of 3, 10 or 50 mg/kg/day",
      "(Fig 5) and continuous dietary exposure at 30, 100 or 500 ppm",
      "(average 3, 9, 43 mg/kg/day; Fig 6), sampled to 192 h; single",
      "30 mg/kg 14C gavage for total radioactivity (Fig 8).",
      sep = " "
    ),
    notes = paste(
      "Deterministic PBPK (n_subjects = 0). Physiological parameters from",
      "Brown et al. 1997 and ICRP 2002 (Table 1, rat column / Appendix 1",
      "Part C). Metabolic rate constants were scaled from in vitro rat",
      "hepatocyte assays (Table 2) by hepatocellularity (Eq. 1). The",
      "gavage dose splits into an insoluble (Oral 1) and a soluble",
      "(Oral 2) fraction at a solubility threshold of 2400 ug/kg; urine",
      "concentrations use a urine production of 57 mL/kg/day (Appendix 1",
      "Part C VOLUC).",
      sep = " "
    )
  )

  ini({
    # ==================================================================
    # Physiological parameters -- Table 1 (human / rat columns) and ACSL Appendix 1 Parts B/C.
    # ==================================================================
    bw <- fixed(0.25)
    label("Body weight (kg)") # Appendix 1 Part C / Table 1 rat BW = 0.25
    fvol_liver <- fixed(0.034)
    label("Liver volume, fraction of body weight (L/kg)") # Table 1 VLC
    fvol_brain <- fixed(0.006)
    label("Brain volume, fraction of body weight (L/kg)") # Table 1 VBRC
    vpitc <- fixed(8.2e-06)
    label("Pituitary volume, fraction of body weight (L/kg)") # Table 1 VPITC (rat uses human value, Appendix 1 Part C)
    vhtlc <- fixed(1.45e-05)
    label("Hypothalamus volume, fraction of body weight (L/kg)") # Appendix 1 Parts B/C VHTLC (Table 1 lists 1.04e-5 rat / 1.4e-5 human)
    fvol_fat <- fixed(0.07)
    label("Fat volume, fraction of body weight (L/kg)") # Table 1 VFC
    fvol_mammary <- fixed(0.01)
    label("Mammary volume, fraction of body weight (L/kg)") # Table 1 VMAC
    fvol_gonad <- fixed(0.0063)
    label("Gonad (testes/ovaries) volume, fraction of body weight (L/kg)") # Table 1 VROC
    fvol_adrenal <- fixed(0.0002)
    label("Adrenal volume, fraction of body weight (L/kg)") # Table 1 VADC
    fvol_rapidly_perfused <- fixed(0.25)
    label("Rapidly perfused lumped-volume coefficient (L/kg)") # Table 1 VRPC = 0.25 (lumped remainder: 0.25*BW minus named rapidly-perfused organs)
    fvol_rapidly_and_slowly_perfused <- fixed(0.91)
    label("Slowly perfused lumped-volume coefficient (L/kg)") # Table 1 VSPC = 0.91 (lumped remainder)
    fvol_blood <- fixed(0.074)
    label("Blood volume, fraction of body weight (L/kg)") # Table 1 VBLC
    qcc <- fixed(18.7)
    label("Cardiac output coefficient (L/h/kg^0.75)") # Table 1 QCC
    fq_liver <- fixed(0.174)
    label("Liver blood flow, fraction of cardiac output (unitless)") # Table 1 QLC
    fq_brain <- fixed(0.02)
    label("Brain blood flow, fraction of cardiac output (unitless)") # Table 1 QBRC
    qpitc <- fixed(2.73e-05)
    label("Pituitary blood flow, fraction of cardiac output (unitless)") # Table 1 QPITC
    qhtlc <- fixed(4.83e-05)
    label("Hypothalamus blood flow, fraction of cardiac output (unitless)") # Table 1 QHTLC
    fq_fat <- fixed(0.07)
    label("Fat blood flow, fraction of cardiac output (unitless)") # Table 1 QFC
    fq_mammary <- fixed(0.002)
    label("Mammary blood flow, fraction of cardiac output (unitless)") # Appendix 1 Part C QMAC = 0.002 (Table 1 lists 0.0002; code value used)
    fq_gonad <- fixed(0.0005)
    label("Gonad blood flow, fraction of cardiac output (unitless)") # Table 1 QROC
    fq_adrenal <- fixed(0.003)
    label("Adrenal blood flow, fraction of cardiac output (unitless)") # Table 1 QADC
    fq_slowly_perfused <- fixed(0.19)
    label("Slowly perfused blood flow, fraction of cardiac output (unitless)") # Table 1 QSPC
    fq_all_tissues <- fixed(1.0)
    label("Rapidly perfused blood flow coefficient (unitless)") # Table 1 QRPC = 1 (remainder of cardiac output)
    # ==================================================================
    # Chemical-specific parameters -- Table 3 (molecular weights, metabolism, clearance) and Appendix 1.
    # ==================================================================
    mw_atra <- fixed(215.0)
    label("Molecular weight of atrazine (ug/umol)") # Appendix 1 MWATRA
    mw_dia <- fixed(187.0)
    label("Molecular weight of DIA (ug/umol)") # Appendix 1 MWISO
    mw_dea <- fixed(173.0)
    label("Molecular weight of DEA (ug/umol)") # Appendix 1 MWETHYL
    mw_dact <- fixed(145.0)
    label("Molecular weight of DACT (ug/umol)") # Appendix 1 MWDACT
    kp_tissue_atra <- fixed(0.7)
    label("Atrazine tissue:blood partition coefficient, all tissues (unitless)") # Methods: all partition coefficients 0.7 (Tremblay 2012)
    kp_tissue_dia <- fixed(0.7)
    label("DIA tissue:blood partition coefficient, all tissues (unitless)") # Methods: all partition coefficients 0.7
    kp_tissue_dea <- fixed(0.7)
    label("DEA tissue:blood partition coefficient, all tissues (unitless)") # Methods: all partition coefficients 0.7
    kp_tissue_dact <- fixed(0.7)
    label("DACT tissue:blood partition coefficient, all tissues (unitless)") # Methods: all partition coefficients 0.7
    km_atra <- fixed(30.0)
    label("Michaelis affinity constant, atrazine oxidation (umol/L)") # Table 3 KMATRA
    km_dia <- fixed(13.0)
    label("Michaelis affinity constant, DIA oxidation (umol/L)") # Table 3 KMISO
    km_dea <- fixed(13.0)
    label("Michaelis affinity constant, DEA oxidation (umol/L)") # Table 3 KMETHYL
    vmaxc_atra_dia <- fixed(202.5)
    label("Vmax coefficient, atrazine to DIA in liver (umol/h/kg^0.75)") # Table 3 VMAXCATRAI (human 188.2 / rat 202.5)
    vmaxc_atra_dea <- fixed(236.3)
    label("Vmax coefficient, atrazine to DEA in liver (umol/h/kg^0.75)") # Table 3 VMAXCATRAE (human 752.6 / rat 236.3)
    vmaxc_dia <- fixed(13.5)
    label("Vmax coefficient, DIA to DACT in liver (umol/h/kg^0.75)") # Table 3 VMAXCISO (human 25.1 / rat 13.5)
    vmaxc_dea <- fixed(25.3)
    label("Vmax coefficient, DEA to DACT in liver (umol/h/kg^0.75)") # Table 3 VMAXCETHYL (human 25.1 / rat 25.3)
    kelim_atrac <- fixed(41.01)
    label("Atrazine first-order 'other' clearance coefficient from liver (1/h*kg^0.25)") # Table 3 KELIMATRAC
    kelim_diac <- fixed(48.4)
    label("DIA first-order 'other' clearance coefficient from liver (1/h*kg^0.25)") # Table 3 KELIMISOC
    kelim_deac <- fixed(7.071)
    label("DEA first-order 'other' clearance coefficient from liver (1/h*kg^0.25)") # Table 3 KELIMETHYLC
    kelim_dactc <- fixed(1.191)
    label("DACT first-order 'other' clearance coefficient from liver (1/h*kg^0.25)") # Table 3 KELIMDAC (human 20.6 / rat 1.191)
    clr_diac <- fixed(0.0016)
    label("DIA urinary clearance coefficient (L/h/kg^0.75)") # Table 3 CLRISOC (human 0.2 / rat 0.0016)
    clr_deac <- fixed(0.0053)
    label("DEA urinary clearance coefficient (L/h/kg^0.75)") # Table 3 CLRDEAC (human 0.2 / rat 0.0053)
    clr_dactc <- fixed(0.0521)
    label("DACT urinary clearance coefficient (L/h/kg^0.75)") # Table 3 CLRDAC (human 0.069 / rat 0.0521)
    # ==================================================================
    # Oral absorption parameters -- Table 3 (body-weight scaled by 1/BW^0.25).
    # ==================================================================
    kor1_or2c <- fixed(0.181)
    label("Atrazine transfer coefficient, Oral 1 to Oral 2 (1/h*kg^0.25)") # Table 3 KSTDUOATRAC
    kaor2_atrac <- fixed(0.09)
    label("Atrazine absorption coefficient from Oral 2 (1/h*kg^0.25)") # Table 3 KADUOATRAC
    kaor2_diac <- fixed(0.8)
    label("DIA absorption coefficient from Oral 2 (1/h*kg^0.25)") # Table 3 KADUOISOC
    kaor2_deac <- fixed(0.6)
    label("DEA absorption coefficient from Oral 2 (1/h*kg^0.25)") # Table 3 KADUOETHYLC
    kaor2_dactc <- fixed(0.6)
    label("DACT absorption coefficient from Oral 2 (1/h*kg^0.25)") # Table 3 KADUODAC
    kmet_atra_dia_or2c <- fixed(0.917)
    label("Gut metabolism coefficient, atrazine to DIA in Oral 2 (1/h*kg^0.25)") # Table 3 KMETATRA_ISO_OR2C (human 1.05 / rat 0.917)
    kmet_atra_dea_or2c <- fixed(0.393)
    label("Gut metabolism coefficient, atrazine to DEA in Oral 2 (1/h*kg^0.25)") # Table 3 KMETATRA_ETHYL_OR2C (human 0.26 / rat 0.393)
    # ==================================================================
    # DACT covalent binding to serum albumin -- rat only (human = 0; absorbed into KELIMDAC).
    # ==================================================================
    kdaalbc <- fixed(0.016)
    label("DACT-to-albumin covalent binding coefficient (1/h*kg^0.25)") # Table 3 KDAALBC rat = 0.016 (Appendix 1 Part C literal 0.01 conflicts; Table 3 and the 46 h half-life agree on this mapping)
    kalbc <- fixed(0.01)
    label("Serum-albumin turnover coefficient for bound DACT (1/h*kg^0.25)") # Table 3 KALBC rat = 0.01 (albumin t1/2 ~46 h; Appendix 1 Part C literal 0.016 conflicts)
  })

  model({
    # ---------------------------------------------------------------
    # Allometric scaling (ACSL INITIAL block). Volumes in L, flows in
    # L/h. Rapidly/slowly perfused are the lumped remainders.
    # ---------------------------------------------------------------
    vl <- fvol_liver * bw
    vbr <- fvol_brain * bw
    vpit <- vpitc * bw
    vhtl <- vhtlc * bw
    vf <- fvol_fat * bw
    vma <- fvol_mammary * bw
    vro <- fvol_gonad * bw
    vad <- fvol_adrenal * bw
    vrp <- fvol_rapidly_perfused * bw - vl - vbr - vhtl - vro - vad
    vsp <- (fvol_rapidly_and_slowly_perfused - fvol_rapidly_perfused) * bw - vpit - vf - vma
    vbl <- fvol_blood * bw

    qc <- qcc * bw^0.75
    ql <- fq_liver * qc
    qbr <- fq_brain * qc
    qpit <- qpitc * qc
    qhtl <- qhtlc * qc
    qf <- fq_fat * qc
    qma <- fq_mammary * qc
    qro <- fq_gonad * qc
    qad <- fq_adrenal * qc
    qsp <- fq_slowly_perfused * qc
    qrp <- fq_all_tissues * qc - ql - qbr - qpit - qhtl - qf - qsp - qma - qro - qad

    # ---- body-weight scaled rate constants ----
    kor1_or2 <- kor1_or2c / bw^0.25
    kaor2_atra <- kaor2_atrac / bw^0.25
    kaor2_dia <- kaor2_diac / bw^0.25
    kaor2_dea <- kaor2_deac / bw^0.25
    kaor2_dact <- kaor2_dactc / bw^0.25
    kmet_atra_dia_or2 <- kmet_atra_dia_or2c / bw^0.25
    kmet_atra_dea_or2 <- kmet_atra_dea_or2c / bw^0.25
    vmax_atra_dia <- vmaxc_atra_dia * bw^0.75
    vmax_atra_dea <- vmaxc_atra_dea * bw^0.75
    vmax_dia <- vmaxc_dia * bw^0.75
    vmax_dea <- vmaxc_dea * bw^0.75
    kelim_atra <- kelim_atrac / bw^0.25
    kelim_dia <- kelim_diac / bw^0.25
    kelim_dea <- kelim_deac / bw^0.25
    kelim_dact <- kelim_dactc / bw^0.25
    clr_dia <- clr_diac * bw^0.75
    clr_dea <- clr_deac * bw^0.75
    clr_dact <- clr_dactc * bw^0.75
    kalb <- kalbc / bw^0.25
    kdaalb <- kdaalbc / bw^0.25

    # ---- blood concentrations (umol/L); arterial = venous (CA = CV) ----
    catra <- atra_blood / vbl
    cdia <- dia_blood / vbl
    cdea <- dea_blood / vbl
    cdact <- dact_blood / vbl

    # ---- liver concentrations and venous-effluent conc (= C / partition) ----
    cl_atra <- atra_liver / vl
    cvl_atra <- cl_atra / kp_tissue_atra
    cl_dia <- dia_liver / vl
    cvl_dia <- cl_dia / kp_tissue_dia
    cl_dea <- dea_liver / vl
    cvl_dea <- cl_dea / kp_tissue_dea
    cl_dact <- dact_liver / vl
    cvl_dact <- cl_dact / kp_tissue_dact

    # ---- distribution-tissue venous-effluent concentrations ----
    cv_atra_brain <- atra_brain / vbr / kp_tissue_atra
    cv_atra_pit <- atra_pit / vpit / kp_tissue_atra
    cv_atra_hypo <- atra_hypo / vhtl / kp_tissue_atra
    cv_atra_fat <- atra_fat / vf / kp_tissue_atra
    cv_atra_mamm <- atra_mamm / vma / kp_tissue_atra
    cv_atra_gonad <- atra_gonad / vro / kp_tissue_atra
    cv_atra_adrenal <- atra_adrenal / vad / kp_tissue_atra
    cv_atra_rp <- atra_rp / vrp / kp_tissue_atra
    cv_atra_sp <- atra_sp / vsp / kp_tissue_atra
    cv_dia_brain <- dia_brain / vbr / kp_tissue_dia
    cv_dia_pit <- dia_pit / vpit / kp_tissue_dia
    cv_dia_hypo <- dia_hypo / vhtl / kp_tissue_dia
    cv_dia_fat <- dia_fat / vf / kp_tissue_dia
    cv_dia_mamm <- dia_mamm / vma / kp_tissue_dia
    cv_dia_gonad <- dia_gonad / vro / kp_tissue_dia
    cv_dia_adrenal <- dia_adrenal / vad / kp_tissue_dia
    cv_dia_rp <- dia_rp / vrp / kp_tissue_dia
    cv_dia_sp <- dia_sp / vsp / kp_tissue_dia
    cv_dea_brain <- dea_brain / vbr / kp_tissue_dea
    cv_dea_pit <- dea_pit / vpit / kp_tissue_dea
    cv_dea_hypo <- dea_hypo / vhtl / kp_tissue_dea
    cv_dea_fat <- dea_fat / vf / kp_tissue_dea
    cv_dea_mamm <- dea_mamm / vma / kp_tissue_dea
    cv_dea_gonad <- dea_gonad / vro / kp_tissue_dea
    cv_dea_adrenal <- dea_adrenal / vad / kp_tissue_dea
    cv_dea_rp <- dea_rp / vrp / kp_tissue_dea
    cv_dea_sp <- dea_sp / vsp / kp_tissue_dea
    cv_dact_brain <- dact_brain / vbr / kp_tissue_dact
    cv_dact_pit <- dact_pit / vpit / kp_tissue_dact
    cv_dact_hypo <- dact_hypo / vhtl / kp_tissue_dact
    cv_dact_fat <- dact_fat / vf / kp_tissue_dact
    cv_dact_mamm <- dact_mamm / vma / kp_tissue_dact
    cv_dact_gonad <- dact_gonad / vro / kp_tissue_dact
    cv_dact_adrenal <- dact_adrenal / vad / kp_tissue_dact
    cv_dact_rp <- dact_rp / vrp / kp_tissue_dact
    cv_dact_sp <- dact_sp / vsp / kp_tissue_dact

    # ---------------------------------------------------------------
    # Oral absorption: Oral 1 (insoluble, ATZ only) and Oral 2 (free,
    # with gut metabolism of ATZ to DIA/DEA). umol/h.
    # ---------------------------------------------------------------
    rmet_atra_dia_or2 <- kmet_atra_dia_or2 * or2_atra
    rmet_atra_dea_or2 <- kmet_atra_dea_or2 * or2_atra
    rabs_atra <- kaor2_atra * or2_atra
    rabs_dia <- kaor2_dia * or2_dia
    rabs_dea <- kaor2_dea * or2_dea
    rabs_dact <- kaor2_dact * or2_dact
    d/dt(or1_atra) <- -kor1_or2 * or1_atra
    d/dt(or2_atra) <- kor1_or2 * or1_atra - rabs_atra - rmet_atra_dia_or2 - rmet_atra_dea_or2
    d/dt(or2_dia) <- rmet_atra_dia_or2 - rabs_dia
    d/dt(or2_dea) <- rmet_atra_dea_or2 - rabs_dea
    d/dt(or2_dact) <- -rabs_dact

    # ---------------------------------------------------------------
    # Saturable hepatic oxidative metabolism with competitive
    # inhibition among ATZ, DIA, DEA (umol/h); first-order 'other'
    # (thiol/conjugation) clearance from liver on tissue amount.
    # ---------------------------------------------------------------
    rmet_atra_dia <- vmax_atra_dia * cvl_atra / (km_atra * (1 + cvl_dia / km_dia + cvl_dea / km_dea) + cvl_atra)
    rmet_atra_dea <- vmax_atra_dea * cvl_atra / (km_atra * (1 + cvl_dia / km_dia + cvl_dea / km_dea) + cvl_atra)
    rmet_atra <- rmet_atra_dia + rmet_atra_dea
    rmet_dia <- vmax_dia * cvl_dia / (km_dia * (1 + cvl_atra / km_atra + cvl_dea / km_dea) + cvl_dia)
    rmet_dea <- vmax_dea * cvl_dea / (km_dea * (1 + cvl_atra / km_atra + cvl_dia / km_dia) + cvl_dea)
    relim_atra <- kelim_atra * atra_liver
    relim_dia <- kelim_dia * dia_liver
    relim_dea <- kelim_dea * dea_liver
    relim_dact <- kelim_dact * dact_liver

    # ---- ATRAZINE (ATZ) ----
    d/dt(atra_liver) <- ql * (catra - cvl_atra) - rmet_atra + rabs_atra - relim_atra
    d/dt(atra_blood) <- (ql * cvl_atra + qbr * cv_atra_brain + qpit * cv_atra_pit + qhtl * cv_atra_hypo + qf * cv_atra_fat + qma * cv_atra_mamm + qro * cv_atra_gonad + qad * cv_atra_adrenal + qrp * cv_atra_rp + qsp * cv_atra_sp) - qc * catra
    d/dt(atra_brain) <- qbr * (catra - cv_atra_brain)
    d/dt(atra_pit) <- qpit * (catra - cv_atra_pit)
    d/dt(atra_hypo) <- qhtl * (catra - cv_atra_hypo)
    d/dt(atra_fat) <- qf * (catra - cv_atra_fat)
    d/dt(atra_mamm) <- qma * (catra - cv_atra_mamm)
    d/dt(atra_gonad) <- qro * (catra - cv_atra_gonad)
    d/dt(atra_adrenal) <- qad * (catra - cv_atra_adrenal)
    d/dt(atra_rp) <- qrp * (catra - cv_atra_rp)
    d/dt(atra_sp) <- qsp * (catra - cv_atra_sp)

    # ---- DEISOPROPYLATRAZINE (DIA) ----
    d/dt(dia_liver) <- ql * (cdia - cvl_dia) + rabs_dia + rmet_atra_dia - rmet_dia - relim_dia
    d/dt(dia_blood) <- (ql * cvl_dia + qbr * cv_dia_brain + qpit * cv_dia_pit + qhtl * cv_dia_hypo + qf * cv_dia_fat + qma * cv_dia_mamm + qro * cv_dia_gonad + qad * cv_dia_adrenal + qrp * cv_dia_rp + qsp * cv_dia_sp) - qc * cdia - clr_dia * cdia
    d/dt(dia_brain) <- qbr * (cdia - cv_dia_brain)
    d/dt(dia_pit) <- qpit * (cdia - cv_dia_pit)
    d/dt(dia_hypo) <- qhtl * (cdia - cv_dia_hypo)
    d/dt(dia_fat) <- qf * (cdia - cv_dia_fat)
    d/dt(dia_mamm) <- qma * (cdia - cv_dia_mamm)
    d/dt(dia_gonad) <- qro * (cdia - cv_dia_gonad)
    d/dt(dia_adrenal) <- qad * (cdia - cv_dia_adrenal)
    d/dt(dia_rp) <- qrp * (cdia - cv_dia_rp)
    d/dt(dia_sp) <- qsp * (cdia - cv_dia_sp)

    # ---- DEETHYLATRAZINE (DEA) ----
    d/dt(dea_liver) <- ql * (cdea - cvl_dea) + rabs_dea + rmet_atra_dea - rmet_dea - relim_dea
    d/dt(dea_blood) <- (ql * cvl_dea + qbr * cv_dea_brain + qpit * cv_dea_pit + qhtl * cv_dea_hypo + qf * cv_dea_fat + qma * cv_dea_mamm + qro * cv_dea_gonad + qad * cv_dea_adrenal + qrp * cv_dea_rp + qsp * cv_dea_sp) - qc * cdea - clr_dea * cdea
    d/dt(dea_brain) <- qbr * (cdea - cv_dea_brain)
    d/dt(dea_pit) <- qpit * (cdea - cv_dea_pit)
    d/dt(dea_hypo) <- qhtl * (cdea - cv_dea_hypo)
    d/dt(dea_fat) <- qf * (cdea - cv_dea_fat)
    d/dt(dea_mamm) <- qma * (cdea - cv_dea_mamm)
    d/dt(dea_gonad) <- qro * (cdea - cv_dea_gonad)
    d/dt(dea_adrenal) <- qad * (cdea - cv_dea_adrenal)
    d/dt(dea_rp) <- qrp * (cdea - cv_dea_rp)
    d/dt(dea_sp) <- qsp * (cdea - cv_dea_sp)

    # ---- DIAMINOCHLOROTRIAZINE (DACT); covalent albumin binding ----
    d/dt(dact_liver) <- ql * (cdact - cvl_dact) + rmet_dia + rmet_dea + rabs_dact - relim_dact
    d/dt(dact_blood) <- (ql * cvl_dact + qbr * cv_dact_brain + qpit * cv_dact_pit + qhtl * cv_dact_hypo + qf * cv_dact_fat + qma * cv_dact_mamm + qro * cv_dact_gonad + qad * cv_dact_adrenal + qrp * cv_dact_rp + qsp * cv_dact_sp) - qc * cdact - clr_dact * cdact - dact_blood * kdaalb
    d/dt(dact_brain) <- qbr * (cdact - cv_dact_brain)
    d/dt(dact_pit) <- qpit * (cdact - cv_dact_pit)
    d/dt(dact_hypo) <- qhtl * (cdact - cv_dact_hypo)
    d/dt(dact_fat) <- qf * (cdact - cv_dact_fat)
    d/dt(dact_mamm) <- qma * (cdact - cv_dact_mamm)
    d/dt(dact_gonad) <- qro * (cdact - cv_dact_gonad)
    d/dt(dact_adrenal) <- qad * (cdact - cv_dact_adrenal)
    d/dt(dact_rp) <- qrp * (cdact - cv_dact_rp)
    d/dt(dact_sp) <- qsp * (cdact - cv_dact_sp)
    d/dt(dact_alb) <- dact_blood * kdaalb - dact_alb * kalb
    d/dt(dact_alb_elim) <- dact_alb * kalb

    # ---- cumulative urinary excretion (umol) ----
    d/dt(ae_dia) <- clr_dia * cdia
    d/dt(ae_dea) <- clr_dea * cdea
    d/dt(ae_dact) <- clr_dact * cdact

    # ---------------------------------------------------------------
    # Outputs: plasma concentrations in ug/L (umol/L * MW). TCT is the
    # sum expressed as ATZ equivalents. Cdact_total adds albumin-bound
    # DACT (the 14C total-radioactivity comparison, Fig 8).
    # ---------------------------------------------------------------
    Cc <- catra * mw_atra
    Cdia <- cdia * mw_dia
    Cdea <- cdea * mw_dea
    Cdact <- cdact * mw_dact
    Cdact_total <- (dact_blood + dact_alb) / vbl * mw_dact
    Ctct <- (catra + cdia + cdea + cdact) * mw_atra
  })
}
