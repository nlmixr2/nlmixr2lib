Kumar_2026_nilotinib_bilirubin_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic nilotinib PK and human bilirubin metabolism ODE model",
    "from Kumar 2026 (19 ODE states): two-compartment oral nilotinib PK with",
    "saturable absorption (Vmax_ka, Km_ka, Fa, fecal loss) coupled to the",
    "four-compartment human bilirubin network (plasma, liver, bile, intestine)",
    "via free-drug inhibition of UGT1A1 (IC50 0.19 uM) and OATP1B1 (IC50",
    "2.78 uM; plasma free fraction 2%). Supports UGT1A1 polymorphism and dose",
    "adjustment simulations in CML patients. Deterministic: no IIV or residual",
    "error."
  )
  reference <- paste(
    "Kumar R, Kumar A, Alam A, Mundkur Y, Wingrove J. Risk Assessment for",
    "Drug-Induced Hyperbilirubinemia: A Mechanistic Approach.",
    "CPT Pharmacometrics Syst Pharmacol. 2026;15(3):e70037.",
    "doi:10.1002/psp4.70037 (PMID: 41734150; PMCID: PMC12931630).",
    "Bilirubin model from File S1 and Table S1; nilotinib PK adapted from",
    "Tanaka et al. (2010) Clin Pharmacol Ther 87:197-203 (File S1, Table S2,",
    "Figure S1); inhibition and free fraction from Tables S6-S7."
  )
  vignette <- "Kumar_2026_bilirubin_qsp"
  units <- list(time = "s", dosing = "umol", concentration = "uM")
  dosing <- c("depot")

  paper_specific_compartments <- c(
    "ucb_plasma",
    "albumin_ucb_plasma",
    "ucb_liver",
    "ligandin_ucb_liver",
    "ucb_bile",
    "ucb_intestine",
    "bmg_plasma",
    "bmg_liver",
    "bmg_bile",
    "bmg_intestine",
    "bdg_plasma",
    "bdg_liver",
    "bdg_bile",
    "bdg_intestine",
    "urobilinogen_intestine",
    "cfs_liver"
  )

  paper_specific_parameters <- c(
    "lki_drug_ugt1a1",
    "lki_drug_oatp1b1",
    "lalbumin_plasma",
    "lligandin_liver",
    "lki_bmg_ugt1a1",
    "lki_bdg_ugt1a1",
    "lkdiff_ucb_plasma_liver",
    "lkdiff_ucb_liver_plasma",
    "lk_ucb_liver_bile",
    "lk_ucb_bile_intestine",
    "lk_bmg_bile_intestine",
    "lk_bdg_bile_intestine",
    "lkdeconj_bdg_bmg",
    "lkdeconj_bmg_ucb",
    "lk_ucb_ehc",
    "lkconv_ucb_urobilinogen",
    "lkrenal_bmg",
    "lkrenal_bdg",
    "lk_cfs",
    "cfs_homeo",
    "hemolysis_activity",
    "ugt1a1_activity",
    "ugt1a1_polymorphism",
    "oatp1b1_activity",
    "oatp1b3_activity",
    "mrp2_activity"
  )

  compartmentData <- list(
    depot = list(analyte = "nilotinib", units = "umol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "nilotinib", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "nilotinib", units = "umol", specimen = "plasma", verified = TRUE),
    ucb_plasma = list(analyte = "free unconjugated bilirubin", units = "uM", specimen = "plasma", verified = TRUE),
    albumin_ucb_plasma = list(
      analyte = "albumin-bound unconjugated bilirubin",
      units = "uM",
      specimen = "plasma",
      verified = TRUE
    ),
    ucb_liver = list(analyte = "free unconjugated bilirubin", units = "uM", specimen = "tissue", verified = TRUE),
    ligandin_ucb_liver = list(
      analyte = "ligandin-bound unconjugated bilirubin",
      units = "uM",
      specimen = "tissue",
      verified = TRUE
    ),
    ucb_bile = list(analyte = "unconjugated bilirubin", units = "uM", specimen = "bile", verified = TRUE),
    ucb_intestine = list(analyte = "unconjugated bilirubin", units = "uM", specimen = "faeces", verified = TRUE),
    bmg_plasma = list(analyte = "bilirubin monoglucuronide", units = "uM", specimen = "plasma", verified = TRUE),
    bmg_liver = list(analyte = "bilirubin monoglucuronide", units = "uM", specimen = "tissue", verified = TRUE),
    bmg_bile = list(analyte = "bilirubin monoglucuronide", units = "uM", specimen = "bile", verified = TRUE),
    bmg_intestine = list(analyte = "bilirubin monoglucuronide", units = "uM", specimen = "faeces", verified = TRUE),
    bdg_plasma = list(analyte = "bilirubin diglucuronide", units = "uM", specimen = "plasma", verified = TRUE),
    bdg_liver = list(analyte = "bilirubin diglucuronide", units = "uM", specimen = "tissue", verified = TRUE),
    bdg_bile = list(analyte = "bilirubin diglucuronide", units = "uM", specimen = "bile", verified = TRUE),
    bdg_intestine = list(analyte = "bilirubin diglucuronide", units = "uM", specimen = "faeces", verified = TRUE),
    urobilinogen_intestine = list(analyte = "urobilinogen", units = "uM", specimen = "faeces", verified = TRUE),
    cfs_liver = list(
      analyte = "canalicular function surrogate",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "Chronic myelogenous leukemia (CML) patients with wild-type or mutated UGT1A1",
    dose_range = "Nilotinib 300-400 mg QD to 400 mg BID oral (MW 530 g/mol; 566-755 umol/dose); Figure 4B regimen 400 mg BID 4 wk, 300 mg QD 4 wk, 400 mg QD 1 wk.",
    notes = paste(
      "Nilotinib two-compartment saturable-absorption PK from File S1 and",
      "Table S2 coupled to the human bilirubin QSP network (Table S1) via",
      "UGT1A1 and OATP1B1 inhibition (Tables S6-S7)."
    )
  )

  ini({
    # Nilotinib PK parameters (File S1 and Table S2; MW = 530 g/mol)
    lvc <- fixed(log(14.96)); label("Nilotinib central compartment volume (L)") # Table S2 'Vc (l)' = 14.96 L
    lvp <- fixed(log(27.6)); label("Nilotinib peripheral compartment volume (L)") # Table S2 'Vp (l)' = 27.6 L
    lv_gut <- fixed(log(1)); label("Nilotinib gut compartment volume (L)") # File S1 nilotinib 'vgut' assumed 1 L (matching nelfinavir and atazanavir)
    lvmax_ka <- fixed(log(0.0087528)); label("Nilotinib saturable absorption maximum rate (uM/s)") # File S1 nilotinib 'Vmax_ka' = 0.0087528 uM/sec
    lkm_ka <- fixed(log(12.5)); label("Nilotinib saturable absorption Michaelis constant (uM)") # File S1 nilotinib 'km_ka' = 12.5 uM
    fa <- fixed(0.3); label("Nilotinib fraction available for absorption (fraction)") # File S1 nilotinib 'Fa' = 0.3
    lkfeces <- fixed(log(0.000168438)); label("Nilotinib gut fecal elimination rate constant (1/s)") # File S1 nilotinib 'ke_feces' = 0.000168438 1/sec
    lk12 <- fixed(log(0.00016886)); label("Nilotinib central-to-peripheral distribution rate constant (1/s)") # Table S2 'K12(1/sec)' = 0.00016886 (File S1 0.693/(1.14*3600))
    lk21 <- fixed(log(0.000534722)); label("Nilotinib peripheral-to-central distribution rate constant (1/s)") # Table S2 'K21 (1/sec)' = 0.000534722 (File S1 0.693/(0.36*3600))
    lkel <- fixed(log(0.00001375)); label("Nilotinib systemic elimination rate constant (1/s)") # Table S2 'Ke (1/sec)' = 0.00001375 (File S1 0.693/(14*3600))

    # Nilotinib free fraction and inhibition constants (Tables S6-S7)
    fu <- fixed(0.02); label("Nilotinib plasma unbound fraction (fraction)") # Table S7 'Nilotinib' = 2%
    kp_liver_unbound <- fixed(1); label("Nilotinib liver-to-plasma free concentration ratio (unitless)") # Results text: tissue concentration assumed equal to blood concentration (default 1)
    lki_drug_ugt1a1 <- fixed(log(0.19)); label("Nilotinib inhibition constant for UGT1A1 (uM)") # Table S6 'Nilotinib IC50 UGT1A1' = 0.19 uM (Fujita 2011)
    lki_drug_oatp1b1 <- fixed(log(2.78)); label("Nilotinib inhibition constant for OATP1B1 (uM)") # Table S6 'Nilotinib IC50 OATP1B1' = 2.78 uM (Khurana 2014)

    # Bilirubin QSP parameters (Table S1, File S1)
    lksyn_ucb_plasma <- fixed(log(0.003959)); label("Extrahepatic UCB synthesis rate into plasma (umol/s)") # Table S1 'UCB synthesis rate in blood' = 0.003959 umol/sec
    lksyn_ucb_liver <- fixed(log(0.00099)); label("Hepatic UCB synthesis rate into liver (umol/s)") # Table S1 'UCB synthesis rate in Liver' = 0.00099 umol/sec
    lv_plasma <- fixed(log(3)); label("Plasma compartment volume (L)") # Table S1 'Volume of Plasma' = 3 L
    lv_liver <- fixed(log(1.69)); label("Liver compartment volume (L)") # Table S1 'Volume of liver' = 1.69 L
    lv_bile <- fixed(log(0.169)); label("Bile compartment volume (L)") # Table S1 'Volume of bile' = 0.169 L
    lv_intestine <- fixed(log(0.05)); label("Intestinal fluid compartment volume (L)") # Table S1 'Volume of intestine' = 0.05 L
    lalbumin_plasma <- fixed(log(600)); label("Plasma albumin concentration (uM)") # Table S1 'Albumin concentration' = 600 uM
    lligandin_liver <- fixed(log(70)); label("Hepatic ligandin concentration (uM)") # Table S1 'Ligandin concentration' = 70 uM
    lkon_albumin_ucb <- fixed(log(0.795)); label("Albumin-UCB association rate constant (1/(uM*s))") # Table S1 'Albumin: UCB on rate constant' = 0.795 1/(uM*sec)
    lkoff_albumin_ucb <- fixed(log(0.0088)); label("Albumin-UCB dissociation rate constant (1/s)") # Table S1 'Albumin: UCB off rate constant' = 0.0088 1/sec
    lkon_ligandin_ucb <- fixed(log(1.25)); label("Ligandin-UCB association rate constant (1/(uM*s))") # Table S1 'Ligandin: UCB on Rate constant' = 1.25 1/(uM*sec)
    lkoff_ligandin_ucb <- fixed(log(4.136)); label("Ligandin-UCB dissociation rate constant (1/s)") # Table S1 'Ligandin: UCB off Rate constant' = 4.136 1/sec
    lkm_ucb_ugt1a1 <- fixed(log(0.2)); label("UGT1A1 Michaelis constant for UCB (uM)") # Table S1 'Affinity constant Km of UCB for UGT1A1' = 0.2 uM
    lkm_bmg_ugt1a1 <- fixed(log(7)); label("UGT1A1 Michaelis constant for BMG (uM)") # Table S1 'Affinity constant Km of BMG for UGT1A1' = 7 uM
    lki_bmg_ugt1a1 <- fixed(log(10.5)); label("BMG inhibition constant for UGT1A1 UCB conjugation (uM)") # Table S1 'Inhibition constant of BMG for UGT1A1' = 10.5 uM
    lki_bdg_ugt1a1 <- fixed(log(15)); label("BDG inhibition constant for UGT1A1 UCB conjugation (uM)") # Table S1 'Inhibition constant of BDG for UGT1A1' = 15 uM
    lvmax_ucb_ugt1a1 <- fixed(log(2.17e-2)); label("UGT1A1 Vmax for UCB to BMG conjugation (umol/s)") # Table S1 'Vmax for UGT1A1 UCB:BMG flux' = 2.17E-02 umol/sec
    lvmax_bmg_ugt1a1 <- fixed(log(1.56e-1)); label("UGT1A1 Vmax for BMG to BDG conjugation (umol/s)") # Table S1 'Vmax for UGT1A1 BMG:BDG flux' = 1.56E-01 umol/sec
    lkdiff_ucb_plasma_liver <- fixed(log(6.45e-1)); label("UCB sinusoidal diffusion rate constant plasma to liver (L/s)") # Table S1 'Diffusion rate constant of UCB from plasma to liver' = 6.45E-01
    lkdiff_ucb_liver_plasma <- fixed(log(6.45e-1)); label("UCB sinusoidal diffusion rate constant liver to plasma (L/s)") # Table S1 'Diffusion rate constant of UCB from liver to plasma' = 6.45E-01
    lkm_ucb_oatp1b1 <- fixed(log(0.008)); label("OATP1B1 and non-OATP Michaelis constant for UCB (uM)") # Table S1 'Affinity constant km of UCB for OATP1B1' = 0.008 uM
    lvmax_ucb_oatp1b1 <- fixed(log(1.23)); label("OATP1B1 Vmax for UCB uptake (umol/s)") # Table S1 'Vmax for UCB OATP1B1 flux' = 1.23E+00 umol/sec
    lvmax_ucb_nonoatp <- fixed(log(1.23)); label("Non-OATP Vmax for UCB uptake (umol/s)") # Table S1 'Vmax for UCB non OATP1B1 flux' = 1.23E+00 umol/sec
    lkm_bmg_mrp2 <- fixed(log(0.7)); label("MRP2 Michaelis constant for free BMG (uM)") # Table S1 'Affinity constant Km of BMG for MRP2' = 0.7 uM
    lkm_bdg_mrp2 <- fixed(log(0.9)); label("MRP2 Michaelis constant for free BDG (uM)") # Table S1 'Affinity constant Km of BDG for MRP2' = 0.9 uM
    lvmax_bmg_mrp2 <- fixed(log(3.18e-1)); label("MRP2 Vmax for BMG biliary efflux (umol/s)") # Table S1 'Vmax for MRP2 BMG flux' = 3.18E-01 umol/sec
    lvmax_bdg_mrp2 <- fixed(log(5.01e-1)); label("MRP2 Vmax for BDG biliary efflux (umol/s)") # Table S1 'Vmax for MRP2 BDG flux' = 5.01E-01 umol/sec
    lkm_bmg_mrp3 <- fixed(log(0.9)); label("MRP3 Michaelis constant for free BMG (uM)") # Table S1 'Affinity constant km of BMG for MRP3' = 0.9 uM
    lkm_bdg_mrp3 <- fixed(log(0.7)); label("MRP3 Michaelis constant for free BDG (uM)") # Table S1 'Affinity constant Km of BDG for MRP3' = 0.7 uM
    lvmax_bmg_mrp3 <- fixed(log(3.91e-2)); label("MRP3 Vmax for BMG sinusoidal efflux (umol/s)") # Table S1 'Vmax for BMG MRP3 flux' = 3.91E-02 umol/sec
    lvmax_bdg_mrp3 <- fixed(log(6.09e-3)); label("MRP3 Vmax for BDG sinusoidal efflux (umol/s)") # Table S1 'Vmax for BDG MRP3 flux' = 6.09E-03 umol/sec
    lkm_bmg_oatp1b1 <- fixed(log(0.1)); label("OATP1B1 Michaelis constant for free BMG (uM)") # Table S1 'Affinity constant Km of BMG for OATP1B1' = 0.1 uM
    lkm_bdg_oatp1b1 <- fixed(log(0.28)); label("OATP1B1 Michaelis constant for free BDG (uM)") # Table S1 'Affinity constant Km of BDG for OATP1B1' = 0.28 uM
    lkm_bmg_oatp1b3 <- fixed(log(0.5)); label("OATP1B3 Michaelis constant for free BMG (uM)") # File S1 Rxn 27 'Km_BMG_Plasma' = 0.5 uM
    lkm_bdg_oatp1b3 <- fixed(log(0.5)); label("OATP1B3 Michaelis constant for free BDG (uM)") # File S1 Rxn 32 'Km_BDG_Plasma' = 0.5 uM
    lvmax_bmg_oatp1b1 <- fixed(log(6.98e-3)); label("OATP1B1 Vmax for BMG hepatic uptake (umol/s)") # Table S1 'Vmax for BMG OATP1B1 flux' = 6.98E-03 umol/sec
    lvmax_bmg_oatp1b3 <- fixed(log(4.96e-3)); label("OATP1B3 Vmax for BMG hepatic uptake (umol/s)") # Table S1 'Vmax for BMG OATP1B3 flux' = 4.96E-03 umol/sec
    lvmax_bdg_oatp1b1 <- fixed(log(7.81e-3)); label("OATP1B1 Vmax for BDG hepatic uptake (umol/s)") # Table S1 'Vmax for BDG OATP1B1 flux' = 7.81E-03 umol/sec
    lvmax_bdg_oatp1b3 <- fixed(log(1.11e-2)); label("OATP1B3 Vmax for BDG hepatic uptake (umol/s)") # Table S1 'Vmax for BDG OATP1B3 flux' = 1.11E-02 umol/sec
    lk_ucb_liver_bile <- fixed(log(0.001353422)); label("Rate constant of UCB transport from liver to bile (1/s)") # File S1 Rxn 25 'Kf' = 0.001353422
    lk_ucb_bile_intestine <- fixed(log(0.000316025)); label("Rate constant of UCB transport from bile to intestine (1/s)") # File S1 Rxn 18 'Kf' = 0.000316025 1/sec
    lk_bmg_bile_intestine <- fixed(log(3.61172e-5)); label("Rate constant of BMG transport from bile to intestine (1/s)") # File S1 Rxn 30 'Kf' = 3.61172E-05 1/sec
    lk_bdg_bile_intestine <- fixed(log(3.61172e-5)); label("Rate constant of BDG transport from bile to intestine (1/s)") # File S1 Rxn 5 'Kf' = 3.61172E-05 1/sec
    lkdeconj_bdg_bmg <- fixed(log(7.35e-2)); label("Rate constant of intestinal BDG to BMG deconjugation (1/s)") # Table S1 & File S1 Rxn 4 'Kf' = 7.35E-02 1/sec
    lkdeconj_bmg_ucb <- fixed(log(1.06e-1)); label("Rate constant of intestinal BMG to UCB deconjugation (1/s)") # Table S1 & File S1 Rxn 31 'Kf' = 1.06E-01 1/sec
    lk_ucb_ehc <- fixed(log(0.0001611)); label("Rate constant of intestinal UCB enterohepatic circulation (1/s)") # File S1 Rxn 21 'Kf' = 0.0001611 1/sec
    lkconv_ucb_urobilinogen <- fixed(log(0.00144955)); label("Rate constant of intestinal UCB conversion to urobilinogen (1/s)") # File S1 Rxn 17 'Kf' = 0.00144955 1/sec
    lkfeces_urobilinogen <- fixed(log(2.99e-3)); label("Fecal elimination rate constant of urobilinogen (1/s)") # Table S1 & File S1 Rxn 14 'Kf' = 2.99E-03 1/sec
    lkrenal_bmg <- fixed(log(4.45e-5)); label("Renal elimination rate constant of plasma BMG (1/s)") # Table S1 & File S1 Rxn 29 'Kf' = 4.45E-05 1/sec
    lkrenal_bdg <- fixed(log(1.79e-5)); label("Renal elimination rate constant of plasma BDG (1/s)") # Table S1 & File S1 Rxn 9 'Kf' = 1.79E-05 1/sec
    lk_cfs <- fixed(log(0.117380877)); label("Canalicular function surrogate turnover rate constant (1/s)") # File S1 Rxns 19-20 'Kf' = 0.117380877
    cfs_homeo <- fixed(1); label("Homeostatic reference value of canalicular function surrogate (unitless)") # File S1 Rxns 7, 19, 20, 26
    hemolysis_activity <- fixed(1); label("Extrahepatic UCB synthesis multiplier for hemolysis (unitless)") # File S1 Rxn 1 'Hemolysis_Activity' = 1
    ugt1a1_activity <- fixed(1); label("UGT1A1 enzymatic activity fraction (fraction)") # File S1 Rxns 11, 13 'UGT_ACTIVITY' = 1
    ugt1a1_polymorphism <- fixed(1); label("UGT1A1 genetic polymorphism activity multiplier (fraction)") # File S1 Rxns 11, 13 'UGT_Polymorphism' = 1
    oatp1b1_activity <- fixed(1); label("OATP1B1 transporter activity fraction (fraction)") # File S1 Rxns 8, 22 'OATP1B1_ACTIVITY' = 1
    oatp1b3_activity <- fixed(1); label("OATP1B3 transporter activity fraction (fraction)") # File S1 Rxn 27 'OATP1B3_ACTIVITY' = 1
    mrp2_activity <- fixed(1); label("MRP2 transporter activity fraction (fraction)") # File S1 Rxns 6, 10, 20 'MRP2_ACTIVITY' = 1
  })

  model({
    # Nilotinib PK parameters
    vc <- exp(lvc)
    vp <- exp(lvp)
    v_gut <- exp(lv_gut)
    vmax_ka <- exp(lvmax_ka)
    km_ka <- exp(lkm_ka)
    kfeces <- exp(lkfeces)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- exp(lkel)
    ki_drug_ugt1a1 <- exp(lki_drug_ugt1a1)
    ki_drug_oatp1b1 <- exp(lki_drug_oatp1b1)

    # Nilotinib PK ODEs (amounts in umol; File S1 nilotinib PK)
    c_gut <- depot / v_gut
    j_abs <- (fa * vmax_ka * c_gut / (km_ka + c_gut)) * v_gut
    d/dt(depot) <- -j_abs - kfeces * (1 - fa) * depot
    d/dt(central) <- j_abs - k12 * central + k21 * peripheral1 - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    c_liver_unbound <- Cc * fu * kp_liver_unbound
    inh_ugt1a1 <- 1 / (1 + c_liver_unbound / ki_drug_ugt1a1)
    inh_oatp1b1 <- 1 / (1 + c_liver_unbound / ki_drug_oatp1b1)

    # Bilirubin QSP parameters
    ksyn_ucb_plasma <- exp(lksyn_ucb_plasma)
    ksyn_ucb_liver <- exp(lksyn_ucb_liver)
    v_plasma <- exp(lv_plasma)
    v_liver <- exp(lv_liver)
    v_bile <- exp(lv_bile)
    v_intestine <- exp(lv_intestine)
    albumin_plasma <- exp(lalbumin_plasma)
    ligandin_liver <- exp(lligandin_liver)
    kon_albumin_ucb <- exp(lkon_albumin_ucb)
    koff_albumin_ucb <- exp(lkoff_albumin_ucb)
    kon_ligandin_ucb <- exp(lkon_ligandin_ucb)
    koff_ligandin_ucb <- exp(lkoff_ligandin_ucb)
    km_ucb_ugt1a1 <- exp(lkm_ucb_ugt1a1)
    km_bmg_ugt1a1 <- exp(lkm_bmg_ugt1a1)
    ki_bmg_ugt1a1 <- exp(lki_bmg_ugt1a1)
    ki_bdg_ugt1a1 <- exp(lki_bdg_ugt1a1)
    vmax_ucb_ugt1a1 <- exp(lvmax_ucb_ugt1a1)
    vmax_bmg_ugt1a1 <- exp(lvmax_bmg_ugt1a1)
    kdiff_ucb_plasma_liver <- exp(lkdiff_ucb_plasma_liver)
    kdiff_ucb_liver_plasma <- exp(lkdiff_ucb_liver_plasma)
    km_ucb_oatp1b1 <- exp(lkm_ucb_oatp1b1)
    vmax_ucb_oatp1b1 <- exp(lvmax_ucb_oatp1b1)
    vmax_ucb_nonoatp <- exp(lvmax_ucb_nonoatp)
    km_bmg_mrp2 <- exp(lkm_bmg_mrp2)
    km_bdg_mrp2 <- exp(lkm_bdg_mrp2)
    vmax_bmg_mrp2 <- exp(lvmax_bmg_mrp2)
    vmax_bdg_mrp2 <- exp(lvmax_bdg_mrp2)
    km_bmg_mrp3 <- exp(lkm_bmg_mrp3)
    km_bdg_mrp3 <- exp(lkm_bdg_mrp3)
    vmax_bmg_mrp3 <- exp(lvmax_bmg_mrp3)
    vmax_bdg_mrp3 <- exp(lvmax_bdg_mrp3)
    km_bmg_oatp1b1 <- exp(lkm_bmg_oatp1b1)
    km_bdg_oatp1b1 <- exp(lkm_bdg_oatp1b1)
    km_bmg_oatp1b3 <- exp(lkm_bmg_oatp1b3)
    km_bdg_oatp1b3 <- exp(lkm_bdg_oatp1b3)
    vmax_bmg_oatp1b1 <- exp(lvmax_bmg_oatp1b1)
    vmax_bmg_oatp1b3 <- exp(lvmax_bmg_oatp1b3)
    vmax_bdg_oatp1b1 <- exp(lvmax_bdg_oatp1b1)
    vmax_bdg_oatp1b3 <- exp(lvmax_bdg_oatp1b3)
    k_ucb_liver_bile <- exp(lk_ucb_liver_bile)
    k_ucb_bile_intestine <- exp(lk_ucb_bile_intestine)
    k_bmg_bile_intestine <- exp(lk_bmg_bile_intestine)
    k_bdg_bile_intestine <- exp(lk_bdg_bile_intestine)
    kdeconj_bdg_bmg <- exp(lkdeconj_bdg_bmg)
    kdeconj_bmg_ucb <- exp(lkdeconj_bmg_ucb)
    k_ucb_ehc <- exp(lk_ucb_ehc)
    kconv_ucb_urobilinogen <- exp(lkconv_ucb_urobilinogen)
    kfeces_urobilinogen <- exp(lkfeces_urobilinogen)
    krenal_bmg <- exp(lkrenal_bmg)
    krenal_bdg <- exp(lkrenal_bdg)
    k_cfs <- exp(lk_cfs)

    # Healthy bilirubin steady-state initial conditions (uM; unitless for cfs_liver)
    ucb_plasma(0) <- 0.0001645025
    albumin_ucb_plasma(0) <- 8.916784
    ucb_liver(0) <- 0.07002257
    ligandin_ucb_liver(0) <- 1.481377
    ucb_bile(0) <- 2.998816
    ucb_intestine(0) <- 68.01571
    bmg_plasma(0) <- 0.09538530
    bmg_liver(0) <- 0.2033105
    bmg_bile(0) <- 150.8789
    bmg_intestine(0) <- 1.003267
    bdg_plasma(0) <- 0.1239722
    bdg_liver(0) <- 0.7967603
    bdg_bile(0) <- 720.2683
    bdg_intestine(0) <- 1.196293
    urobilinogen_intestine(0) <- 32.97397
    cfs_liver(0) <- 1

    # Drug-inhibited enzyme and transporter activities
    ugt_eff <- ugt1a1_activity * ugt1a1_polymorphism * inh_ugt1a1
    oatp1b1_eff <- oatp1b1_activity * inh_oatp1b1
    mrp2_eff <- mrp2_activity

    cfs_excess <- ifelse(cfs_liver > cfs_homeo, (cfs_liver / cfs_homeo) - 1, 0)
    mrp3_reg <- ifelse(
      cfs_excess <= 0,
      1,
      ifelse(
        cfs_excess <= 50,
        1 + (cfs_excess / 50)^5 / (1 + (cfs_excess / 50)^5),
        1 + 1 / (1 + (50 / cfs_excess)^5)
      )
    )

    # Bilirubin fluxes (umol/s)
    j_ucb_syn_eh <- hemolysis_activity * ksyn_ucb_plasma
    j_ucb_syn_hep <- ksyn_ucb_liver
    j_alb_on <- kon_albumin_ucb * ucb_plasma * albumin_plasma * v_plasma
    j_alb_off <- koff_albumin_ucb * albumin_ucb_plasma * v_plasma
    j_lig_on <- kon_ligandin_ucb * ligandin_liver * ucb_liver * v_liver
    j_lig_off <- koff_ligandin_ucb * ligandin_ucb_liver * v_liver
    j_ucb_diff <- kdiff_ucb_plasma_liver * ucb_plasma - kdiff_ucb_liver_plasma * ucb_liver
    j_ucb_oatp1b1 <- oatp1b1_eff * vmax_ucb_oatp1b1 * ucb_plasma / (km_ucb_oatp1b1 + ucb_plasma)
    j_ucb_nonoatp <- vmax_ucb_nonoatp * ucb_plasma / (km_ucb_oatp1b1 + ucb_plasma)
    km_ucb_eff <- km_ucb_ugt1a1 * (1 + bdg_liver / ki_bdg_ugt1a1) * (1 + bmg_liver / ki_bmg_ugt1a1)
    j_ugt_ucb_bmg <- ugt_eff * vmax_ucb_ugt1a1 * ucb_liver / (km_ucb_eff + ucb_liver)
    j_ugt_bmg_bdg <- ugt_eff * vmax_bmg_ugt1a1 * bmg_liver / (km_bmg_ugt1a1 + bmg_liver)
    j_ucb_liver_bile <- k_ucb_liver_bile * ucb_liver * v_liver
    j_ucb_bile_int <- k_ucb_bile_intestine * ucb_bile * v_bile
    j_ucb_ehc <- k_ucb_ehc * ucb_intestine * v_intestine
    j_ucb_urob <- kconv_ucb_urobilinogen * ucb_intestine * v_intestine
    j_urob_feces <- kfeces_urobilinogen * urobilinogen_intestine * v_intestine

    bmg_liver_unbound <- bmg_liver / 100
    bmg_plasma_unbound <- bmg_plasma / 100
    bdg_liver_unbound <- bdg_liver / 100
    bdg_plasma_unbound <- bdg_plasma / 100

    j_bmg_mrp2 <- mrp2_eff * vmax_bmg_mrp2 * bmg_liver_unbound / (km_bmg_mrp2 + bmg_liver_unbound)
    j_bmg_mrp3 <- vmax_bmg_mrp3 * mrp3_reg * bmg_liver_unbound / (km_bmg_mrp3 + bmg_liver_unbound)
    j_bmg_oatp1b1 <- oatp1b1_eff * vmax_bmg_oatp1b1 * bmg_plasma_unbound / (km_bmg_oatp1b1 + bmg_plasma_unbound)
    j_bmg_oatp1b3 <- oatp1b3_activity * vmax_bmg_oatp1b3 * bmg_plasma_unbound / (km_bmg_oatp1b3 + bmg_plasma_unbound)
    j_bmg_renal <- krenal_bmg * bmg_plasma * v_plasma
    j_bmg_bile_int <- k_bmg_bile_intestine * bmg_bile * v_bile
    j_bmg_deconj <- kdeconj_bmg_ucb * bmg_intestine * v_intestine

    j_bdg_mrp2 <- mrp2_eff * vmax_bdg_mrp2 * bdg_liver_unbound / (km_bdg_mrp2 + bdg_liver_unbound)
    j_bdg_mrp3 <- vmax_bdg_mrp3 * mrp3_reg * bdg_liver_unbound / (km_bdg_mrp3 + bdg_liver_unbound)
    j_bdg_oatp1b1 <- oatp1b1_eff * vmax_bdg_oatp1b1 * bdg_plasma_unbound / (km_bdg_oatp1b1 + bdg_plasma_unbound)
    j_bdg_oatp1b3 <- oatp1b3_activity * vmax_bdg_oatp1b3 * bdg_plasma_unbound / (km_bdg_oatp1b3 + bdg_plasma_unbound)
    j_bdg_renal <- krenal_bdg * bdg_plasma * v_plasma
    j_bdg_bile_int <- k_bdg_bile_intestine * bdg_bile * v_bile
    j_bdg_deconj <- kdeconj_bdg_bmg * bdg_intestine * v_intestine

    j_cfs_syn <- k_cfs * v_liver
    j_cfs_con <- k_cfs * mrp2_eff * cfs_liver * v_liver

    # Bilirubin ODEs
    d/dt(ucb_plasma) <- (j_ucb_syn_eh + j_ucb_ehc - j_ucb_diff - j_ucb_oatp1b1 - j_ucb_nonoatp - j_alb_on + j_alb_off) / v_plasma
    d/dt(albumin_ucb_plasma) <- (j_alb_on - j_alb_off) / v_plasma
    d/dt(ucb_liver) <- (j_ucb_oatp1b1 + j_ucb_nonoatp + j_ucb_diff + j_ucb_syn_hep - j_ugt_ucb_bmg - j_lig_on + j_lig_off - j_ucb_liver_bile) / v_liver
    d/dt(ligandin_ucb_liver) <- (j_lig_on - j_lig_off) / v_liver
    d/dt(ucb_bile) <- (j_ucb_liver_bile - j_ucb_bile_int) / v_bile
    d/dt(ucb_intestine) <- (j_ucb_bile_int + j_bmg_deconj - j_ucb_ehc - j_ucb_urob) / v_intestine
    d/dt(bmg_plasma) <- (j_bmg_mrp3 - j_bmg_oatp1b1 - j_bmg_oatp1b3 - j_bmg_renal) / v_plasma
    d/dt(bmg_liver) <- (j_bmg_oatp1b1 + j_bmg_oatp1b3 - j_bmg_mrp3 + j_ugt_ucb_bmg - j_ugt_bmg_bdg - j_bmg_mrp2) / v_liver
    d/dt(bmg_bile) <- (j_bmg_mrp2 - j_bmg_bile_int) / v_bile
    d/dt(bmg_intestine) <- (j_bmg_bile_int + j_bdg_deconj - j_bmg_deconj) / v_intestine
    d/dt(bdg_plasma) <- (j_bdg_mrp3 - j_bdg_oatp1b1 - j_bdg_oatp1b3 - j_bdg_renal) / v_plasma
    d/dt(bdg_liver) <- (j_bdg_oatp1b1 + j_bdg_oatp1b3 - j_bdg_mrp3 + j_ugt_bmg_bdg - j_bdg_mrp2) / v_liver
    d/dt(bdg_bile) <- (j_bdg_mrp2 - j_bdg_bile_int) / v_bile
    d/dt(bdg_intestine) <- (j_bdg_bile_int - j_bdg_deconj) / v_intestine
    d/dt(urobilinogen_intestine) <- (j_ucb_urob - j_urob_feces) / v_intestine
    d/dt(cfs_liver) <- (j_cfs_syn - j_cfs_con) / v_liver

    # Bilirubin observables (uM)
    FUCB <- ucb_plasma
    TUCB <- ucb_plasma + albumin_ucb_plasma
    UCB_liver_total <- ucb_liver + ligandin_ucb_liver
    TCB <- bmg_plasma + bdg_plasma
    TB <- TUCB + TCB
  })
}
