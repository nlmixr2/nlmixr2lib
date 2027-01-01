Lee_2022_IDP73152_human_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, perfusion-limited, bottom-up, Berkeley Madonna).",
    "Human prediction of IDP-73152 (a peptide deformylase inhibitor)",
    "pharmacokinetics after oral dosing (Lee et al. 2022), extending the",
    "rat-derived model structure with human physiology and in vitro",
    "biopharmaceutics. Ten perfusion-limited tissues plus venous and",
    "arterial blood pools; the spleen compartment lumps the gut and spleen",
    "and drains (portal) into the liver, and a flow-through rest-of-body term",
    "closes the cardiac output. Oral doses enter the stomach lumen and",
    "transit a five-segment compartmental-absorption-and-transit (CAT)",
    "chain whose absorbed drug enters the gut/spleen compartment; the human",
    "is the reference species for absorption, so the segmental ka = 2*Peff/R",
    "is applied directly with no inter-species scaling (SF = ASF = 1).",
    "Elimination is hepatic only, scaled from human liver microsomes.",
    "Tissue:plasma ratios are the rat Table 2 values rescaled by",
    "fu/fu_rat. Deterministic typical-value model with no IIV or residual",
    "error. Companion species: modellib('Lee_2022_IDP73152_rat_pbpk'),",
    "modellib('Lee_2022_IDP73152_mouse_pbpk') and",
    "modellib('Lee_2022_IDP73152_dog_pbpk')."
  )
  reference <- paste(
    "Lee M, Jeong YS, Kim MS, An KM, Chung SJ. Prediction of Pharmacokinetics",
    "of IDP-73152 in Humans Using Physiologically-Based Pharmacokinetics.",
    "Pharmaceutics. 2022;14(6):1157. doi:10.3390/pharmaceutics14061157.",
    "ODEs from Appendix A; physiology from Supplementary Table S1;",
    "gastrointestinal transit constants from Supplementary Table S2;",
    "tissue:plasma ratios from Table 2; in vitro disposition from the",
    "Results; absorption scaling factors from Section 3.3."
  )
  vignette <- "Lee_2022_IDP73152"
  paper_specific_parameters <- c(
    "cluint",
    "fscale_absorption_species",
    "sf_absorption_large_intestine",
    "kt_cecum",
    "kt_colon",
    "k_stomach_duodenum"
  )

  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- "stomach"

  paper_specific_compartments <- c("testis")

  compartmentData <- list(
    stomach = list(analyte = "IDP-73152", units = "mg", specimen = "administration site", verified = TRUE),
    duodenum = list(analyte = "IDP-73152", units = "mg", specimen = "administration site", verified = TRUE),
    jejunum = list(analyte = "IDP-73152", units = "mg", specimen = "administration site", verified = TRUE),
    ileum = list(analyte = "IDP-73152", units = "mg", specimen = "administration site", verified = TRUE),
    cecum = list(analyte = "IDP-73152", units = "mg", specimen = "administration site", verified = TRUE),
    colon = list(analyte = "IDP-73152", units = "mg", specimen = "administration site", verified = TRUE),
    adipose = list(analyte = "IDP-73152", units = "mg", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "IDP-73152", units = "mg", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "IDP-73152", units = "mg", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "IDP-73152", units = "mg", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "IDP-73152", units = "mg", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "IDP-73152", units = "mg", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "IDP-73152", units = "mg", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "IDP-73152", units = "mg", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "IDP-73152 (gut + spleen)", units = "mg", specimen = "tissue", verified = TRUE),
    testis = list(analyte = "IDP-73152", units = "mg", specimen = "tissue", verified = TRUE),
    venous = list(analyte = "IDP-73152", units = "mg", specimen = "whole blood", verified = TRUE),
    arterial = list(analyte = "IDP-73152", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "healthy adult male volunteers",
    weight_range = "65 kg reference body weight for the physiology (Table S1)",
    sex_female_pct = 0,
    disease_state = "healthy male volunteers",
    dose_range = "Single oral 640 and 1280 mg",
    regions = "Korea (phase 1 study, ClinicalTrials.gov NCT01904318)",
    notes = paste(
      "Bottom-up PBPK prediction, not a population fit. The animal model",
      "structure was extended to humans by substituting human physiology",
      "(Table S1), fu, blood:plasma ratio and liver-microsomal intrinsic",
      "clearance; tissue:plasma ratios were rescaled from the rat as",
      "Kp = Kp,rat * fu / fu_rat. Human absorption used ka = 2*Peff/R",
      "directly (no SF/ASF). Human plasma observations (n = 8 per dose) came",
      "from a published phase 1 study and were used only for comparison; no",
      "human data informed the structural parameters. Only oral",
      "administration was studied in humans. No inter-individual variance or",
      "residual-error magnitude is reported, so the model is typical-value",
      "only."
    )
  )

  ini({
    # --- Tissue volumes (L) = Table S1 fractional volume (FV) * body weight ---
    v_lung <- fixed(1.1375)
    label("Volume of lung (L)") # Table S1 FV 0.0175 * BW 65 kg
    v_adipose <- fixed(17.81)
    label("Volume of adipose (L)") # Table S1 FV 0.274 * BW 65 kg
    v_muscle <- fixed(22.75)
    label("Volume of muscle (L)") # Table S1 FV 0.35 * BW 65 kg
    v_liver <- fixed(1.469)
    label("Volume of liver (L)") # Table S1 FV 0.0226 * BW 65 kg
    v_spleen <- fixed(0.1703)
    label("Volume of spleen (L)") # Table S1 FV 0.00262 * BW 65 kg
    v_heart <- fixed(0.31395)
    label("Volume of heart (L)") # Table S1 FV 0.00483 * BW 65 kg
    v_brain <- fixed(1.495)
    label("Volume of brain (L)") # Table S1 FV 0.023 * BW 65 kg
    v_kidney <- fixed(0.3354)
    label("Volume of kidney (L)") # Table S1 FV 0.00516 * BW 65 kg
    v_skin <- fixed(2.6195)
    label("Volume of skin (L)") # Table S1 FV 0.0403 * BW 65 kg
    v_testis <- fixed(0.04381)
    label("Volume of testis (L)") # Table S1 FV 0.000674 * BW 65 kg
    v_venous <- fixed(4.1405)
    label("Volume of venous blood (L)") # Table S1 FV 0.0637 * BW 65 kg
    v_arterial <- fixed(2.0735)
    label("Volume of arterial blood (L)") # Table S1 FV 0.0319 * BW 65 kg
    # --- Blood flows (L/h). q_co = cardiac output; lung flow = q_co; Table S1 ---
    q_cardiac_output <- fixed(324.18)
    label("Cardiac output / lung blood flow (L/h)") # Table S1 CO 90.05 mL/s * 3.6
    q_adipose <- fixed(21.2986)
    label("Blood flow to adipose (L/h)") # Table S1 6.57% CO
    q_muscle <- fixed(40.8467)
    label("Blood flow to muscle (L/h)") # Table S1 12.6% CO
    q_liver <- fixed(81.045)
    label("Blood flow to liver (L/h)") # Table S1 25% CO
    q_spleen <- fixed(10.2117)
    label("Blood flow to spleen (L/h)") # Table S1 3.15% CO
    q_heart <- fixed(13.7452)
    label("Blood flow to heart (L/h)") # Table S1 4.24% CO
    q_brain <- fixed(45.7094)
    label("Blood flow to brain (L/h)") # Table S1 14.1% CO
    q_kidney <- fixed(74.2372)
    label("Blood flow to kidney (L/h)") # Table S1 22.9% CO
    q_skin <- fixed(18.8673)
    label("Blood flow to skin (L/h)") # Table S1 5.82% CO
    q_testis <- fixed(0.551106)
    label("Blood flow to testis (L/h)") # Table S1 0.17% CO
    # --- Tissue:plasma partition coefficients Kp (unitless) ---
    lkp_adipose <- fixed(log(1.09043))
    label("Log adipose:plasma partition coefficient (unitless)") # Table 2 Kp,ss 0.853 * fu 0.0744/fu_rat 0.0582
    lkp_brain <- fixed(log(0.0931918))
    label("Log brain:plasma partition coefficient (unitless)") # Table 2 Kp,ss 0.0729 * fu 0.0744/fu_rat 0.0582
    lkp_heart <- fixed(log(2.74845))
    label("Log heart:plasma partition coefficient (unitless)") # Table 2 Kp,ss 2.15 * fu 0.0744/fu_rat 0.0582
    lkp_kidney <- fixed(log(11.0961))
    label("Log kidney:plasma partition coefficient (unitless)") # Table 2 Kp,ss 8.68 * fu 0.0744/fu_rat 0.0582
    lkp_liver <- fixed(log(18.5444))
    label("Log liver:plasma partition coefficient (unitless)") # Table 2 Kp,ss 12.2 * fu 0.0744/fu_rat 0.0582 / (1-ER 0.159) [Eq 11]
    lkp_lung <- fixed(log(9.11464))
    label("Log lung:plasma partition coefficient (unitless)") # Table 2 Kp,ss 7.13 * fu 0.0744/fu_rat 0.0582
    lkp_muscle <- fixed(log(1.75134))
    label("Log muscle:plasma partition coefficient (unitless)") # Table 2 Kp,ss 1.37 * fu 0.0744/fu_rat 0.0582
    lkp_skin <- fixed(log(1.38062))
    label("Log skin:plasma partition coefficient (unitless)") # Table 2 Kp,ss 1.08 * fu 0.0744/fu_rat 0.0582
    lkp_spleen <- fixed(log(6.16165))
    label("Log spleen:plasma partition coefficient (unitless)") # Table 2 Kp,ss 4.82 * fu 0.0744/fu_rat 0.0582
    lkp_testis <- fixed(log(0.432082))
    label("Log testis:plasma partition coefficient (unitless)") # Table 2 Kp,ss 0.338 * fu 0.0744/fu_rat 0.0582
    # --- Disposition ---
    fu <- fixed(0.0744)
    label("Fraction unbound in plasma (unitless)") # Results 3.1.2 fu,p
    bpr <- fixed(1.24)
    label("Blood-to-plasma concentration ratio (unitless)") # Results 3.1.2 BP
    cluint <- fixed(206)
    label("Whole-liver unbound intrinsic clearance (L/h)") # Results 3.1.3 CLu,int,H (microsomes)
    # --- Oral absorption (CAT model) ---
    ka_base <- fixed(1.83342)
    label("Human segmental absorption rate constant (1/h)") # Papp 31.2e-6 cm/s A-to-B [Results 3.1.1] -> Eq 14 Peff 3.896e-4 cm/s -> Eq 15 ka=2*Peff/1.53cm
    fscale_absorption_species <- fixed(1)
    label("Inter-species absorption scaling factor (unitless)") # reference species, SF=1 (Section 2.4.4)
    sf_absorption_large_intestine <- fixed(1)
    label("Large-intestine absorption scale factor (unitless)") # not applied for this species, ASF=1 (Section 2.4.2)
    k_stomach_duodenum <- fixed(4)
    label("Gastric emptying rate constant (1/h)") # Table S2 Stomach emptying
    kt_duodenum <- fixed(4)
    label("duodenum transit rate constant (1/h)") # Table S2 Duodenum
    kt_jejunum <- fixed(0.606)
    label("jejunum transit rate constant (1/h)") # Table S2 Jejunum
    kt_ileum <- fixed(0.787)
    label("ileum transit rate constant (1/h)") # Table S2 Ileum
    kt_cecum <- fixed(0.251)
    label("cecum transit rate constant (1/h)") # Table S2 Caecum
    kt_colon <- fixed(0.0838)
    label("colon transit rate constant (1/h)") # Table S2 Colon

    # --- Residual error ---
    # Deterministic bottom-up prediction; the paper reports no residual-error
    # magnitude, so it is fixed at zero rather than invented.
    propSd <- fixed(0)
    label("Proportional residual error; ZERO - not reported (fraction)")
  })
  model({
    # Rest-of-body is a flow-through term (no compartment): Appendix A venous
    # equation carries QRE * Cart,blood and Vss (Eq 10) sums only the ten named
    # tissues, so the rest of the body stores no drug.
    q_rest <- q_cardiac_output - (q_adipose + q_brain + q_heart + q_kidney + q_muscle +
      q_skin + q_testis + q_liver)
    # Total hepatic flow q_liver = hepatic-artery + portal (gut/spleen) flow;
    # the spleen compartment supplies the portal share q_spleen (Appendix A).
    q_hepatic_artery <- q_liver - q_spleen

    # Tissue:plasma partition coefficients (back-transformed from log scale).
    kp_adipose <- exp(lkp_adipose)
    kp_brain <- exp(lkp_brain)
    kp_heart <- exp(lkp_heart)
    kp_kidney <- exp(lkp_kidney)
    kp_liver <- exp(lkp_liver)
    kp_lung <- exp(lkp_lung)
    kp_muscle <- exp(lkp_muscle)
    kp_skin <- exp(lkp_skin)
    kp_spleen <- exp(lkp_spleen)
    kp_testis <- exp(lkp_testis)

    # Segmental absorption rate constants (Eqs 15-18). Small intestine
    # (duodenum, jejunum, ileum) uses ka_base * SF; large intestine (cecum,
    # colon) multiplies by ASF. For human and dog ASF = 1; for the reference
    # human SF = 1 as well, so the same expressions serve every species.
    ka_si <- ka_base * fscale_absorption_species
    ka_li <- ka_base * fscale_absorption_species * sf_absorption_large_intestine

    # Concentrations (mg/L = ug/mL). Blood pools: amount / volume = blood conc.
    # Tissues: amount / volume = tissue conc; the venous blood leaving a tissue
    # is C_tissue * BP / Kp (Appendix A).
    c_venous <- venous / v_venous
    c_arterial <- arterial / v_arterial
    c_adipose <- adipose / v_adipose
    c_brain <- brain / v_brain
    c_heart <- heart / v_heart
    c_kidney <- kidney / v_kidney
    c_liver <- liver / v_liver
    c_lung <- lung / v_lung
    c_muscle <- muscle / v_muscle
    c_skin <- skin / v_skin
    c_spleen <- spleen / v_spleen
    c_testis <- testis / v_testis

    # Gastrointestinal lumen transit + absorption (Eqs 12-13), amounts in mg.
    d/dt(stomach) <- -k_stomach_duodenum * stomach
    d/dt(duodenum) <- k_stomach_duodenum * stomach - (kt_duodenum + ka_si) * duodenum
    d/dt(jejunum) <- kt_duodenum * duodenum - (kt_jejunum + ka_si) * jejunum
    d/dt(ileum) <- kt_jejunum * jejunum - (kt_ileum + ka_si) * ileum
    d/dt(cecum) <- kt_ileum * ileum - (kt_cecum + ka_li) * cecum
    d/dt(colon) <- kt_cecum * cecum - (kt_colon + ka_li) * colon
    absorption <- ka_si * (duodenum + jejunum + ileum) + ka_li * (cecum + colon)

    # Perfusion-limited tissues (Appendix A): Vt dCt/dt = Qt (Cart - Ct BP/Kp).
    d/dt(adipose) <- q_adipose * (c_arterial - c_adipose * bpr / kp_adipose)
    d/dt(brain) <- q_brain * (c_arterial - c_brain * bpr / kp_brain)
    d/dt(heart) <- q_heart * (c_arterial - c_heart * bpr / kp_heart)
    d/dt(kidney) <- q_kidney * (c_arterial - c_kidney * bpr / kp_kidney)
    d/dt(muscle) <- q_muscle * (c_arterial - c_muscle * bpr / kp_muscle)
    d/dt(skin) <- q_skin * (c_arterial - c_skin * bpr / kp_skin)
    d/dt(testis) <- q_testis * (c_arterial - c_testis * bpr / kp_testis)

    # Lung (Appendix A): Cart replaced by Cven, blood flow = cardiac output.
    d/dt(lung) <- q_cardiac_output * (c_venous - c_lung * bpr / kp_lung)

    # Spleen = gut + spleen: perfusion-limited, plus the oral absorption input;
    # drains (portal) into the liver.
    d/dt(spleen) <- q_spleen * (c_arterial - c_spleen * bpr / kp_spleen) +
      absorption

    # Liver (Appendix A): hepatic-artery arterial inflow + portal inflow from
    # the gut/spleen - total hepatic outflow - well-stirred hepatic
    # elimination of unbound drug (Eq 9 intrinsic clearance; Kp is the Eq 11
    # extraction-corrected operative value).
    d/dt(liver) <- q_hepatic_artery * c_arterial +
      q_spleen * c_spleen * bpr / kp_spleen -
      q_liver * c_liver * bpr / kp_liver -
      cluint * fu * c_liver / kp_liver

    # Venous blood (Appendix A): returns from the eight tissues that drain to
    # venous (spleen drains to liver instead), the flow-through rest of body,
    # minus the cardiac output to the lung.
    d/dt(venous) <- q_adipose * c_adipose * bpr / kp_adipose +
      q_brain * c_brain * bpr / kp_brain +
      q_heart * c_heart * bpr / kp_heart +
      q_kidney * c_kidney * bpr / kp_kidney +
      q_liver * c_liver * bpr / kp_liver +
      q_muscle * c_muscle * bpr / kp_muscle +
      q_skin * c_skin * bpr / kp_skin +
      q_testis * c_testis * bpr / kp_testis +
      q_rest * c_arterial -
      q_cardiac_output * c_venous

    # Arterial blood (Appendix A): lung outflow minus arterial outflow.
    d/dt(arterial) <- q_cardiac_output * (c_lung * bpr / kp_lung - c_arterial)

    # Observation: plasma concentration = venous blood concentration / BP.
    Cc <- c_venous / bpr
    Cc ~ prop(propSd)
  })
}
