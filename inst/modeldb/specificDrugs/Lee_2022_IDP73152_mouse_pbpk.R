Lee_2022_IDP73152_mouse_pbpk <- function() {
  description <- paste(
    "Preclinical (mouse). PBPK (whole-body, perfusion-limited, bottom-up,",
    "Berkeley Madonna). IDP-73152 (a peptide deformylase inhibitor)",
    "disposition in the mouse after intravenous and oral dosing (Lee et al.",
    "2022), using the rat-derived model structure with mouse physiology.",
    "Ten perfusion-limited tissues plus venous and arterial blood pools; the",
    "spleen compartment lumps the gut and spleen and drains (portal) into the",
    "liver, and a flow-through rest-of-body term closes the cardiac output.",
    "Oral doses enter the stomach lumen and transit a five-segment",
    "compartmental-absorption-and-transit (CAT) chain whose absorbed drug",
    "enters the gut/spleen compartment; a small-intestine absorption scaling",
    "factor SF and a large-intestine factor ASF (flip-flop kinetics) were",
    "fitted. Elimination is hepatic only. Tissue:plasma ratios are the rat",
    "Table 2 values rescaled by fu/fu_rat. Deterministic typical-value model",
    "with no IIV or residual error. Companion species:",
    "modellib('Lee_2022_IDP73152_rat_pbpk'),",
    "modellib('Lee_2022_IDP73152_dog_pbpk') and",
    "modellib('Lee_2022_IDP73152_human_pbpk')."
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
  dosing <- c("stomach", "venous")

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
    species = "mouse (ICR)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = NULL,
    weight_range = "18.2-21.4 g (0.02 kg reference body weight for the physiology)",
    sex_female_pct = 0,
    disease_state = "healthy male ICR mice",
    dose_range = "Intravenous 10 mg/kg; oral gavage 20 mg/kg",
    regions = "Korea (Ildong Pharmaceutical)",
    notes = paste(
      "Bottom-up PBPK prediction, not a population fit. The rat model",
      "structure was extended to the mouse by substituting mouse physiology",
      "(Table S1), fu and blood:plasma ratio, with tissue:plasma ratios",
      "rescaled from the rat as Kp = Kp,rat * fu / fu_rat. The absorption",
      "scaling factors SF (0.446) and ASF (0.0973) were fitted to the mouse",
      "oral profile. No inter-individual variance or residual-error magnitude",
      "is reported, so the model is typical-value only. Mouse NCA used a",
      "representative (pooled) concentration-time profile (Table 1 footnote)."
    )
  )

  ini({
    # --- Tissue volumes (L) = Table S1 fractional volume (FV) * body weight ---
    v_lung <- fixed(0.0001268)
    label("Volume of lung (L)") # Table S1 FV 0.00634 * BW 0.02 kg
    v_adipose <- fixed(0.001528)
    label("Volume of adipose (L)") # Table S1 FV 0.0764 * BW 0.02 kg
    v_muscle <- fixed(0.00738)
    label("Volume of muscle (L)") # Table S1 FV 0.369 * BW 0.02 kg
    v_liver <- fixed(0.00133)
    label("Volume of liver (L)") # Table S1 FV 0.0665 * BW 0.02 kg
    v_spleen <- fixed(8.06e-05)
    label("Volume of spleen (L)") # Table S1 FV 0.00403 * BW 0.02 kg
    v_heart <- fixed(8.74e-05)
    label("Volume of heart (L)") # Table S1 FV 0.00437 * BW 0.02 kg
    v_brain <- fixed(0.000334)
    label("Volume of brain (L)") # Table S1 FV 0.0167 * BW 0.02 kg
    v_kidney <- fixed(0.000312)
    label("Volume of kidney (L)") # Table S1 FV 0.0156 * BW 0.02 kg
    v_skin <- fixed(0.00282)
    label("Volume of skin (L)") # Table S1 FV 0.141 * BW 0.02 kg
    v_testis <- fixed(0.0001184)
    label("Volume of testis (L)") # Table S1 FV 0.00592 * BW 0.02 kg
    v_venous <- fixed(0.000904)
    label("Volume of venous blood (L)") # Table S1 FV 0.0452 * BW 0.02 kg
    v_arterial <- fixed(0.000456)
    label("Volume of arterial blood (L)") # Table S1 FV 0.0228 * BW 0.02 kg
    # --- Blood flows (L/h). q_co = cardiac output; lung flow = q_co; Table S1 ---
    q_cardiac_output <- fixed(0.6912)
    label("Cardiac output / lung blood flow (L/h)") # Table S1 CO 0.192 mL/s * 3.6
    q_adipose <- fixed(0.00774144)
    label("Blood flow to adipose (L/h)") # Table S1 1.12% CO
    q_muscle <- fixed(0.0926208)
    label("Blood flow to muscle (L/h)") # Table S1 13.4% CO
    q_liver <- fixed(0.203904)
    label("Blood flow to liver (L/h)") # Table S1 29.5% CO
    q_spleen <- fixed(0.00912384)
    label("Blood flow to spleen (L/h)") # Table S1 1.32% CO
    q_heart <- fixed(0.0284083)
    label("Blood flow to heart (L/h)") # Table S1 4.11% CO
    q_brain <- fixed(0.0462413)
    label("Blood flow to brain (L/h)") # Table S1 6.69% CO
    q_kidney <- fixed(0.129946)
    label("Blood flow to kidney (L/h)") # Table S1 18.8% CO
    q_skin <- fixed(0.0614477)
    label("Blood flow to skin (L/h)") # Table S1 8.89% CO
    q_testis <- fixed(0.00300672)
    label("Blood flow to testis (L/h)") # Table S1 0.435% CO
    # --- Tissue:plasma partition coefficients Kp (unitless) ---
    lkp_adipose <- fixed(log(0.823687))
    label("Log adipose:plasma partition coefficient (unitless)") # Table 2 Kp,ss 0.853 * fu 0.0562/fu_rat 0.0582
    lkp_brain <- fixed(log(0.0703948))
    label("Log brain:plasma partition coefficient (unitless)") # Table 2 Kp,ss 0.0729 * fu 0.0562/fu_rat 0.0582
    lkp_heart <- fixed(log(2.07612))
    label("Log heart:plasma partition coefficient (unitless)") # Table 2 Kp,ss 2.15 * fu 0.0562/fu_rat 0.0582
    lkp_kidney <- fixed(log(8.38172))
    label("Log kidney:plasma partition coefficient (unitless)") # Table 2 Kp,ss 8.68 * fu 0.0562/fu_rat 0.0582
    lkp_liver <- fixed(log(13.1189))
    label("Log liver:plasma partition coefficient (unitless)") # Table 2 Kp,ss 12.2 * fu 0.0562/fu_rat 0.0582 / (1-ER 0.102) [Eq 11]
    lkp_lung <- fixed(log(6.88498))
    label("Log lung:plasma partition coefficient (unitless)") # Table 2 Kp,ss 7.13 * fu 0.0562/fu_rat 0.0582
    lkp_muscle <- fixed(log(1.32292))
    label("Log muscle:plasma partition coefficient (unitless)") # Table 2 Kp,ss 1.37 * fu 0.0562/fu_rat 0.0582
    lkp_skin <- fixed(log(1.04289))
    label("Log skin:plasma partition coefficient (unitless)") # Table 2 Kp,ss 1.08 * fu 0.0562/fu_rat 0.0582
    lkp_spleen <- fixed(log(4.65436))
    label("Log spleen:plasma partition coefficient (unitless)") # Table 2 Kp,ss 4.82 * fu 0.0562/fu_rat 0.0582
    lkp_testis <- fixed(log(0.326385))
    label("Log testis:plasma partition coefficient (unitless)") # Table 2 Kp,ss 0.338 * fu 0.0562/fu_rat 0.0582
    # --- Disposition ---
    fu <- fixed(0.0562)
    label("Fraction unbound in plasma (unitless)") # Results 3.1.2 fu,p
    bpr <- fixed(1.31)
    label("Blood-to-plasma concentration ratio (unitless)") # Results 3.1.2 BP
    cluint <- fixed(0.539)
    label("Whole-liver unbound intrinsic clearance (L/h)") # Results 3.1.3 CLu,int,H (microsomes)
    # --- Oral absorption (CAT model) ---
    ka_base <- fixed(1.83342)
    label("Human segmental absorption rate constant (1/h)") # Papp 31.2e-6 cm/s A-to-B [Results 3.1.1] -> Eq 14 Peff 3.896e-4 cm/s -> Eq 15 ka=2*Peff/1.53cm
    fscale_absorption_species <- fixed(0.446)
    label("Inter-species absorption scaling factor (unitless)") # Section 3.3.1/3.3.2 fitted (Eq 16)
    sf_absorption_large_intestine <- fixed(0.0973)
    label("Large-intestine absorption scale factor (unitless)") # Section 3.3.1/3.3.2 fitted (Eq 18), rodent large intestine
    k_stomach_duodenum <- fixed(12.5)
    label("Gastric emptying rate constant (1/h)") # Table S2 Stomach emptying
    kt_duodenum <- fixed(0.667)
    label("duodenum transit rate constant (1/h)") # Table S2 Duodenum
    kt_jejunum <- fixed(2)
    label("jejunum transit rate constant (1/h)") # Table S2 Jejunum
    kt_ileum <- fixed(4.167)
    label("ileum transit rate constant (1/h)") # Table S2 Ileum
    kt_cecum <- fixed(0.962)
    label("cecum transit rate constant (1/h)") # Table S2 Caecum
    kt_colon <- fixed(0.13)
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
