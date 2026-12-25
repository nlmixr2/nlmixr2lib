Kalra_2025_interferon_alfa_mouse_qsp <- function() {
  description <- paste(
    "QSP. In vitro (primary mouse hepatocytes). Mechanistic intracellular",
    "JAK/STAT signalling model of murine interferon-alpha (mu-IFN-alpha-4)",
    "describing step-wise IFN-alpha binding to IFNAR2 and IFNAR1, SOCS1-",
    "mediated negative feedback on the activated receptor complex, STAT2/",
    "STAT1/IRF9 recruitment to form ISGF3, nuclear-cytoplasmic shuttling,",
    "ISGF3 binding to nuclear ISRE DNA sites, and transcription and",
    "translation of IRF9, SOCS1, and the antiviral biomarker Mx2 (22 ODE",
    "states, 23 reactions R1-R23, seconds timescale, concentrations in",
    "nmol/L). Parameterized with ensemble member Model 1 from S1 Text Table",
    "B and the authors' deposited MoBi file Model 1.pkml; the whole-body",
    "PK-Sim/MoBi mouse PBPK layer is excluded as platform PBPK. Initial",
    "IFN-alpha exposure is applied as a bolus concentration (nmol/L) into",
    "the ifn compartment (e.g., 0.13 nmol/L for 5 U/mL, 13 nmol/L for",
    "500 U/mL, 1.39 nmol/L for the in vitro-in vivo comparison). The",
    "primary observation Cc is cytoplasmic Mx2 concentration (nmol/L);",
    "deterministic QSP model with no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Kalra P, Kister B, Fendt R, Koster M, Pulverer J, Sahle S, Kuepfer L,",
    "Kummer U. A comparative computational analysis of IFN-alpha",
    "pharmacokinetics and its induced cellular response in mice and humans.",
    "PLoS Comput Biol. 2025;21(9):e1013509.",
    "doi:10.1371/journal.pcbi.1013509. PMID:40997098. PMCID:PMC12500084.",
    "Reactions R1-R23 from S1 Text Table A; kinetic parameters (Model 1 of",
    "the 10-member ensemble) from S1 Text Table B; receptor baseline",
    "concentrations from S1 Text Table D; exact rate laws, initial species",
    "concentrations, and mouse hepatocyte compartment volumes cross-checked",
    "against the authors' published MoBi implementation at",
    "https://github.com/fbergmann/IFN-alpha-PLOS (Model 1.pkml).",
    sep = " "
  )
  vignette <- "Kalra_2025_interferon_alfa_mouse_qsp"
  units <- list(
    time = "s",
    dosing = "nmol/L",
    concentration = "nmol/L"
  )
  dosing <- c("ifn")

  # All 22 states are paper-mechanistic intracellular JAK/STAT pathway
  # species (S1 Text Table A and Model 1.pkml).
  paper_specific_compartments <- c(
    "ifn",
    "ifnar2",
    "ifna_ifnar2",
    "ifnar1",
    "rec_act",
    "stat2c",
    "rec2",
    "stat1c",
    "rec21",
    "irf9c",
    "isgf3c",
    "mrna_socs1",
    "mrna_irf9",
    "mrna_mx2",
    "socs1",
    "mx2",
    "stat1n",
    "stat2n",
    "irf9n",
    "isgf3n",
    "isre_open",
    "isre_occ"
  )
  paper_specific_parameters <- c(
    "ifnar1_0",
    "ifnar2_0",
    "irf9c_0",
    "irf9n_0",
    "isre_open_0",
    "k_dna_bind",
    "k_dna_dephos",
    "k_irf9_ex",
    "k_isgf3",
    "k_isgf3_imp",
    "k_rec2",
    "k_rec21",
    "k_stat1_ex",
    "k_stat2_ex",
    "k_tx_mx2",
    "k_tx_socs",
    "keq_dna_bind",
    "keq_irf9",
    "keq_stat1",
    "keq_stat2",
    "kms_socs",
    "koff_ifnar1",
    "koff_ifnar2",
    "stat1c_0",
    "stat1n_0",
    "stat2c_0",
    "stat2n_0",
    "v_cell",
    "v_nuc"
  )

  compartmentData <- list(
    ifn = list(
      analyte = "free murine interferon-alpha (mu-IFN-alpha-4)",
      units = "nmol/L",
      specimen = "culture medium",
      verified = TRUE
    ),
    ifnar2 = list(
      analyte = "free IFNAR2 receptor subunit",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ifna_ifnar2 = list(
      analyte = "binary IFN-alpha:IFNAR2 ligand-receptor complex",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ifnar1 = list(
      analyte = "free IFNAR1 receptor subunit",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    rec_act = list(
      analyte = "activated heterotrimeric IFN-alpha:IFNAR1:IFNAR2 receptor complex",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    stat2c = list(
      analyte = "cytoplasmic STAT2 protein",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    rec2 = list(
      analyte = "activated receptor complex bound to phosphorylated STAT2",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    stat1c = list(
      analyte = "cytoplasmic STAT1 protein",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    rec21 = list(
      analyte = "activated receptor complex bound to STAT1-STAT2 heterodimer",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    irf9c = list(
      analyte = "cytoplasmic IRF9 protein",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    isgf3c = list(
      analyte = "cytoplasmic ISGF3 (pSTAT1-pSTAT2-IRF9) transcription complex",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_socs1 = list(
      analyte = "cytoplasmic SOCS1 mRNA",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_irf9 = list(
      analyte = "cytoplasmic IRF9 mRNA",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_mx2 = list(
      analyte = "cytoplasmic Mx2 mRNA",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    socs1 = list(
      analyte = "cytoplasmic SOCS1 negative-feedback protein",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    mx2 = list(
      analyte = "cytoplasmic Mx2 antiviral protein",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    stat1n = list(
      analyte = "nuclear STAT1 protein",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    stat2n = list(
      analyte = "nuclear STAT2 protein",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    irf9n = list(
      analyte = "nuclear IRF9 protein",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    isgf3n = list(
      analyte = "nuclear ISGF3 transcription complex",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    isre_open = list(
      analyte = "unoccupied nuclear ISGF3 DNA binding sites (ISRE)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    isre_occ = list(
      analyte = "ISGF3-occupied nuclear DNA binding sites (ISRE)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (primary mouse hepatocytes, Mx2Luc transgenic C57BL/6)",
    n_subjects = NA_integer_,
    disease_state = "healthy transgenic mice (primary hepatocyte culture)",
    dose_range = "5 and 500 U/mL (0.13 and 13 nmol/L) time-course; 0.13 to 65 nmol/L (5 to 2500 U/mL) 24-h dose-response",
    notes = paste(
      "Primary mouse hepatocytes isolated from Mx2Luc transgenic mice",
      "expressing firefly luciferase under the Mx2 promoter, stimulated with",
      "murine IFN-alpha-4 (specific activity 1.4e8 U/mg; 500 U/mL = 13 nmol/L).",
      "Time-resolved Mx2-Luciferase measurements collected over 0-34.5 h",
      "(6 replicates per dose, S1 Data sheet Figure 3) and 24-h dose-response",
      "measurements across 8 concentrations (4 replicates per dose, S1 Data",
      "sheet Figure 4). Upstream JAK/STAT kinetic parameters and initial",
      "protein concentrations were transferred from the human hepatocyte",
      "model (Kalra et al. 2019, PMC6374012); ligand-receptor kinetics were",
      "taken from the mouse PBPK model (S1 Text Table B); Mx2 transcription,",
      "mRNA degradation, translation, and protein degradation rates were",
      "fitted to the murine in vitro data.",
      sep = " "
    )
  )

  ini({
    # R1: IFN-alpha degradation in vitro (fitted in Kalra 2025)
    kdeg_ifn        <- 1.00116e-5;           label("In vitro IFN-alpha degradation rate constant (1/s)")                                # S1 Text Table B Model 1 R1 k1 (1.00e-5 1/s); Model 1.pkml IFN efflux|k1_2 = 0.000600696 /min / 60

    # R2 & R3: Receptor binding taken from the mouse PBPK model (S1 Text Table B bottom block)
    koff_ifnar2     <- fixed(0.03);          label("IFN-alpha:IFNAR2 complex dissociation rate constant (1/s)")                       # S1 Text Table B R2/M1 k_off (0.03 1/s); Model 1.pkml IFNAR2_IFNA_binding|k1_9 = 1.8 /min / 60
    kd_ifnar2       <- fixed(3.0);           label("IFN-alpha:IFNAR2 equilibrium dissociation constant (nmol/L)")                     # S1 Text Table B R2/M1 kd (3 nmol/L); Model 1.pkml IFNAR2_IFNA_binding|keq_5 = 0.003 umol/L * 1000
    koff_ifnar1     <- fixed(1.66667e-5);    label("Activated receptor complex dissociation rate constant (1/s)")                     # S1 Text Table B R3/M2 k_off (1.67e-5 1/s); Model 1.pkml IFN Receptor|k1_1 = 0.001000002 /min / 60
    kd_ifnar1       <- fixed(0.0100834);     label("IFNA-IFNAR2:IFNAR1 equilibrium dissociation constant (nmol/L)")                   # S1 Text Table B R3/M2 kd (0.0100834 nmol/L); Model 1.pkml IFN Receptor|keq_1 = 1.00834e-5 umol/L * 1000

    # R4: SOCS1-catalyzed negative feedback on activated receptor complex (inherited from human model)
    vmax_socs       <- fixed(1.90736);       label("Maximum rate of SOCS1-mediated receptor deactivation (nmol/L/s)")                 # S1 Text Table B R4/M3 V (1.90736 nmol/(L*s)); Model 1.pkml SOCS Receptor degradation|V = 0.1144416 umol/(L*min) * 1000/60
    kms_socs        <- fixed(0.00180491);    label("Michaelis constant of activated receptor for SOCS1 feedback (nmol/L)")            # S1 Text Table B R4/M3 Kms (0.00180491 nmol/L); Model 1.pkml SOCS Receptor degradation|Kms = 1.80491e-6 umol/L * 1000
    ka_socs         <- fixed(410.13);        label("Activation constant of SOCS1 for receptor deactivation (nmol/L)")                 # S1 Text Table B R4/M3 Ka (410.13 nmol/L); Model 1.pkml SOCS Receptor degradation|Ka = 0.41013 umol/L * 1000

    # R5-R7: Cytoplasmic STAT2, STAT1, and IRF9 recruitment to form ISGF3c (inherited from human model)
    k_rec2          <- fixed(0.00384762);    label("Second-order association rate of activated receptor and STAT2c (L/nmol/s)")       # S1 Text Table B R5/M6 k1 (0.00384762 L/(nmol*s)); Model 1.pkml Rec2 Binding|k1_4 = 230.8572 L/(umol*min) / 60000
    k_rec21         <- fixed(0.0111374);     label("Second-order association rate of Rec2 and STAT1c (L/nmol/s)")                     # S1 Text Table B R6/M7 k1 (0.0111374 L/(nmol*s)); Model 1.pkml Rec1 Binding|k1_5 = 668.244 L/(umol*min) / 60000
    k_isgf3         <- fixed(14.9349);       label("Second-order rate of ISGF3c formation from Rec21 and IRF9c (L/nmol/s)")           # S1 Text Table B R7/M8 k1 (14.9349 L/(nmol*s)); Model 1.pkml ISGF-3c complex building final|k1_6 = 896094 L/(umol*min) / 60000

    # R8-R11: SOCS1 and IRF9 mRNA transcription and degradation (inherited from human model)
    k_tx_socs       <- fixed(0.000100026);   label("SOCS1 mRNA transcription rate constant (1/s)")                                    # S1 Text Table B R8/M9 k1 (0.000100026 1/s); Model 1.pkml Transcription SOCS|k1_14 = 0.00600156 /min / 60
    kdeg_mrna_socs  <- fixed(3.66229e-5);    label("SOCS1 mRNA degradation rate constant (1/s)")                                      # S1 Text Table B R9/M10 k1 (3.66e-5 1/s); Model 1.pkml mRNA_SOCS degradation|k_12 = 0.002197374 /min / 60
    vmax_tx_irf9    <- fixed(0.00656709);    label("Maximum rate of IRF9 mRNA transcription (nmol/L/s)")                              # S1 Text Table B R10/M11 k (0.00656709 nmol/(L*s)); Model 1.pkml Transcription|k = 0.0003940254 umol/(L*min) * 1000/60
    ka_tx_irf9      <- fixed(0.379743);      label("Half-saturation constant for IRF9 mRNA transcription (nmol/L)")                   # S1 Text Table B R10/M11 Ka (0.379743 nmol/L); Model 1.pkml Transcription|Ka = 0.000379743 umol/L * 1000
    kdeg_mrna_irf9  <- fixed(1.47614e-5);    label("IRF9 mRNA degradation rate constant (1/s)")                                       # S1 Text Table B R11/M12 k1 (1.48e-5 1/s); Model 1.pkml mRNAc degradation|k1_13 = 0.000885684 /min / 60

    # R12-R13: Mx2 mRNA transcription and degradation (fitted in Kalra 2025, Model 1)
    k_tx_mx2        <- 0.0466707;            label("Mx2 mRNA transcription rate constant (1/s)")                                      # S1 Text Table B Model 1 R12/M13 k1 (0.0466707 1/s); Model 1.pkml Transcription Mx2|k1_Mx2 = 2.800242 /min / 60
    kdeg_mrna_mx2   <- 0.000116141;          label("Mx2 mRNA degradation rate constant (1/s)")                                        # S1 Text Table B Model 1 R13/M14 k1 (0.000116141 1/s); Model 1.pkml mRNAc_Mx2 degradation|k1_mRNAc_Mx2_deg = 0.00696846 /min / 60

    # R14-R15: IRF9c and SOCS1 protein synthesis and degradation (inherited from human model)
    kdeg_irf9       <- fixed(0.0007188931);  label("Cytoplasmic IRF9 degradation rate constant (1/s)")                                # S1 Text Table B R14/M15 irf9_deg (0.000718893 1/s); Model 1.pkml IRF9c synthesis|irf9_deg = 0.043133587536 /min / 60
    ksyn_irf9_const <- fixed(0.03235019);    label("Constitutive cytoplasmic IRF9 synthesis rate (nmol/L/s)")                         # S1 Text Table B R14/M15 k_const (0.0323502 nmol/(L*s)); Model 1.pkml IRF9c synthesis|k_const = 0.001941011439 umol/(L*min) * 1000/60
    kact_irf9       <- fixed(2.11394);       label("mRNA-driven cytoplasmic IRF9 translation rate constant (1/s)")                    # S1 Text Table B R14/M15 k_act (2.11394 1/s); Model 1.pkml IRF9c synthesis|k_act = 126.8364 /min / 60
    kact_socs       <- fixed(1.02536);       label("mRNA-driven SOCS1 translation rate constant (1/s)")                               # S1 Text Table B R15/M16 k_act (1.02536 1/s); Model 1.pkml SOCS synth|k_act_SOCS = 61.5216 /min / 60
    kdeg_socs       <- fixed(0.112138);      label("SOCS1 protein degradation rate constant (1/s)")                                   # S1 Text Table B R15/M16 k_deg (0.112138 1/s); Model 1.pkml SOCS synth|k_deg_SOCS = 6.72828 /min / 60

    # R16: Mx2 protein translation and degradation (fitted in Kalra 2025, Model 1)
    kact_mx2        <- 4.866e-5;             label("mRNA-driven Mx2 translation rate constant (1/s)")                                 # S1 Text Table B Model 1 R16/M17 k_act (4.87e-5 1/s); Model 1.pkml Mx2 synth|k_act_Mx2 = 0.0029196 /min / 60
    kdeg_mx2        <- 1.50629e-5;           label("Mx2 protein degradation rate constant (1/s)")                                     # S1 Text Table B Model 1 R16/M17 k_deg (1.51e-5 1/s); Model 1.pkml Mx2 synth|k_deg_Mx2 = 0.000903774 /min / 60

    # R17-R20: Nuclear-cytoplasmic transport (inherited from human model)
    k_stat1_ex      <- fixed(0.000497939);   label("STAT1 nuclear-cytoplasmic exchange clearance (L/s)")                              # S1 Text Table B R17/M18 k1 (0.000497939 L/s); Model 1.pkml transport reaction-STAT1c|k1_stat1 = 0.02987634 L/min / 60
    keq_stat1       <- fixed(0.000145781);   label("STAT1 nuclear-cytoplasmic equilibrium constant (unitless)")                       # S1 Text Table B R17/M18 keq (0.000145781); Model 1.pkml transport reaction-STAT1c|keq_stat1
    k_stat2_ex      <- fixed(4.83e-10);      label("STAT2 nuclear-cytoplasmic exchange clearance (L/s)")                              # S1 Text Table B R18/M19 k1 (4.83e-10 L/s); Model 1.pkml transport_stat2|k1_stat2 = 2.898e-8 L/min / 60
    keq_stat2       <- fixed(0.00875874);    label("STAT2 nuclear-cytoplasmic equilibrium constant (unitless)")                       # S1 Text Table B R18/M19 keq (0.00875874); Model 1.pkml transport_stat2|keq_stat2
    k_irf9_ex       <- fixed(1.28702e-7);    label("IRF9 nuclear-cytoplasmic exchange clearance (L/s)")                               # S1 Text Table B R19/M20 k1 (1.29e-7 L/s); Model 1.pkml transport_IRF9|k1_irf9n = 7.72212e-6 L/min / 60
    keq_irf9        <- fixed(2.06451);       label("IRF9 nuclear-cytoplasmic equilibrium constant (unitless)")                        # S1 Text Table B R19/M20 keq (2.06451); Model 1.pkml transport_IRF9|keq_irf9n
    k_isgf3_imp     <- fixed(1.71476e-5);    label("ISGF3 active nuclear import clearance (L/s)")                                     # S1 Text Table B R20/M21 k1 (1.71e-5 L/s); Model 1.pkml transport_Isgf3|k_isgf3c = 0.001028856 L/min / 60

    # R21-R23: Nuclear DNA binding, phosphatase-mediated dissociation, and IRF9n degradation
    k_dna_bind      <- fixed(9.7025);        label("Second-order association rate of ISGF3n with ISRE DNA sites (L/nmol/s)")          # S1 Text Table B R21/M22 k1 (9.7025 L/(nmol*s)); Model 1.pkml DNA binding ISGF-3n|k1_8 = 582150 L/(umol*min) / 60000
    keq_dna_bind    <- fixed(7.94912e-6);    label("Equilibrium association constant for ISGF3n DNA binding (L/nmol)")                # S1 Text Table B R21/M22 keq (7.95e-6 L/nmol); Model 1.pkml DNA binding ISGF-3n|keq_DNAbinding = 0.00794912 L/umol / 1000
    k_dna_dephos    <- fixed(0.659215);      label("Nuclear phosphatase dephosphorylation rate of occupied ISRE sites (1/s)")         # S1 Text Table B R22/M23 k1 (0.659215 1/s); Model 1.pkml DNA_ISGF-3n dephosphorlylation|k1_10 = 39.5529 /min / 60
    kdeg_irf9n      <- fixed(0.0007188931);  label("Nuclear IRF9 degradation rate constant (1/s)")                                    # S1 Text Table B R23/M24 k1 (0.000718893 1/s); Model 1.pkml IRF9n deg|k1_11 = 0.043133587536 /min / 60

    # Mouse liver hepatocyte compartment volumes (from Model 1.pkml Liver Pericentral zone)
    v_cell          <- fixed(0.0004693);     label("Mouse liver hepatocyte cytoplasmic compartment volume (L)")                       # Model 1.pkml Organism|Liver|Pericentral|Intracellular|Volume = 0.5 * 0.0013 * (1 - 0.163 - 0.115) L
    v_nuc           <- fixed(0.0001033);     label("Mouse liver hepatocyte nuclear compartment volume (L)")                           # Model 1.pkml Organism|Liver|Pericentral|Nucleus|Volume = 0.0001033 L

    # Baseline species concentrations (from S1 Text Table D and Model 1.pkml)
    ifnar1_0        <- fixed(0.1735101);     label("Baseline IFNAR1 receptor concentration (nmol/L)")                                 # S1 Text Table D (0.17351 nmol/L); Model 1.pkml IFNAR1|Reference concentration = 0.0001735100963 umol/L * 1000
    ifnar2_0        <- fixed(0.4639564);     label("Baseline IFNAR2 receptor concentration (nmol/L)")                                 # S1 Text Table D (0.463956 nmol/L); Model 1.pkml IFNAR2|Reference concentration = 0.0004639563624 umol/L * 1000
    stat1c_0        <- fixed(1335);          label("Initial cytoplasmic STAT1 concentration (nmol/L)")                                # Model 1.pkml Organism|Liver|Pericentral|Intracellular|STAT1c StartValue = 1.335 umol/L * 1000
    stat2c_0        <- fixed(479.1601424);   label("Initial cytoplasmic STAT2 concentration (nmol/L)")                                # Model 1.pkml Organism|Liver|Pericentral|Intracellular|STAT2c StartValue = 0.4791601424 umol/L * 1000
    irf9c_0         <- fixed(45);            label("Initial cytoplasmic IRF9 concentration (nmol/L)")                                 # Model 1.pkml Organism|Liver|Pericentral|Intracellular|IRF9c StartValue = 0.045 umol/L * 1000 (= ksyn_irf9_const / kdeg_irf9)
    stat1n_0        <- fixed(261);           label("Initial nuclear STAT1 concentration (nmol/L)")                                    # Model 1.pkml Organism|Liver|Pericentral|Nucleus|STAT1c StartValue = 0.261 umol/L * 1000
    stat2n_0        <- fixed(93.7695);       label("Initial nuclear STAT2 concentration (nmol/L)")                                    # Model 1.pkml Organism|Liver|Pericentral|Nucleus|STAT2c StartValue = 0.0937695 umol/L * 1000
    irf9n_0         <- fixed(7.94);          label("Initial nuclear IRF9 concentration (nmol/L)")                                     # Model 1.pkml Organism|Liver|Pericentral|Nucleus|IRF9c StartValue = 0.00794 umol/L * 1000
    isre_open_0     <- fixed(999.710279);    label("Initial unoccupied nuclear ISRE binding-site concentration (nmol/L)")             # Model 1.pkml Organism|Liver|Pericentral|Nucleus|Open ISGF-3n binding sites StartValue = 0.999710279 umol/L * 1000
  })

  model({
    # ==== Reaction rates (S1 Text Table A & Model 1.pkml) ==============
    # Concentration-based reaction rates are in nmol/(L*s); nuclear-
    # cytoplasmic transport fluxes (R17-R20) are in nmol/s and divided by
    # v_cell or v_nuc in the ODEs.

    # R1: IFN-alpha degradation in vitro
    v_r1  <- kdeg_ifn * ifn

    # R2: IFN-alpha + IFNAR2 <-> IFNA:IFNAR2 complex
    v_r2  <- (koff_ifnar2 / kd_ifnar2) * ifn * ifnar2 - koff_ifnar2 * ifna_ifnar2

    # R3: IFNA:IFNAR2 + IFNAR1 <-> Activated receptor complex
    v_r3  <- (koff_ifnar1 / kd_ifnar1) * ifna_ifnar2 * ifnar1 - koff_ifnar1 * rec_act

    # R4: SOCS1-mediated receptor deactivation (Eq. 3; S1 Text Table A)
    v_r4  <- (vmax_socs * rec_act * socs1) / ((kms_socs + rec_act) * (ka_socs + socs1))

    # R5-R7: STAT2c, STAT1c, and IRF9c recruitment (second-order mass action per Model 1.pkml)
    v_r5  <- k_rec2 * rec_act * stat2c
    v_r6  <- k_rec21 * rec2 * stat1c
    v_r7  <- k_isgf3 * rec21 * irf9c

    # R8-R13: ISRE-driven mRNA transcription and mRNA degradation
    v_r8  <- k_tx_socs * isre_occ
    v_r9  <- kdeg_mrna_socs * mrna_socs1
    # R10: Michaelis-Menten transcription of IRF9 mRNA per Model 1.pkml (Table A print omits saturation)
    v_r10 <- vmax_tx_irf9 * isre_occ / (isre_occ + ka_tx_irf9)
    v_r11 <- kdeg_mrna_irf9 * mrna_irf9
    v_r12 <- k_tx_mx2 * isre_occ
    v_r13 <- kdeg_mrna_mx2 * mrna_mx2

    # R14-R16: Translation and protein degradation (R14 per Model 1.pkml; Table A misprints parenthesis)
    v_r14 <- ksyn_irf9_const + kact_irf9 * mrna_irf9 - kdeg_irf9 * irf9c
    v_r15 <- kact_socs * mrna_socs1 - kdeg_socs * socs1
    v_r16 <- kact_mx2 * mrna_mx2 - kdeg_mx2 * mx2

    # R17-R20: Nuclear-cytoplasmic transport fluxes (nmol/s; positive = nucleus -> cytoplasm for R17-R19, cytoplasm -> nucleus for R20)
    v_r17 <- k_stat1_ex * (stat1n - stat1c / keq_stat1)
    v_r18 <- k_stat2_ex * (stat2n - stat2c / keq_stat2)
    v_r19 <- k_irf9_ex * (irf9n - irf9c / keq_irf9)
    v_r20 <- k_isgf3_imp * isgf3c

    # R21-R23: Nuclear DNA binding, phosphatase-mediated release, and nuclear IRF9 degradation
    v_r21 <- k_dna_bind * (isre_open * isgf3n - isre_occ / keq_dna_bind)
    v_r22 <- k_dna_dephos * isre_occ
    v_r23 <- kdeg_irf9n * irf9n

    # ==== ODE system (22 states, concentrations in nmol/L) =============
    d/dt(ifn)         <- -v_r1 - v_r2
    d/dt(ifnar2)      <- -v_r2 + v_r4
    d/dt(ifna_ifnar2) <-  v_r2 - v_r3
    d/dt(ifnar1)      <- -v_r3 + v_r4
    d/dt(rec_act)     <-  v_r3 - v_r4 - v_r5 + v_r7

    d/dt(stat2c)      <- -v_r5 + v_r18 / v_cell
    d/dt(rec2)        <-  v_r5 - v_r6
    d/dt(stat1c)      <- -v_r6 + v_r17 / v_cell
    d/dt(rec21)       <-  v_r6 - v_r7
    d/dt(irf9c)       <- -v_r7 + v_r14 + v_r19 / v_cell
    d/dt(isgf3c)      <-  v_r7 - v_r20 / v_cell

    d/dt(mrna_socs1)  <-  v_r8 - v_r9
    d/dt(mrna_irf9)   <-  v_r10 - v_r11
    d/dt(mrna_mx2)    <-  v_r12 - v_r13
    d/dt(socs1)       <-  v_r15
    d/dt(mx2)         <-  v_r16

    d/dt(stat1n)      <-  v_r22 - v_r17 / v_nuc
    d/dt(stat2n)      <-  v_r22 - v_r18 / v_nuc
    d/dt(irf9n)       <-  v_r22 - v_r23 - v_r19 / v_nuc
    d/dt(isgf3n)      <- -v_r21 + v_r20 / v_nuc
    d/dt(isre_open)   <- -v_r21 + v_r22
    d/dt(isre_occ)    <-  v_r21 - v_r22

    # ==== Initial conditions (S1 Text Table D & Model 1.pkml) ==========
    # All complexes, mRNAs, SOCS1, Mx2, ISGF3, and occupied ISRE start at 0.
    ifnar1(0)    <- ifnar1_0
    ifnar2(0)    <- ifnar2_0
    stat1c(0)    <- stat1c_0
    stat2c(0)    <- stat2c_0
    irf9c(0)     <- irf9c_0
    stat1n(0)    <- stat1n_0
    stat2n(0)    <- stat2n_0
    irf9n(0)     <- irf9n_0
    isre_open(0) <- isre_open_0

    # ==== Observation ==================================================
    # Cytoplasmic Mx2 antiviral protein concentration (nmol/L).
    # Deterministic QSP model: no IIV and no residual-error model.
    Cc <- mx2
  })
}
