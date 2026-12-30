Qi_2008_dopamine_qsp <- function() {
  description <- paste(
    "QSP. Biochemical Systems Theory (Generalized Mass Action, power-law ODE)",
    "model of human nigrostriatal presynaptic dopamine metabolism and",
    "oxidative stress (Qi, Miller & Voit 2008). Thirty-four ODE states cover",
    "the primary dopamine pathway (tyrosine, L-DOPA, intracellular/vesicular/",
    "extracellular dopamine, 3-MT, DOPAL, DOPAC, HVA, SAH, BH2, tyramine),",
    "neuromelanin synthesis (dopaquinone, PQQ, dopamine quinone, dopamine",
    "chrome, cyclodopa, L-dopachrome, DHI, indole-5,6-quinone, DHICA,",
    "melanin), prostaglandin H2, DOPAC quinone, reactive oxygen and nitrogen",
    "species (superoxide, intracellular and extracellular H2O2, hydroxyl",
    "radical, peroxynitrite, nitrogen dioxide), oxidized glutathione (GSSG),",
    "and dehydroascorbate (DHA). Eighteen independent enzyme activities",
    "(default 100 relative units each) and two transporter relative-activity",
    "multipliers (act_vmat2, act_dat; default 1) reproduce wild-type steady",
    "state (Table S1) and all genetic/pharmacological perturbations in",
    "Tables 1-2 (TH, COMT, DAT, VMAT2, MAO). Concentrations and fluxes are in",
    "relative units on an unstated relative time scale. Deterministic model",
    "with no drug dosing input, no IIV, and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Qi Z, Miller GW, Voit EO (2008).",
    "Computational Systems Analysis of Dopamine Metabolism.",
    "PLoS ONE 3(6):e2444. doi:10.1371/journal.pone.0002444.",
    "PMCID: PMC2435046.",
    "Full 34-ODE PLAS model implementation from Supporting Information",
    "Materials S1 (doi:10.1371/journal.pone.0002444.s001),",
    "steady-state values from Table S1 (doi:10.1371/journal.pone.0002444.s002),",
    "and independent variables from Table S2 (doi:10.1371/journal.pone.0002444.s003).",
    sep = " "
  )
  vignette <- "Qi_2008_dopamine_qsp"

  units <- list(
    time = "arbitrary time unit (not stated; relative BST model)",
    dosing = "none",
    concentration = "relative units (Table S1)"
  )

  paper_specific_compartments <- c(
    "tyr",
    "bh2",
    "tyramine",
    "ldopa",
    "dopa_q",
    "pqq",
    "da_i",
    "da_v",
    "da_e",
    "mt3",
    "dopal_e",
    "dopac_e",
    "hva",
    "sah",
    "pgh2",
    "da_q",
    "da_chrome",
    "cyclodopa",
    "dopachrome",
    "dhi",
    "iq",
    "dhica",
    "melanin",
    "dopal",
    "dopac",
    "dopac_q",
    "o2_rad",
    "h2o2",
    "h2o2_e",
    "ho_rad",
    "peroxynitrite",
    "no2_rad",
    "gssg",
    "dha"
  )
  paper_specific_parameters <- c(
    "act_dat",
    "act_vmat2",
    "enz_aadc",
    "enz_aldh",
    "enz_aldh_e",
    "enz_cat",
    "enz_comt",
    "enz_dct",
    "enz_gpx",
    "enz_gr",
    "enz_mao",
    "enz_mao_e",
    "enz_mif",
    "enz_pghs",
    "enz_sod",
    "enz_ssao",
    "enz_ssao_e",
    "enz_th",
    "enz_tyr",
    "enz_xo",
    "g_bh2_deg",
    "g_dachrome_dhi_mif",
    "g_dae_dai_dat",
    "g_dae_dopale_maoe",
    "g_dae_mt3_comt",
    "g_dai_autox",
    "g_dai_daq_pghs",
    "g_dai_daq_tyr",
    "g_dai_daq_xo",
    "g_dai_dav_vmat2",
    "g_dai_dopal_mao",
    "g_dai_downstream",
    "g_daq_dachrome",
    "g_daq_loss",
    "g_dav_dae_rel",
    "g_dha_deg",
    "g_dhi_iq_tyr",
    "g_dhica_melanin",
    "g_dopac_autox",
    "g_dopac_dopacq_no2",
    "g_dopac_dopacq_peroxy",
    "g_dopac_dopacq_sod",
    "g_dopac_dopacq_tyr",
    "g_dopace_deg",
    "g_dopace_hva_comt",
    "g_dopachrome_dhi_tyr",
    "g_dopachrome_dhica_dct",
    "g_dopacq_deg",
    "g_dopal_dopac_aldh",
    "g_dopale_dopace_aldhe",
    "g_dopaq_cyclodopa",
    "g_dopaq_cyclodopa_red",
    "g_dopaq_loss",
    "g_dopaq_pqq",
    "g_gssg_gr",
    "g_h2o2_cat",
    "g_h2o2_dha",
    "g_h2o2_fenton",
    "g_h2o2_gpx",
    "g_h2o2_nonenz",
    "g_h2o2_o2rad",
    "g_h2o2_sod",
    "g_h2o2e_deg",
    "g_haber_weiss",
    "g_horad_deg",
    "g_hva_deg",
    "g_iq_melanin",
    "g_ldopa_autox",
    "g_ldopa_dai_aadc",
    "g_melanin_deg",
    "g_mt3_hva_maoe",
    "g_no2_dopac_loss",
    "g_no2_in",
    "g_o2rad_dai_autox",
    "g_o2rad_dha",
    "g_o2rad_dopac_autox",
    "g_o2rad_ldopa_autox",
    "g_o2rad_nonenz",
    "g_o2rad_peroxy",
    "g_o2rad_sod",
    "g_peroxy_no2_dopac",
    "g_pgh2_deg",
    "g_pqq_deg",
    "g_sah_deg",
    "g_tyr_in",
    "g_tyr_ldopa_th",
    "g_tyr_tyr_loss",
    "g_tyr_tyr_prod",
    "g_tyr_tyramine_aadc",
    "g_tyramine_dai_tyr",
    "init_bh2",
    "init_cyclodopa",
    "init_da_chrome",
    "init_da_e",
    "init_da_i",
    "init_da_q",
    "init_da_v",
    "init_dha",
    "init_dhi",
    "init_dhica",
    "init_dopa_q",
    "init_dopac",
    "init_dopac_e",
    "init_dopac_q",
    "init_dopachrome",
    "init_dopal",
    "init_dopal_e",
    "init_gssg",
    "init_h2o2",
    "init_h2o2_e",
    "init_ho_rad",
    "init_hva",
    "init_iq",
    "init_ldopa",
    "init_melanin",
    "init_mt3",
    "init_no2_rad",
    "init_o2_rad",
    "init_peroxynitrite",
    "init_pgh2",
    "init_pqq",
    "init_sah",
    "init_tyr",
    "init_tyramine",
    "kord_inh",
    "kord_sub"
  )

  compartmentData <- list(
    tyr = list(
      analyte = "tyrosine (PLAS X1; Table S1 X1)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    bh2 = list(
      analyte = "dihydrobiopterin (PLAS X2; Table S1 X11)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    tyramine = list(
      analyte = "tyramine (PLAS X3; Table S1 X12)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    ldopa = list(
      analyte = "L-DOPA (PLAS X4; Table S1 X2)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    dopa_q = list(
      analyte = "dopaquinone (PLAS X5; Table S1 X14)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    pqq = list(
      analyte = "pyrrolo-quinoline quinone (PLAS X6; Table S1 X35)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    da_i = list(
      analyte = "intracellular dopamine (PLAS X7; Table S1 X3)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    da_v = list(
      analyte = "vesicular dopamine (PLAS X8; Table S1 X32)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    da_e = list(
      analyte = "extracellular dopamine (PLAS X9; Table S1 X33)",
      units = "unitless",
      specimen = "brain ISF",
      verified = TRUE
    ),
    mt3 = list(
      analyte = "3-methoxytyramine (PLAS X10; Table S1 X16)",
      units = "unitless",
      specimen = "brain ISF",
      verified = TRUE
    ),
    dopal_e = list(
      analyte = "extracellular DOPAL (PLAS X11; Table S1 X17)",
      units = "unitless",
      specimen = "brain ISF",
      verified = TRUE
    ),
    dopac_e = list(
      analyte = "extracellular DOPAC (PLAS X12; Table S1 X26)",
      units = "unitless",
      specimen = "brain ISF",
      verified = TRUE
    ),
    hva = list(
      analyte = "homovanillate (PLAS X13; Table S1 X27)",
      units = "unitless",
      specimen = "brain ISF",
      verified = TRUE
    ),
    sah = list(
      analyte = "S-adenosyl-L-homocysteine (PLAS X14; Table S1 X20)",
      units = "unitless",
      specimen = "brain ISF",
      verified = TRUE
    ),
    pgh2 = list(
      analyte = "prostaglandin H2 (PLAS X15; Table S1 X42)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    da_q = list(
      analyte = "dopamine quinone (PLAS X16; Table S1 X30)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    da_chrome = list(
      analyte = "dopamine chrome (PLAS X17; Table S1 X34)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    cyclodopa = list(
      analyte = "2-carboxy-2,3-dihydro-5,6-dihydroxyindole (PLAS X18; Table S1 X36)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    dopachrome = list(
      analyte = "L-dopachrome (PLAS X19; Table S1 X40)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    dhi = list(
      analyte = "5,6-dihydroxyindole (PLAS X20; Table S1 X37)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    iq = list(
      analyte = "indole-5,6-quinone (PLAS X21; Table S1 X38)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    dhica = list(
      analyte = "5,6-dihydroxyindole-2-carboxylate (PLAS X22; Table S1 X39)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    melanin = list(
      analyte = "melanin / neuromelanin (PLAS X23; Table S1 X4)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    dopal = list(
      analyte = "intracellular DOPAL (PLAS X24; Table S1 X23)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    dopac = list(
      analyte = "intracellular DOPAC (PLAS X25; Table S1 X24)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    dopac_q = list(
      analyte = "DOPAC quinone (PLAS X26; Table S1 X28)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    o2_rad = list(
      analyte = "superoxide radical O2-. (PLAS X27; Table S1 X70)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    h2o2 = list(
      analyte = "intracellular hydrogen peroxide (PLAS X28; Table S1 X71)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    h2o2_e = list(
      analyte = "extracellular hydrogen peroxide (PLAS X29; Table S1 X72)",
      units = "unitless",
      specimen = "brain ISF",
      verified = TRUE
    ),
    ho_rad = list(
      analyte = "hydroxyl radical HO. (PLAS X30; Table S1 X73)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    peroxynitrite = list(
      analyte = "peroxynitrite HO.---NO2. (PLAS X31; Table S1 X76)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    no2_rad = list(
      analyte = "nitrogen dioxide radical .NO2 (PLAS X32; Table S1 X77)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    gssg = list(
      analyte = "oxidized glutathione (PLAS X33; Table S1 X79)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    ),
    dha = list(
      analyte = "dehydroascorbate (PLAS X34; Table S1 X81)",
      units = "unitless",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human (in silico nigrostriatal presynaptic neuron; validated against mouse TH/COMT/DAT/VMAT2 perturbation data)",
    n_subjects = NA_integer_,
    n_studies = 0L,
    disease_state = "Healthy physiological nigrostriatal dopamine homeostasis with in silico perturbations relevant to Parkinson's disease pathogenesis and therapy (Qi 2008 Methods, p. 2-3).",
    dose_range = "(none; endogenous pathway QSP model with enzyme and transporter activity perturbations)",
    notes = paste(
      "Constructed de novo as a relative-unit Biochemical Systems Theory (BST)",
      "Generalized Mass Action (GMA) model anchored to expert neurochemistry",
      "opinion and literature databases (KEGG, BRENDA) rather than individual",
      "subject fitting (Qi 2008 Methods, p. 2-3; Materials S1). Validated",
      "against published mouse genetic knockout/heterozygote/hypomorph and",
      "pharmacological DAT-inhibition experiments (TH, COMT, DAT, VMAT2;",
      "Table 1, refs 38, 51-53) and explored for combined MAO inhibition plus",
      "VMAT2 activation (Table 2). All 34 ODEs and 18 enzyme activities",
      "(X1-X52) are encoded verbatim from Materials S1 Section S2 (PLAS",
      "implementation); VMAT2 and DAT relative activity multipliers (default 1)",
      "are exposed on their respective published transport terms so Table 1-2",
      "and Table S3 perturbations can be run directly without altering the",
      "published rate constants.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Independent enzyme activities (Materials S1 Sec S2, X35-X52;
    # Table S2, X50-X69). Baseline = 100 relative units for all enzymes.
    # ------------------------------------------------------------------
    enz_th     <- fixed(100); label("Tyrosine hydroxylase activity, PLAS X35 (unitless)")                           # Materials S1 Sec S2 X35 = 100; Table S2 X50
    enz_tyr    <- fixed(100); label("Tyrosinase activity, PLAS X36 (unitless)")                                     # Materials S1 Sec S2 X36 = 100; Table S2 X52
    enz_pghs   <- fixed(100); label("Prostaglandin G/H synthase activity, PLAS X37 (unitless)")                     # Materials S1 Sec S2 X37 = 100; Table S2 X53
    enz_xo     <- fixed(100); label("Xanthine oxidase activity, PLAS X38 (unitless)")                               # Materials S1 Sec S2 X38 = 100; Table S2 X54
    enz_aldh   <- fixed(100); label("Intracellular aldehyde dehydrogenase activity, PLAS X39 (unitless)")           # Materials S1 Sec S2 X39 = 100; Table S2 X55
    enz_mao    <- fixed(100); label("Intracellular monoamine oxidase activity, PLAS X40 (unitless)")                # Materials S1 Sec S2 X40 = 100; Table S2 X56
    enz_ssao   <- fixed(100); label("Intracellular semicarbazide-sensitive amine oxidase, PLAS X41 (unitless)")     # Materials S1 Sec S2 X41 = 100; Table S2 X57
    enz_aadc   <- fixed(100); label("DOPA decarboxylase activity, PLAS X42 (unitless)")                             # Materials S1 Sec S2 X42 = 100; Table S2 X59
    enz_dct    <- fixed(100); label("Dopachrome isomerase activity, PLAS X43 (unitless)")                           # Materials S1 Sec S2 X43 = 100; Table S2 X60
    enz_cat    <- fixed(100); label("Catalase activity, PLAS X44 (unitless)")                                       # Materials S1 Sec S2 X44 = 100; Table S2 X61
    enz_sod    <- fixed(100); label("Superoxide dismutase activity, PLAS X45 (unitless)")                           # Materials S1 Sec S2 X45 = 100; Table S2 X62
    enz_aldh_e <- fixed(100); label("Extracellular aldehyde dehydrogenase activity, PLAS X46 (unitless)")           # Materials S1 Sec S2 X46 = 100; Table S2 X63
    enz_mao_e  <- fixed(100); label("Extracellular monoamine oxidase activity, PLAS X47 (unitless)")                # Materials S1 Sec S2 X47 = 100; Table S2 X64
    enz_comt   <- fixed(100); label("Catechol O-methyltransferase activity, PLAS X48 (unitless)")                   # Materials S1 Sec S2 X48 = 100; Table S2 X65
    enz_gpx    <- fixed(100); label("Glutathione peroxidase activity, PLAS X49 (unitless)")                         # Materials S1 Sec S2 X49 = 100; Table S2 X66
    enz_gr     <- fixed(100); label("Glutathione reductase activity, PLAS X50 (unitless)")                          # Materials S1 Sec S2 X50 = 100; Table S2 X67
    enz_ssao_e <- fixed(100); label("Extracellular semicarbazide-sensitive amine oxidase, PLAS X51 (unitless)")     # Materials S1 Sec S2 X51 = 100; Table S2 X68
    enz_mif    <- fixed(100); label("Migration inhibitory factor activity, PLAS X52 (unitless)")                    # Materials S1 Sec S2 X52 = 100; Table S2 X69

    # Transporter relative-activity multipliers (absorbed into PLAS rate constants at baseline = 1;
    # Table S2 X89 VMAT2 and X90 DAT; perturbed in Tables 1-2 and Table S3)
    act_vmat2  <- fixed(1);   label("VMAT2 relative vesicular uptake activity multiplier (unitless)")               # Table S2 X89; Tables 1-2 & S3 (baseline = 1)
    act_dat    <- fixed(1);   label("DAT relative dopamine reuptake activity multiplier (unitless)")                # Table S2 X90; Tables 1 & S3 (baseline = 1)

    # ------------------------------------------------------------------
    # BST kinetic order defaults (Materials S1 Sec S1-S2; Qi 2008 p. 3)
    # ------------------------------------------------------------------
    kord_sub   <- fixed(0.5);  label("Default BST kinetic order for positive substrate dependence (unitless)")      # Materials S1 Sec S1-S2 (0.5)
    kord_inh   <- fixed(-0.3); label("Default BST kinetic order for metabolite feedback inhibition (unitless)")     # Materials S1 Sec S1-S2 (-0.3)

    # ------------------------------------------------------------------
    # Steady-state initial conditions (Materials S1 Sec S2 X1-X34; Table S1)
    # ------------------------------------------------------------------
    init_tyr           <- fixed(5000);  label("Initial tyrosine concentration, PLAS X1 (unitless)")                 # Materials S1 X1 = 5000; Table S1 X1
    init_bh2           <- fixed(10);    label("Initial dihydrobiopterin concentration, PLAS X2 (unitless)")         # Materials S1 X2 = 10; Table S1 X11
    init_tyramine      <- fixed(30);    label("Initial tyramine concentration, PLAS X3 (unitless)")                 # Materials S1 X3 = 30; Table S1 X12
    init_ldopa         <- fixed(100);   label("Initial L-DOPA concentration, PLAS X4 (unitless)")                   # Materials S1 X4 = 100; Table S1 X2
    init_dopa_q        <- fixed(5);     label("Initial dopaquinone concentration, PLAS X5 (unitless)")              # Materials S1 X5 = 5; Table S1 X14
    init_pqq           <- fixed(20);    label("Initial pyrrolo-quinoline quinone, PLAS X6 (unitless)")              # Materials S1 X6 = 20; Table S1 X35
    init_da_i          <- fixed(700);   label("Initial intracellular dopamine, PLAS X7 (unitless)")                 # Materials S1 X7 = 700; Table S1 X3
    init_da_v          <- fixed(53900); label("Initial vesicular dopamine, PLAS X8 (unitless)")                     # Materials S1 X8 = 53900; Table S1 X32
    init_da_e          <- fixed(400);   label("Initial extracellular dopamine, PLAS X9 (unitless)")                 # Materials S1 X9 = 400; Table S1 X33
    init_mt3           <- fixed(20);    label("Initial 3-methoxytyramine, PLAS X10 (unitless)")                     # Materials S1 X10 = 20; Table S1 X16
    init_dopal_e       <- fixed(10);    label("Initial extracellular DOPAL, PLAS X11 (unitless)")                   # Materials S1 X11 = 10; Table S1 X17
    init_dopac_e       <- fixed(100);   label("Initial extracellular DOPAC, PLAS X12 (unitless)")                   # Materials S1 X12 = 100; Table S1 X26
    init_hva           <- fixed(150);   label("Initial homovanillate, PLAS X13 (unitless)")                         # Materials S1 X13 = 150; Table S1 X27
    init_sah           <- fixed(5);     label("Initial S-adenosyl-L-homocysteine, PLAS X14 (unitless)")             # Materials S1 X14 = 5; Table S1 X20
    init_pgh2          <- fixed(5);     label("Initial prostaglandin H2, PLAS X15 (unitless)")                      # Materials S1 X15 = 5; Table S1 X42
    init_da_q          <- fixed(10);    label("Initial dopamine quinone, PLAS X16 (unitless)")                      # Materials S1 X16 = 10; Table S1 X30
    init_da_chrome     <- fixed(10);    label("Initial dopamine chrome, PLAS X17 (unitless)")                       # Materials S1 X17 = 10; Table S1 X34
    init_cyclodopa     <- fixed(5);     label("Initial cyclodopa, PLAS X18 (unitless)")                             # Materials S1 X18 = 5; Table S1 X36
    init_dopachrome    <- fixed(5);     label("Initial L-dopachrome, PLAS X19 (unitless)")                          # Materials S1 X19 = 5; Table S1 X40
    init_dhi           <- fixed(5);     label("Initial 5,6-dihydroxyindole, PLAS X20 (unitless)")                   # Materials S1 X20 = 5; Table S1 X37
    init_iq            <- fixed(5);     label("Initial indole-5,6-quinone, PLAS X21 (unitless)")                    # Materials S1 X21 = 5; Table S1 X38
    init_dhica         <- fixed(5);     label("Initial DHICA, PLAS X22 (unitless)")                                 # Materials S1 X22 = 5; Table S1 X39
    init_melanin       <- fixed(10);    label("Initial melanin, PLAS X23 (unitless)")                               # Materials S1 X23 = 10; Table S1 X4
    init_dopal         <- fixed(5);     label("Initial intracellular DOPAL, PLAS X24 (unitless)")                   # Materials S1 X24 = 5; Table S1 X23
    init_dopac         <- fixed(700);   label("Initial intracellular DOPAC, PLAS X25 (unitless)")                   # Materials S1 X25 = 700; Table S1 X24
    init_dopac_q       <- fixed(10);    label("Initial DOPAC quinone, PLAS X26 (unitless)")                         # Materials S1 X26 = 10; Table S1 X28
    init_o2_rad        <- fixed(5);     label("Initial superoxide radical, PLAS X27 (unitless)")                    # Materials S1 X27 = 5; Table S1 X70
    init_h2o2          <- fixed(5);     label("Initial intracellular H2O2, PLAS X28 (unitless)")                    # Materials S1 X28 = 5; Table S1 X71
    init_h2o2_e        <- fixed(2);     label("Initial extracellular H2O2, PLAS X29 (unitless)")                    # Materials S1 X29 = 2; Table S1 X72
    init_ho_rad        <- fixed(2);     label("Initial hydroxyl radical, PLAS X30 (unitless)")                      # Materials S1 X30 = 2; Table S1 X73
    init_peroxynitrite <- fixed(2);     label("Initial peroxynitrite, PLAS X31 (unitless)")                         # Materials S1 X31 = 2; Table S1 X76
    init_no2_rad       <- fixed(2);     label("Initial nitrogen dioxide radical, PLAS X32 (unitless)")              # Materials S1 X32 = 2; Table S1 X77
    init_gssg          <- fixed(100);   label("Initial oxidized glutathione, PLAS X33 (unitless)")                  # Materials S1 X33 = 100; Table S1 X79
    init_dha           <- fixed(100);   label("Initial dehydroascorbate, PLAS X34 (unitless)")                      # Materials S1 X34 = 100; Table S1 X81

    # ------------------------------------------------------------------
    # GMA power-law rate constants (Materials S1 Sec S2, X1'-X34')
    # Time unit is not stated in source (relative BST model).
    # ------------------------------------------------------------------
    # Tyrosine, BH2, tyramine, L-DOPA, dopaquinone, PQQ fluxes (X1'-X6')
    g_tyr_in              <- fixed(1000);         label("Exogenous tyrosine influx rate constant gamma_1_0 (not stated)")          # Materials S1 X1' = 1000; Qi 2008 p. 6-7
    g_tyr_ldopa_th        <- fixed(12.34409);     label("Rate constant: tyrosine -> L-DOPA and BH2 via TH (not stated)")          # Materials S1 X1', X2', X4'
    g_tyr_tyr_loss        <- fixed(0.0005656854); label("Rate constant: tyrosine consumption via TYR (not stated)")               # Materials S1 X1' (2 * 0.0002828427)
    g_tyr_tyr_prod        <- fixed(0.0002828427); label("Rate constant: tyrosine -> L-DOPA and dopaquinone via TYR (not stated)") # Materials S1 X4', X5'
    g_tyr_tyramine_aadc   <- fixed(0.01009356);   label("Rate constant: tyrosine -> tyramine via AADC (not stated)")              # Materials S1 X1', X3'
    g_bh2_deg             <- fixed(300.4164);     label("Rate constant: BH2 regeneration / efflux (not stated)")                  # Materials S1 X2'
    g_tyramine_dai_tyr    <- fixed(0.001825742);  label("Rate constant: tyramine -> intracellular DA via TYR (not stated)")       # Materials S1 X3', X7'
    g_dopaq_cyclodopa_red <- fixed(2.767677);     label("Rate constant: dopaquinone + cyclodopa -> L-DOPA + L-dopachrome (not stated)") # Materials S1 X4', X5', X18', X19'
    g_ldopa_dai_aadc      <- fixed(6.670782);     label("Rate constant: L-DOPA -> intracellular DA via AADC (not stated)")        # Materials S1 X4', X7'
    g_ldopa_autox         <- fixed(0.3478394);    label("Rate constant: L-DOPA autoxidation -> dopaquinone (not stated)")         # Materials S1 X4', X5'
    g_dopaq_loss          <- fixed(24.75485);     label("Rate constant: dopaquinone total non-redox efflux (not stated)")         # Materials S1 X5'
    g_dopaq_pqq           <- fixed(18.2567);      label("Rate constant: dopaquinone -> PQQ (not stated)")                         # Materials S1 X6'
    g_pqq_deg             <- fixed(9.128352);     label("Rate constant: PQQ degradation (not stated)")                            # Materials S1 X6'

    # Dopamine transport, extracellular catabolism, HVA, SAH (X7'-X14')
    g_dae_dai_dat         <- fixed(4.198429);     label("Rate constant: extracellular -> intracellular DA via DAT (not stated)")  # Materials S1 X7', X9'
    g_dai_dav_vmat2       <- fixed(2.998878);     label("Rate constant: intracellular -> vesicular DA via VMAT2 (not stated)")    # Materials S1 X7', X8'
    g_dai_dopal_mao       <- fixed(0.001785214);  label("Rate constant: DA-i -> DOPAL + H2O2 via MAO/SSAO (not stated)")          # Materials S1 X7', X24', X28'
    g_dai_autox           <- fixed(0.03710922);   label("Rate constant: DA-i autoxidation -> DA-Q (not stated)")                  # Materials S1 X7', X16'
    g_dai_daq_tyr         <- fixed(0.0009917856); label("Rate constant: DA-i -> DA-Q via TYR (not stated)")                       # Materials S1 X7', X16'
    g_dai_daq_pghs        <- fixed(0.0009917856); label("Rate constant: DA-i -> DA-Q + PGH2 via PGHS (not stated)")               # Materials S1 X7', X15', X16'
    g_dai_daq_xo          <- fixed(0.00044354);   label("Rate constant: DA-i + H2O2 -> DA-Q via XO (not stated)")                 # Materials S1 X7', X16', X28'
    g_dai_downstream      <- fixed(0.2975357);    label("Rate constant: DA-i -> downstream products and DA-3-sulfate (not stated)") # Materials S1 X7'
    g_dav_dae_rel         <- fixed(0.03894646);   label("Rate constant: vesicular -> extracellular DA release (not stated)")      # Materials S1 X8', X9'
    g_dae_mt3_comt        <- fixed(0.6772013);    label("Rate constant: DA-e -> 3-MT + SAH via COMT (not stated)")                # Materials S1 X9', X10', X14'
    g_dae_dopale_maoe     <- fixed(0.001049607);  label("Rate constant: DA-e -> DOPAL-e + H2O2-e via MAO-e/SSAO-e (not stated)")  # Materials S1 X9', X11', X29'
    g_mt3_hva_maoe        <- fixed(0.004693986);  label("Rate constant: 3-MT -> HVA + H2O2-e via ALDH-e/MAO-e (not stated)")      # Materials S1 X10', X13', X29'
    g_dopale_dopace_aldhe <- fixed(2.642754);     label("Rate constant: DOPAL-e -> DOPAC-e via ALDH-e (not stated)")              # Materials S1 X11', X12'
    g_dopace_hva_comt     <- fixed(1.642312);     label("Rate constant: DOPAC-e -> HVA + SAH via COMT (not stated)")              # Materials S1 X12', X13', X14'
    g_dopace_deg          <- fixed(4.198429);     label("Rate constant: DOPAC-e clearance / efflux (not stated)")                 # Materials S1 X12'
    g_hva_deg             <- fixed(30.85202);     label("Rate constant: HVA clearance / efflux (not stated)")                     # Materials S1 X13'
    g_sah_deg             <- fixed(168.9835);     label("Rate constant: SAH degradation (not stated)")                            # Materials S1 X14'

    # PGH2, dopamine quinone, melanin pathway (X15'-X23')
    g_pgh2_deg            <- fixed(1.173497);     label("Rate constant: PGH2 degradation (not stated)")                           # Materials S1 X15'
    g_daq_loss            <- fixed(14.10638);     label("Rate constant: DA-Q total degradation (not stated)")                     # Materials S1 X16'
    g_daq_dachrome        <- fixed(12.69575);     label("Rate constant: DA-Q -> dopamine chrome (not stated)")                    # Materials S1 X17'
    g_dachrome_dhi_mif    <- fixed(0.1269575);    label("Rate constant: dopamine chrome -> DHI via MIF (not stated)")             # Materials S1 X17', X20'
    g_dopaq_cyclodopa     <- fixed(6.188713);     label("Rate constant: dopaquinone -> cyclodopa (not stated)")                   # Materials S1 X18'
    g_dopachrome_dhi_tyr  <- fixed(0.005569842);  label("Rate constant: L-dopachrome -> DHI via TYR (not stated)")                # Materials S1 X19', X20'
    g_dopachrome_dhica_dct <- fixed(0.006188713); label("Rate constant: L-dopachrome -> DHICA via DCT (not stated)")              # Materials S1 X19', X22'
    g_dhi_iq_tyr          <- fixed(0.02352434);   label("Rate constant: DHI -> indole-5,6-quinone via TYR (not stated)")          # Materials S1 X20', X21'
    g_iq_melanin          <- fixed(23.52434);     label("Rate constant: indole-5,6-quinone -> melanin (not stated)")              # Materials S1 X21', X23'
    g_dhica_melanin       <- fixed(0.6188713);    label("Rate constant: DHICA -> melanin (not stated)")                           # Materials S1 X22', X23'
    g_melanin_deg         <- fixed(17.07183);     label("Rate constant: melanin degradation / clearance (not stated)")            # Materials S1 X23'

    # Intracellular DOPAL, DOPAC, DOPAC quinone (X24'-X26')
    g_dopal_dopac_aldh    <- fixed(15.07592);     label("Rate constant: DOPAL -> DOPAC via ALDH (not stated)")                    # Materials S1 X24', X25'
    g_dopac_autox         <- fixed(0.3578389);    label("Rate constant: DOPAC autoxidation -> DOPAC-Q (not stated)")              # Materials S1 X25', X26'
    g_dopac_dopacq_tyr    <- fixed(0.02677821);   label("Rate constant: DOPAC -> DOPAC-Q via TYR (not stated)")                   # Materials S1 X25', X26'
    g_dopac_dopacq_sod    <- fixed(0.004463035);  label("Rate constant: DOPAC -> DOPAC-Q via SOD (not stated)")                   # Materials S1 X25', X26'
    g_dopac_dopacq_peroxy <- fixed(0.3155842);    label("Rate constant: DOPAC + peroxynitrite -> DOPAC-Q (not stated)")           # Materials S1 X25', X26'
    g_dopac_dopacq_no2    <- fixed(0.6311685);    label("Rate constant: DOPAC + NO2 radical -> DOPAC-Q (not stated)")             # Materials S1 X25', X26'
    g_dopacq_deg          <- fixed(149.3617);     label("Rate constant: DOPAC-Q degradation (not stated)")                        # Materials S1 X26'

    # ROS, RNS, GSSG, DHA (X27'-X34')
    g_o2rad_ldopa_autox   <- fixed(0.6956788);    label("Rate constant: superoxide production from L-DOPA autoxidation (not stated)") # Materials S1 X27' (2 * 0.3478394)
    g_o2rad_dai_autox     <- fixed(0.07421844);   label("Rate constant: superoxide production from DA-i autoxidation (not stated)")   # Materials S1 X27' (2 * 0.03710922)
    g_o2rad_dopac_autox   <- fixed(0.7156778);    label("Rate constant: superoxide production from DOPAC autoxidation (not stated)")  # Materials S1 X27' (2 * 0.3578389)
    g_o2rad_sod           <- fixed(3.065113);     label("Rate constant: superoxide consumption via SOD (not stated)")             # Materials S1 X27'
    g_o2rad_nonenz        <- fixed(38.13551);     label("Rate constant: non-enzymatic superoxide consumption (not stated)")       # Materials S1 X27'
    g_haber_weiss         <- fixed(0.171345);     label("Rate constant: Haber-Weiss reaction O2-. + H2O2 -> HO. (not stated)")    # Materials S1 X27', X28', X30'
    g_h2o2_sod            <- fixed(1.532556);     label("Rate constant: H2O2 production from SOD dismutation (not stated)")       # Materials S1 X28' (0.5 * 3.065113)
    g_h2o2_o2rad          <- fixed(33.41228);     label("Rate constant: H2O2 production from superoxide reduction (not stated)")  # Materials S1 X28'
    g_h2o2_cat            <- fixed(1.308324);     label("Rate constant: H2O2 scavenging via CAT (not stated)")                    # Materials S1 X28'
    g_h2o2_gpx            <- fixed(1.308324);     label("Rate constant: H2O2 scavenging -> GSSG via GPx (not stated)")            # Materials S1 X28', X33'
    g_h2o2_nonenz         <- fixed(78.01336);     label("Rate constant: non-enzymatic H2O2 loss, Fenton + ascorbate (not stated)") # Materials S1 X28'
    g_h2o2e_deg           <- fixed(296.8737);     label("Rate constant: extracellular H2O2 clearance (not stated)")               # Materials S1 X29'
    g_h2o2_fenton         <- fixed(39.00668);     label("Rate constant: Fenton reaction H2O2 -> HO. (not stated)")                # Materials S1 X30'
    g_horad_deg           <- fixed(140.9384);     label("Rate constant: hydroxyl radical scavenging (not stated)")                # Materials S1 X30'
    g_o2rad_peroxy        <- fixed(4.723232);     label("Rate constant: superoxide + NO -> peroxynitrite (not stated)")           # Materials S1 X31'
    g_peroxy_no2_dopac    <- fixed(0.01686869);   label("Rate constant: peroxynitrite + DOPAC -> NO2 radical (not stated)")       # Materials S1 X31', X32'
    g_no2_in              <- fixed(23.61616);     label("Rate constant: basal nitrogen dioxide influx (not stated)")              # Materials S1 X32'
    g_no2_dopac_loss      <- fixed(0.03373737);   label("Rate constant: NO2 radical consumption by DOPAC (not stated)")           # Materials S1 X32'
    g_gssg_gr             <- fixed(0.2925501);    label("Rate constant: GSSG reduction via glutathione reductase (not stated)")   # Materials S1 X33'
    g_o2rad_dha           <- fixed(16.70614);     label("Rate constant: ascorbate oxidation to DHA by superoxide (not stated)")   # Materials S1 X34'
    g_h2o2_dha            <- fixed(39.00668);     label("Rate constant: ascorbate oxidation to DHA by H2O2 (not stated)")         # Materials S1 X34'
    g_dha_deg             <- fixed(27.85641);     label("Rate constant: dehydroascorbate regeneration / loss (not stated)")       # Materials S1 X34'
  })

  model({
    # ------------------------------------------------------------------
    # Smooth C-infinity boundary regularization for fractional (+0.5)
    # and negative (-0.3) power-law exponents so complete gene knockouts
    # (e.g. enz_th = 0, enz_comt = 0) and severe transporter reductions
    # (act_vmat2 = 0.05) remain smooth and finite as states approach 0:
    #   p_x = 0.5 * (x + sqrt(x^2 + eps_pos2))   ~= max(x, 0)
    #   r_x = x * (x^2 + eps_pos2)^((kord_sub - 1)/2)  ~= x^kord_sub
    #   i_x = (x^2 + eps_inh2)^(kord_inh / 2)    ~= x^kord_inh
    # At all physiological steady-state values (>= 2 relative units),
    # eps_pos2 = 1e-12 and eps_inh2 = 1e-10 agree with exact power laws
    # to >10 significant digits.
    # ------------------------------------------------------------------
    eps_pos2 <- 1e-12
    eps_inh2 <- 1e-10
    pow_sub  <- 0.5 * (kord_sub - 1)
    pow_inh  <- 0.5 * kord_inh

    p_tyr           <- 0.5 * (tyr + sqrt(tyr * tyr + eps_pos2))
    r_tyr           <- tyr * (tyr * tyr + eps_pos2)^pow_sub
    p_bh2           <- 0.5 * (bh2 + sqrt(bh2 * bh2 + eps_pos2))
    r_bh2           <- bh2 * (bh2 * bh2 + eps_pos2)^pow_sub
    p_tyramine      <- 0.5 * (tyramine + sqrt(tyramine * tyramine + eps_pos2))
    r_tyramine      <- tyramine * (tyramine * tyramine + eps_pos2)^pow_sub
    p_ldopa         <- 0.5 * (ldopa + sqrt(ldopa * ldopa + eps_pos2))
    r_ldopa         <- ldopa * (ldopa * ldopa + eps_pos2)^pow_sub
    p_dopa_q        <- 0.5 * (dopa_q + sqrt(dopa_q * dopa_q + eps_pos2))
    r_dopa_q        <- dopa_q * (dopa_q * dopa_q + eps_pos2)^pow_sub
    p_pqq           <- 0.5 * (pqq + sqrt(pqq * pqq + eps_pos2))
    r_pqq           <- pqq * (pqq * pqq + eps_pos2)^pow_sub
    p_da_i          <- 0.5 * (da_i + sqrt(da_i * da_i + eps_pos2))
    r_da_i          <- da_i * (da_i * da_i + eps_pos2)^pow_sub
    p_da_v          <- 0.5 * (da_v + sqrt(da_v * da_v + eps_pos2))
    r_da_v          <- da_v * (da_v * da_v + eps_pos2)^pow_sub
    p_da_e          <- 0.5 * (da_e + sqrt(da_e * da_e + eps_pos2))
    r_da_e          <- da_e * (da_e * da_e + eps_pos2)^pow_sub
    p_mt3           <- 0.5 * (mt3 + sqrt(mt3 * mt3 + eps_pos2))
    r_mt3           <- mt3 * (mt3 * mt3 + eps_pos2)^pow_sub
    p_dopal_e       <- 0.5 * (dopal_e + sqrt(dopal_e * dopal_e + eps_pos2))
    r_dopal_e       <- dopal_e * (dopal_e * dopal_e + eps_pos2)^pow_sub
    p_dopac_e       <- 0.5 * (dopac_e + sqrt(dopac_e * dopac_e + eps_pos2))
    r_dopac_e       <- dopac_e * (dopac_e * dopac_e + eps_pos2)^pow_sub
    p_hva           <- 0.5 * (hva + sqrt(hva * hva + eps_pos2))
    r_hva           <- hva * (hva * hva + eps_pos2)^pow_sub
    p_sah           <- 0.5 * (sah + sqrt(sah * sah + eps_pos2))
    r_sah           <- sah * (sah * sah + eps_pos2)^pow_sub
    p_pgh2          <- 0.5 * (pgh2 + sqrt(pgh2 * pgh2 + eps_pos2))
    r_pgh2          <- pgh2 * (pgh2 * pgh2 + eps_pos2)^pow_sub
    p_da_q          <- 0.5 * (da_q + sqrt(da_q * da_q + eps_pos2))
    r_da_q          <- da_q * (da_q * da_q + eps_pos2)^pow_sub
    p_da_chrome     <- 0.5 * (da_chrome + sqrt(da_chrome * da_chrome + eps_pos2))
    r_da_chrome     <- da_chrome * (da_chrome * da_chrome + eps_pos2)^pow_sub
    p_cyclodopa     <- 0.5 * (cyclodopa + sqrt(cyclodopa * cyclodopa + eps_pos2))
    r_cyclodopa     <- cyclodopa * (cyclodopa * cyclodopa + eps_pos2)^pow_sub
    p_dopachrome    <- 0.5 * (dopachrome + sqrt(dopachrome * dopachrome + eps_pos2))
    r_dopachrome    <- dopachrome * (dopachrome * dopachrome + eps_pos2)^pow_sub
    p_dhi           <- 0.5 * (dhi + sqrt(dhi * dhi + eps_pos2))
    r_dhi           <- dhi * (dhi * dhi + eps_pos2)^pow_sub
    p_iq            <- 0.5 * (iq + sqrt(iq * iq + eps_pos2))
    r_iq            <- iq * (iq * iq + eps_pos2)^pow_sub
    p_dhica         <- 0.5 * (dhica + sqrt(dhica * dhica + eps_pos2))
    r_dhica         <- dhica * (dhica * dhica + eps_pos2)^pow_sub
    p_melanin       <- 0.5 * (melanin + sqrt(melanin * melanin + eps_pos2))
    r_melanin       <- melanin * (melanin * melanin + eps_pos2)^pow_sub
    p_dopal         <- 0.5 * (dopal + sqrt(dopal * dopal + eps_pos2))
    r_dopal         <- dopal * (dopal * dopal + eps_pos2)^pow_sub
    p_dopac         <- 0.5 * (dopac + sqrt(dopac * dopac + eps_pos2))
    r_dopac         <- dopac * (dopac * dopac + eps_pos2)^pow_sub
    p_dopac_q       <- 0.5 * (dopac_q + sqrt(dopac_q * dopac_q + eps_pos2))
    r_dopac_q       <- dopac_q * (dopac_q * dopac_q + eps_pos2)^pow_sub
    p_o2_rad        <- 0.5 * (o2_rad + sqrt(o2_rad * o2_rad + eps_pos2))
    r_o2_rad        <- o2_rad * (o2_rad * o2_rad + eps_pos2)^pow_sub
    p_h2o2          <- 0.5 * (h2o2 + sqrt(h2o2 * h2o2 + eps_pos2))
    r_h2o2          <- h2o2 * (h2o2 * h2o2 + eps_pos2)^pow_sub
    p_h2o2_e        <- 0.5 * (h2o2_e + sqrt(h2o2_e * h2o2_e + eps_pos2))
    r_h2o2_e        <- h2o2_e * (h2o2_e * h2o2_e + eps_pos2)^pow_sub
    p_ho_rad        <- 0.5 * (ho_rad + sqrt(ho_rad * ho_rad + eps_pos2))
    r_ho_rad        <- ho_rad * (ho_rad * ho_rad + eps_pos2)^pow_sub
    p_peroxynitrite <- 0.5 * (peroxynitrite + sqrt(peroxynitrite * peroxynitrite + eps_pos2))
    r_peroxynitrite <- peroxynitrite * (peroxynitrite * peroxynitrite + eps_pos2)^pow_sub
    p_no2_rad       <- 0.5 * (no2_rad + sqrt(no2_rad * no2_rad + eps_pos2))
    r_no2_rad       <- no2_rad * (no2_rad * no2_rad + eps_pos2)^pow_sub
    p_gssg          <- 0.5 * (gssg + sqrt(gssg * gssg + eps_pos2))
    r_gssg          <- gssg * (gssg * gssg + eps_pos2)^pow_sub
    p_dha           <- 0.5 * (dha + sqrt(dha * dha + eps_pos2))
    r_dha           <- dha * (dha * dha + eps_pos2)^pow_sub

    i_ldopa   <- (ldopa * ldopa + eps_inh2)^pow_inh
    i_dopa_q  <- (dopa_q * dopa_q + eps_inh2)^pow_inh
    i_da_i    <- (da_i * da_i + eps_inh2)^pow_inh
    i_da_e    <- (da_e * da_e + eps_inh2)^pow_inh
    i_dopac_e <- (dopac_e * dopac_e + eps_inh2)^pow_inh
    i_sah     <- (sah * sah + eps_inh2)^pow_inh
    i_da_q    <- (da_q * da_q + eps_inh2)^pow_inh
    i_dopac   <- (dopac * dopac + eps_inh2)^pow_inh

    # ------------------------------------------------------------------
    # Shared GMA reaction fluxes (Materials S1 Sec S2, X1'-X34')
    # ------------------------------------------------------------------
    v_tyr_ldopa_th        <- g_tyr_ldopa_th * r_tyr * i_ldopa * i_dopa_q * i_da_i * i_da_q * enz_th
    v_tyr_tyr_loss        <- g_tyr_tyr_loss * r_tyr * r_ldopa * enz_tyr
    v_tyr_tyr_prod        <- g_tyr_tyr_prod * r_tyr * r_ldopa * enz_tyr
    v_tyr_tyramine_aadc   <- g_tyr_tyramine_aadc * r_tyr * i_da_i * enz_aadc
    v_tyramine_dai_tyr    <- g_tyramine_dai_tyr * r_tyramine * r_ldopa * enz_tyr
    v_dopaq_cyclodopa_red <- g_dopaq_cyclodopa_red * r_dopa_q * r_cyclodopa
    v_ldopa_dai_aadc      <- g_ldopa_dai_aadc * r_ldopa * i_da_i * enz_aadc
    v_ldopa_autox         <- g_ldopa_autox * p_ldopa * r_ho_rad

    v_dae_dai_dat         <- g_dae_dai_dat * act_dat * p_da_e
    v_dai_dav_vmat2       <- g_dai_dav_vmat2 * act_vmat2 * p_da_i
    v_dav_dae_rel         <- g_dav_dae_rel * p_da_v
    v_dai_dopal_mao       <- g_dai_dopal_mao * r_da_i * enz_mao * enz_ssao
    v_dai_autox           <- g_dai_autox * p_da_i * r_ho_rad
    v_dai_daq_tyr         <- g_dai_daq_tyr * r_da_i * enz_tyr
    v_dai_daq_pghs        <- g_dai_daq_pghs * r_da_i * enz_pghs
    v_dai_daq_xo          <- g_dai_daq_xo * r_da_i * r_h2o2 * enz_xo

    v_dae_mt3_comt        <- g_dae_mt3_comt * r_da_e * i_dopac_e * i_sah * enz_comt
    v_dae_dopale_maoe     <- g_dae_dopale_maoe * r_da_e * enz_mao_e * enz_ssao_e
    v_mt3_hva_maoe        <- g_mt3_hva_maoe * r_mt3 * enz_aldh_e * enz_mao_e
    v_dopale_dopace_aldhe <- g_dopale_dopace_aldhe * r_dopal_e * i_dopac_e * enz_aldh_e
    v_dopace_hva_comt     <- g_dopace_hva_comt * i_da_e * r_dopac_e * i_sah * enz_comt

    v_dachrome_dhi_mif    <- g_dachrome_dhi_mif * r_da_chrome * enz_mif
    v_dopachrome_dhi_tyr  <- g_dopachrome_dhi_tyr * r_ldopa * r_dopachrome * enz_tyr
    v_dopachrome_dhica_dct <- g_dopachrome_dhica_dct * r_dopachrome * enz_dct
    v_dhi_iq_tyr          <- g_dhi_iq_tyr * r_ldopa * r_dhi * enz_tyr
    v_iq_melanin          <- g_iq_melanin * r_iq
    v_dhica_melanin       <- g_dhica_melanin * r_dhica

    v_dopal_dopac_aldh    <- g_dopal_dopac_aldh * r_dopal * i_dopac * enz_aldh
    v_dopac_autox         <- g_dopac_autox * p_dopac * r_ho_rad
    v_dopac_dopacq_tyr    <- g_dopac_dopacq_tyr * r_dopac * enz_tyr
    v_dopac_dopacq_sod    <- g_dopac_dopacq_sod * r_dopac * enz_sod
    v_dopac_dopacq_peroxy <- g_dopac_dopacq_peroxy * r_dopac * r_peroxynitrite
    v_dopac_dopacq_no2    <- g_dopac_dopacq_no2 * r_dopac * r_no2_rad

    v_haber_weiss         <- g_haber_weiss * p_o2_rad * p_h2o2
    v_h2o2_gpx            <- g_h2o2_gpx * r_h2o2 * enz_gpx
    v_peroxy_no2_dopac    <- g_peroxy_no2_dopac * p_dopac * p_peroxynitrite

    # ------------------------------------------------------------------
    # 34 ODEs (Materials S1 Sec S2, X1'-X34')
    # ------------------------------------------------------------------
    # X1' : Tyrosine
    d/dt(tyr) <- g_tyr_in - v_tyr_ldopa_th - v_tyr_tyr_loss - v_tyr_tyramine_aadc
    # X2' : Dihydrobiopterin
    d/dt(bh2) <- v_tyr_ldopa_th - g_bh2_deg * r_bh2
    # X3' : Tyramine
    d/dt(tyramine) <- v_tyr_tyramine_aadc - v_tyramine_dai_tyr
    # X4' : L-DOPA
    d/dt(ldopa) <- v_tyr_ldopa_th + v_tyr_tyr_prod + v_dopaq_cyclodopa_red - v_ldopa_dai_aadc - v_ldopa_autox
    # X5' : Dopaquinone
    d/dt(dopa_q) <- v_ldopa_autox + v_tyr_tyr_prod - g_dopaq_loss * r_dopa_q - v_dopaq_cyclodopa_red
    # X6' : Pyrrolo-quinoline quinone
    d/dt(pqq) <- g_dopaq_pqq * r_dopa_q - g_pqq_deg * r_pqq
    # X7' : Intracellular dopamine
    d/dt(da_i) <- v_ldopa_dai_aadc + v_tyramine_dai_tyr + v_dae_dai_dat -
      v_dai_dav_vmat2 - v_dai_dopal_mao - v_dai_autox -
      v_dai_daq_tyr - v_dai_daq_pghs - v_dai_daq_xo - g_dai_downstream * r_da_i
    # X8' : Vesicular dopamine
    d/dt(da_v) <- v_dai_dav_vmat2 - v_dav_dae_rel
    # X9' : Extracellular dopamine
    d/dt(da_e) <- v_dav_dae_rel - v_dae_mt3_comt - v_dae_dopale_maoe - v_dae_dai_dat
    # X10': 3-Methoxytyramine
    d/dt(mt3) <- v_dae_mt3_comt - v_mt3_hva_maoe
    # X11': Extracellular DOPAL
    d/dt(dopal_e) <- v_dae_dopale_maoe - v_dopale_dopace_aldhe
    # X12': Extracellular DOPAC
    d/dt(dopac_e) <- v_dopale_dopace_aldhe - v_dopace_hva_comt - g_dopace_deg * r_dopac_e
    # X13': Homovanillate (HVA)
    d/dt(hva) <- v_mt3_hva_maoe + v_dopace_hva_comt - g_hva_deg * r_hva
    # X14': S-Adenosyl-L-homocysteine
    d/dt(sah) <- v_dae_mt3_comt + v_dopace_hva_comt - g_sah_deg * r_sah
    # X15': Prostaglandin H2
    d/dt(pgh2) <- v_dai_daq_pghs - g_pgh2_deg * r_pgh2
    # X16': Dopamine quinone
    d/dt(da_q) <- v_dai_autox + v_dai_daq_tyr + v_dai_daq_pghs + v_dai_daq_xo - g_daq_loss * r_da_q
    # X17': Dopamine chrome
    d/dt(da_chrome) <- g_daq_dachrome * r_da_q - v_dachrome_dhi_mif
    # X18': 2-Carboxy-2,3-dihydro-5,6-dihydroxyindole (cyclodopa)
    d/dt(cyclodopa) <- g_dopaq_cyclodopa * r_dopa_q - v_dopaq_cyclodopa_red
    # X19': L-Dopachrome
    d/dt(dopachrome) <- v_dopaq_cyclodopa_red - v_dopachrome_dhi_tyr - v_dopachrome_dhica_dct
    # X20': 5,6-Dihydroxyindole
    d/dt(dhi) <- v_dopachrome_dhi_tyr + v_dachrome_dhi_mif - v_dhi_iq_tyr
    # X21': Indole-5,6-quinone
    d/dt(iq) <- v_dhi_iq_tyr - v_iq_melanin
    # X22': 5,6-Dihydroxyindole-2-carboxylate (DHICA)
    d/dt(dhica) <- v_dopachrome_dhica_dct - v_dhica_melanin
    # X23': Melanin
    d/dt(melanin) <- v_iq_melanin + v_dhica_melanin - g_melanin_deg * r_melanin
    # X24': Intracellular DOPAL
    d/dt(dopal) <- v_dai_dopal_mao - v_dopal_dopac_aldh
    # X25': Intracellular DOPAC
    d/dt(dopac) <- v_dopal_dopac_aldh - v_dopac_autox - v_dopac_dopacq_tyr -
      v_dopac_dopacq_sod - v_dopac_dopacq_peroxy - v_dopac_dopacq_no2
    # X26': DOPAC quinone
    d/dt(dopac_q) <- v_dopac_autox + v_dopac_dopacq_tyr + v_dopac_dopacq_sod +
      v_dopac_dopacq_peroxy + v_dopac_dopacq_no2 - g_dopacq_deg * r_dopac_q
    # X27': Superoxide radical (O2-.)
    d/dt(o2_rad) <- g_o2rad_ldopa_autox * p_ldopa * r_ho_rad +
      g_o2rad_dai_autox * p_da_i * r_ho_rad +
      g_o2rad_dopac_autox * p_dopac * r_ho_rad -
      g_o2rad_sod * r_o2_rad * enz_sod -
      g_o2rad_nonenz * p_o2_rad - v_haber_weiss
    # X28': Intracellular H2O2
    d/dt(h2o2) <- v_dai_dopal_mao + g_h2o2_sod * r_o2_rad * enz_sod +
      g_h2o2_o2rad * p_o2_rad - g_h2o2_cat * r_h2o2 * enz_cat -
      v_h2o2_gpx - g_h2o2_nonenz * p_h2o2 - v_haber_weiss - v_dai_daq_xo
    # X29': Extracellular H2O2
    d/dt(h2o2_e) <- v_mt3_hva_maoe + v_dae_dopale_maoe - g_h2o2e_deg * r_h2o2_e
    # X30': Hydroxyl radical (HO.)
    d/dt(ho_rad) <- g_h2o2_fenton * p_h2o2 + v_haber_weiss - g_horad_deg * r_ho_rad
    # X31': Peroxynitrite (HO.---NO2.)
    d/dt(peroxynitrite) <- g_o2rad_peroxy * p_o2_rad - v_peroxy_no2_dopac
    # X32': Nitrogen dioxide radical (.NO2)
    d/dt(no2_rad) <- g_no2_in + v_peroxy_no2_dopac - g_no2_dopac_loss * p_dopac * p_no2_rad
    # X33': Oxidized glutathione (GSSG)
    d/dt(gssg) <- v_h2o2_gpx - g_gssg_gr * r_gssg * enz_gr
    # X34': Dehydroascorbate (DHA)
    d/dt(dha) <- g_o2rad_dha * p_o2_rad + g_h2o2_dha * p_h2o2 - g_dha_deg * r_dha

    # ------------------------------------------------------------------
    # Initial conditions (steady-state baseline, Materials S1 & Table S1)
    # ------------------------------------------------------------------
    tyr(0)           <- init_tyr
    bh2(0)           <- init_bh2
    tyramine(0)      <- init_tyramine
    ldopa(0)         <- init_ldopa
    dopa_q(0)        <- init_dopa_q
    pqq(0)           <- init_pqq
    da_i(0)          <- init_da_i
    da_v(0)          <- init_da_v
    da_e(0)          <- init_da_e
    mt3(0)           <- init_mt3
    dopal_e(0)       <- init_dopal_e
    dopac_e(0)       <- init_dopac_e
    hva(0)           <- init_hva
    sah(0)           <- init_sah
    pgh2(0)          <- init_pgh2
    da_q(0)          <- init_da_q
    da_chrome(0)     <- init_da_chrome
    cyclodopa(0)     <- init_cyclodopa
    dopachrome(0)    <- init_dopachrome
    dhi(0)           <- init_dhi
    iq(0)            <- init_iq
    dhica(0)         <- init_dhica
    melanin(0)       <- init_melanin
    dopal(0)         <- init_dopal
    dopac(0)         <- init_dopac
    dopac_q(0)       <- init_dopac_q
    o2_rad(0)        <- init_o2_rad
    h2o2(0)          <- init_h2o2
    h2o2_e(0)        <- init_h2o2_e
    ho_rad(0)        <- init_ho_rad
    peroxynitrite(0) <- init_peroxynitrite
    no2_rad(0)       <- init_no2_rad
    gssg(0)          <- init_gssg
    dha(0)           <- init_dha

    # Composite observables matching Tables 1 and 2 of Qi et al. (2008)
    da_total    <- da_i + da_v + da_e
    dopac_total <- dopac + dopac_e
  })
}
