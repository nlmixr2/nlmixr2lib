Schirm_2020_erythropoiesis_iron <- function() {
  description <- paste(
    "QSP (quantitative systems pharmacology) model of human erythropoiesis",
    "and iron metabolism. Couples a cell-kinetic bone-marrow erythropoiesis",
    "lineage (stem cells, BFU-E, CFU-E, proliferating and maturing",
    "erythroblasts, reticulocytes and age-structured erythrocytes) with an",
    "erythropoietin (EPO) PK-PD and absorption model and a newly developed",
    "iron-metabolism model (hepcidin, ferroportin, non-transferrin-bound iron,",
    "iron-loaded and free transferrin, storage iron, enterocyte iron and",
    "haemoglobin-recycling iron). Supports EPO application (IV/SC), oral and",
    "intravenous iron, dietary iron, chemotherapy (CHOP) myelosuppression,",
    "bleeding, inflammation and haemochromatosis. Deterministic",
    "population-average model: all parameters are fixed; there is no between-",
    "subject variability or residual error. Time is in hours.",
    sep = " "
  )
  reference <- paste(
    "Schirm S, Scholz M. A biomathematical model of human erythropoiesis and",
    "iron metabolism. Sci Rep. 2020;10(1):8602. doi:10.1038/s41598-020-65313-5.",
    sep = " "
  )
  vignette <- "Schirm_2020_erythropoiesis_iron"
  paper_specific_parameters <- c(
    "EPO_Vc",
    "EPO_serum",
    "kepo12",
    "kepo21",
    "w_RET",
    "w_MEB",
    "w_PEB",
    "sf_epor_density_cfu_e",
    "sf_epor_density_bfu_e",
    "P_endo_max",
    "b_EPO",
    "p50_oxygen_hemoglobin",
    "PA_nor_O2",
    "diff_so2_arteriovenous",
    "HB_nor",
    "kFDelay",
    "k_sc_lymph_EPO",
    "kLDelay",
    "S_a_min",
    "S_a_nor",
    "S_a_int",
    "S_a_max",
    "f_commit_erythroid",
    "BE_a_min",
    "BE_a_nor",
    "BE_a_int",
    "BE_a_max",
    "sf_proliferation_feedback_erythroid",
    "sf_proliferation_feedback_stem_cell",
    "sf_self_renewal_feedback_erythroid",
    "BE_A_min",
    "BE_A_nor",
    "BE_A_max",
    "BE_A_b",
    "BE_T_min",
    "BE_T_nor",
    "BE_T_max",
    "BE_T_b",
    "CE_A_min",
    "CE_A_nor",
    "CE_A_max",
    "CE_A_b",
    "CE_T_min",
    "CE_T_nor",
    "CE_T_max",
    "CE_T_b",
    "PEB_A_min",
    "PEB_A_nor",
    "PEB_A_max",
    "PEB_A_b",
    "PEB_T_min",
    "PEB_T_nor",
    "PEB_T_max",
    "PEB_T_b",
    "MEB_T_min",
    "MEB_T_nor",
    "MEB_T_max",
    "MEB_T_b",
    "f_reticulocyte",
    "ERY_T_rnd",
    "ERY_T_age",
    "ERY_s_nor",
    "RETnor",
    "RETprnor",
    "ERYnor",
    "RBC_nor",
    "HK_nor",
    "Blood_P_nor",
    "FERR_P_nor",
    "TRF_nor",
    "TSAT_0",
    "f_iron_recycling_loss",
    "k_TRFu_TRFl",
    "k_PEB",
    "TRFZ_max",
    "TRFZ_min",
    "TRFZ_nor",
    "TRFZ_b",
    "k_TRFFP",
    "k_TRFHB",
    "k_TRFFS",
    "k_TRFHEP",
    "k_TRFu",
    "d_TRFl",
    "ZFerro_max",
    "ZFerro_min",
    "ZFerro_nor",
    "ZFerro_b",
    "k_HEPFS",
    "k_HEPFP",
    "k_HEPHB",
    "HEP_max",
    "HEP_min",
    "HEP_nor",
    "HEP_b",
    "kiron_storage",
    "Fe_intest_max",
    "Delay_intest",
    "d_entero",
    "FeDiet_nor",
    "k_cyclodox_delay",
    "k_cyclodox_S",
    "k_cyclodox_BE",
    "k_cyclodox_CE",
    "k_cyclodox_PEB",
    "k_cyclodox_MEB",
    "k_cyclodox_RET",
    "HEP_inflam",
    "DIET_FRAC",
    "cycle_duration_stem_cell",
    "pow_iron_uptake_erythroblast"
  )

  units <- list(
    time = "h",
    dosing = "EPO in IU/kg into the EPO input compartment; oral iron in mg into the intestinal delay compartment; IV iron as a (relative) influx into non-transferrin-bound iron; CHOP as a (relative) toxic insult into the chemotherapy delay chain",
    concentration = "relative (most states are normalised to 1 at steady state); EPO serum in IU/L; haemoglobin in g/dL; ferritin in ug/L"
  )

  # Dose-input compartments: EPO into EPOsc, oral iron into CFe, IV iron into
  # NTBI, chemotherapy (CHOP) toxic insult into ksiCD1.
  dosing <- c("EPOsc", "CFe", "NTBI", "ksiCD1")

  # Issue #482: what each ODE state holds. analyte/specimen proposed by a
  # local model from the model description; units from the units block.
  # verified = FALSE means NOT checked against the source paper.
  compartmentData <- list(
    # ----- EPO PK / PD -----
    EPOsc = list(analyte = "erythropoietin", units = NA_character_, specimen = "administration site", verified = FALSE),
    EPOF1 = list(analyte = "erythropoietin", units = NA_character_, specimen = "administration site", verified = FALSE),
    EPOF2 = list(analyte = "erythropoietin", units = NA_character_, specimen = "administration site", verified = FALSE),
    EPOF3 = list(analyte = "erythropoietin", units = NA_character_, specimen = "administration site", verified = FALSE),
    EPOF4 = list(analyte = "erythropoietin", units = NA_character_, specimen = "administration site", verified = FALSE),
    EPOL1 = list(analyte = "erythropoietin", units = NA_character_, specimen = "lymph", verified = FALSE),
    EPOL2 = list(analyte = "erythropoietin", units = NA_character_, specimen = "lymph", verified = FALSE),
    EPOL3 = list(analyte = "erythropoietin", units = NA_character_, specimen = "lymph", verified = FALSE),
    EPOL4 = list(analyte = "erythropoietin", units = NA_character_, specimen = "lymph", verified = FALSE),
    EPOLy = list(analyte = "erythropoietin", units = NA_character_, specimen = "lymph", verified = FALSE),
    EPOcent = list(analyte = "erythropoietin", units = "IU/L", specimen = "serum", verified = FALSE),
    EPOperi = list(analyte = "erythropoietin", units = NA_character_, specimen = "tissue", verified = FALSE),
    EPOrb = list(
      analyte = "receptor-bound erythropoietin",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    Rerythro = list(analyte = "free EPO receptor", units = NA_character_, specimen = "tissue", verified = FALSE),
    # ----- erythropoietic cell lineage -----
    Cs = list(analyte = "haematopoietic stem cells", units = NA_character_, specimen = "tissue", verified = FALSE),
    CBE = list(
      analyte = "burst-forming unit erythroid",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CCE = list(
      analyte = "colony-forming unit erythroid",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CPEB = list(
      analyte = "proliferating erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CMEB1 = list(
      analyte = "maturing erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CMEB2 = list(
      analyte = "maturing erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CMEB3 = list(
      analyte = "maturing erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CMEB4 = list(
      analyte = "maturing erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CMEB5 = list(
      analyte = "maturing erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CMEB6 = list(
      analyte = "maturing erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CMEB7 = list(
      analyte = "maturing erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CMEB8 = list(
      analyte = "maturing erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CMEB9 = list(
      analyte = "maturing erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CMEB10 = list(
      analyte = "maturing erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CMEB11 = list(
      analyte = "maturing erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CMEB12 = list(
      analyte = "maturing erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CMEB13 = list(
      analyte = "maturing erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CMEB14 = list(
      analyte = "maturing erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CMEB15 = list(
      analyte = "maturing erythrocytic blasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CRET = list(analyte = "reticulocytes", units = NA_character_, specimen = "blood cell", verified = FALSE),
    CERYrnd = list(
      analyte = "erythrocytes (random removal)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CERYage1 = list(
      analyte = "erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CERYage2 = list(
      analyte = "erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CERYage3 = list(
      analyte = "erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CERYage4 = list(
      analyte = "erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CERYage5 = list(
      analyte = "erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CERYage6 = list(
      analyte = "erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CERYage7 = list(
      analyte = "erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CERYage8 = list(
      analyte = "erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CERYage9 = list(
      analyte = "erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CERYage10 = list(
      analyte = "erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    # ----- iron carried through the erythropoietic lineage -----
    CFeMEB1 = list(
      analyte = "iron in maturing erythroblasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CFeMEB2 = list(
      analyte = "iron in maturing erythroblasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CFeMEB3 = list(
      analyte = "iron in maturing erythroblasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CFeMEB4 = list(
      analyte = "iron in maturing erythroblasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CFeMEB5 = list(
      analyte = "iron in maturing erythroblasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CFeMEB6 = list(
      analyte = "iron in maturing erythroblasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CFeMEB7 = list(
      analyte = "iron in maturing erythroblasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CFeMEB8 = list(
      analyte = "iron in maturing erythroblasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CFeMEB9 = list(
      analyte = "iron in maturing erythroblasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CFeMEB10 = list(
      analyte = "iron in maturing erythroblasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CFeMEB11 = list(
      analyte = "iron in maturing erythroblasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CFeMEB12 = list(
      analyte = "iron in maturing erythroblasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CFeMEB13 = list(
      analyte = "iron in maturing erythroblasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CFeMEB14 = list(
      analyte = "iron in maturing erythroblasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CFeMEB15 = list(
      analyte = "iron in maturing erythroblasts",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    CFeRET = list(analyte = "iron in reticulocytes", units = NA_character_, specimen = "blood cell", verified = FALSE),
    CFeERYrnd = list(
      analyte = "iron in erythrocytes (random removal)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CFeERYage1 = list(
      analyte = "iron in erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CFeERYage2 = list(
      analyte = "iron in erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CFeERYage3 = list(
      analyte = "iron in erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CFeERYage4 = list(
      analyte = "iron in erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CFeERYage5 = list(
      analyte = "iron in erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CFeERYage6 = list(
      analyte = "iron in erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CFeERYage7 = list(
      analyte = "iron in erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CFeERYage8 = list(
      analyte = "iron in erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CFeERYage9 = list(
      analyte = "iron in erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    CFeERYage10 = list(
      analyte = "iron in erythrocytes (age bin)",
      units = NA_character_,
      specimen = "blood cell",
      verified = FALSE
    ),
    # ----- iron metabolism -----
    HEP = list(analyte = "hepcidin", units = NA_character_, specimen = "plasma", verified = FALSE),
    NTBI = list(analyte = "non-transferrin-bound iron", units = NA_character_, specimen = "plasma", verified = FALSE),
    FS = list(analyte = "storage iron (ferritin)", units = NA_character_, specimen = "tissue", verified = FALSE),
    TRFl = list(analyte = "iron-loaded transferrin", units = NA_character_, specimen = "plasma", verified = FALSE),
    TRFu = list(analyte = "free transferrin", units = NA_character_, specimen = "plasma", verified = FALSE),
    Fentero = list(analyte = "iron in enterocytes", units = NA_character_, specimen = "tissue", verified = FALSE),
    CFe = list(
      analyte = "orally administered iron (intestinal delay)",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    FHB = list(
      analyte = "iron in the haemoglobin-recycling system",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    ),
    # ----- chemotherapy (CHOP) toxic-insult delay chain -----
    ksiCD1 = list(
      analyte = "chemotherapy toxic insult (delay)",
      units = NA_character_,
      specimen = "not applicable",
      verified = FALSE
    ),
    ksiCD2 = list(
      analyte = "chemotherapy toxic insult (delay)",
      units = NA_character_,
      specimen = "not applicable",
      verified = FALSE
    ),
    ksiCD3 = list(
      analyte = "chemotherapy toxic insult (delay)",
      units = NA_character_,
      specimen = "not applicable",
      verified = FALSE
    ),
    ksiCD4 = list(
      analyte = "chemotherapy toxic insult (delay)",
      units = NA_character_,
      specimen = "not applicable",
      verified = FALSE
    )
  )

  # Every state is a paper-specific mechanistic compartment (not a canonical
  # nlmixr2lib compartment name); whitelist them all so checkModelConventions()
  # does not flag them.
  paper_specific_compartments <- names(compartmentData)

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 4,
    disease_state = "Healthy adult volunteers (EPO and iron pharmacology; blood donation) and aggressive non-Hodgkin's lymphoma patients (CHOP-14 chemotherapy)",
    dose_range = "EPO 200-1200 IU/kg per administration; oral iron 150-300 mg twice daily; IV iron 100 mg; CHOP-14 six cycles at 14-day intervals",
    regions = "Model parameterised against literature data: Souillard et al. (EPO PK in male athletes), Rutherford et al. (preoperative EPO + oral iron), Kiss et al. (regeneration after 500 mL blood donation +/- iron) and the German High-Grade Non-Hodgkin's Lymphoma Study Group (CHOP-14)",
    notes = "Deterministic population-average quantitative-systems-pharmacology model. The majority of parameters are fixed by steady-state conditions; 24 free parameters were estimated by fitting model predictions to the four clinical data sets. The erythropoiesis, EPO PK-PD/absorption and chemotherapy sub-models are inherited unchanged from Schirm & Scholz 2013/2018 (references 1,2 of the paper); the iron-metabolism sub-model is the novel contribution of this paper. Parameter values from supplementary file 1 (ERYFe_supp1.pdf) Tables S2-S8 and the published C++/R simulation code (supplementary file 5)."
  )

  ini({
    # ===================================================================
    # EPO pharmacokinetics (Supp. Table S3)
    # ===================================================================
    EPO_Vc <- fixed(0.032); label("Table S3 'EPOVc' (L/kg); EPO central volume (L/kg)")
    EPO_serum <- fixed(15); label("Table S3 'EPOserum'; steady-state serum EPO (IU/L) = CEPOcent(0) (IU/L)")
    kel <- fixed(0.16); label("Table S3 'kel' (1/h); EPO elimination (fitted) (1/h)")
    kepo12 <- fixed(0.0697); label("Table S3 'kpt' (1/h); central->peripheral (fitted) (1/h)")
    kepo21 <- fixed(0.107); label("Table S3 'ktp' (1/h); peripheral->central (fitted) (1/h)")
    kon <- fixed(0.0144); label("Table S3 'kon'; EPO-receptor association (fitted) (unitless)")
    koff <- fixed(32); label("Table S3 'koff' (1/h); EPO-receptor dissociation (fitted) (1/h)")
    rbase <- fixed(64.3); label("Table S3 'R0'; steady-state free EPO receptor (unitless)")
    kint <- fixed(2); label("Table S3 'kint' (1/h); receptor internalisation (1/h)")
    kdeg <- fixed(0.0743); label("Table S3 'kdeg' (1/h); receptor degradation (fitted) (1/h)")

    # EPO receptor-pool weighting across cell stages (Table S3)
    w_RET <- fixed(0.05); label("Table S3 'wRET' (unitless)")
    w_MEB <- fixed(0.0917); label("Table S3 'wMEB' (fitted) (unitless)")
    w_PEB <- fixed(0.236); label("Table S3 'wPEB' (fitted) (unitless)")
    sf_epor_density_cfu_e <- fixed(4.33); label("Table S3 'wCE' (fitted) (unitless)")
    sf_epor_density_bfu_e <- fixed(0.0614); label("Table S3 'wBE' (fitted) (unitless)")

    # Endogenous EPO production (Supp. Table S2 / S3)
    P_endo_max <- fixed(200); label("Table S2/S3 'P endo max'; maximum EPO production (set) (unitless)")
    b_EPO <- fixed(5.298317); label("Table S2 'bEPO' = ln(200); EPO production sensitivity (set) (unitless)")
    p50_oxygen_hemoglobin <- fixed(26.5); label("Table S2/S3 'P50' (mmHg); pO2 at 50% saturation (mmHg)")
    PA_nor_O2 <- fixed(97); label("Table S2/S3 'P A O2' (mmHg); arterial pO2 (mmHg)")
    diff_so2_arteriovenous <- fixed(20); label("Table S2/S3 'DSO2' (%); arteriovenous desaturation (%)")
    hill_oxygen_hemoglobin <- fixed(2.65); label("Table S2/S3 'gamma'; oxygen Hill coefficient (unitless)")
    HB_nor <- fixed(13.5); label("Table S3 'HBnor' (g/dL); steady-state haemoglobin (g/dL)")

    # ===================================================================
    # EPO subcutaneous / lymphatic absorption (Supp. Table S4)
    # ===================================================================
    ka_direct_EPO <- fixed(0.206); label("Table S4 'kF a' (1/h); EPO sc fast-route efflux (fitted) (1/h)")
    kel_sc_EPO <- fixed(1.19); label("Table S4 'kF e' (1/h); EPO sc fast-route loss (fitted) (1/h)")
    kFDelay <- fixed(1.13); label("Table S4 'kFDelay' (1/h); fast-route transit (fitted) (1/h)")
    k_sc_lymph_EPO <- fixed(10.5); label("Table S4 'kFL' (1/h); EPO sc lymphatic-route efflux (fitted) (1/h)")
    kLDelay <- fixed(0.149); label("Table S4 'kLDelay' (1/h); lymphatic-route transit (fitted) (1/h)")
    ka_lymph_EPO <- fixed(0.288); label("Table S4 'kL a' (1/h); lymph->central absorption (fitted) (1/h)")
    kel_lymph_EPO <- fixed(0.499); label("Table S4 'kL e' (1/h); lymphatic-route loss (fitted) (1/h)")

    # ===================================================================
    # Cell-kinetic parameters (Supp. Table S5)
    # ===================================================================
    cycle_duration_stem_cell <- fixed(8); label("Table S5 'tauS' (h); stem-cell cycle duration (h)")
    amp_self_renewal <- fixed(0.1); label("Table S5 'pd'; stem-cell self-renewal amplitude (unitless)")
    S_a_min <- fixed(0.01); label("Table S5 'amin S' (fraction)")
    S_a_nor <- fixed(0.15); label("Table S5 'anor S' (fraction)")
    S_a_int <- fixed(0.45); label("Table S5 'aint S' (fraction)")
    S_a_max <- fixed(1.0); label("Table S5 'amax S' (fraction)")
    f_commit_erythroid <- fixed(0.15); label("Table S5 'alphaE'; BE influx weighting (unitless)")
    BE_a_min <- fixed(0.3); label("Table S5 'amin BE' (fraction)")
    BE_a_nor <- fixed(0.33); label("Table S5 'anor BE' (fraction)")
    BE_a_int <- fixed(0.66); label("Table S5 'aint BE' (fraction)")
    BE_a_max <- fixed(1.0); label("Table S5 'amax BE' (fraction)")
    sf_proliferation_feedback_erythroid <- fixed(0.3); label("Table S5 'wE'; erythroid weight in proliferation regulation (unitless)")
    sf_proliferation_feedback_stem_cell <- fixed(1.0); label("Table S5 'wS'; stem weight in proliferation regulation (unitless)")
    sf_self_renewal_feedback_erythroid <- fixed(-2); label("Table S5 'thetaE'; erythroid weight in self-renewal (unitless)")

    # Amplifications (A) and transit times (T) regulated by internalised EPO
    # (Supp. Table S4). Each is a sigmoidal Z-function of CEPO_int_rel.
    BE_A_min <- fixed(16); label("Table S4 'Amin BE' (fitted) (unitless)")
    BE_A_nor <- fixed(64); label("Table S4 'Anor BE' (unitless)")
    BE_A_max <- fixed(128); label("Table S4 'Amax BE' (fitted) (unitless)")
    BE_A_b <- fixed(0.624); label("Table S4 'AbBE' (fitted) (unitless)")
    BE_T_min <- fixed(50); label("Table S4 'T min BE' (h, fitted) (h)")
    BE_T_nor <- fixed(40); label("Table S4 'T nor BE' (h) (h)")
    BE_T_max <- fixed(35); label("Table S4 'T max BE' (h, fitted) (h)")
    BE_T_b <- fixed(2.48); label("Table S4 'T b BE' (fitted) (unitless)")
    CE_A_min <- fixed(1); label("Table S4 'Amin CE' (unitless)")
    CE_A_nor <- fixed(32); label("Table S4 'Anor CE' (unitless)")
    CE_A_max <- fixed(128); label("Table S4 'Amax CE' (fitted) (unitless)")
    CE_A_b <- fixed(0.0108); label("Table S4 'AbCE' (fitted) (unitless)")
    CE_T_min <- fixed(110); label("Table S4 'T min CE' (h, fitted) (h)")
    CE_T_nor <- fixed(40); label("Table S4 'T nor CE' (h) (h)")
    CE_T_max <- fixed(35); label("Table S4 'T max CE' (h, fitted) (h)")
    CE_T_b <- fixed(0.482); label("Table S4 'T b CE' (fitted) (unitless)")
    PEB_A_min <- fixed(1); label("Table S4 'Amin PEB' (unitless)")
    PEB_A_nor <- fixed(64); label("Table S4 'Anor PEB' (unitless)")
    PEB_A_max <- fixed(128); label("Table S4 'Amax PEB' (fitted) (unitless)")
    PEB_A_b <- fixed(1.01); label("Table S4 'AbPEB' (fitted) (unitless)")
    PEB_T_min <- fixed(48.1); label("Table S4 'T min PEB' (h, fitted) (h)")
    PEB_T_nor <- fixed(48); label("Table S4 'T nor PEB' (h, fitted) (h)")
    PEB_T_max <- fixed(42.9); label("Table S4 'T max PEB' (h, fitted) (h)")
    PEB_T_b <- fixed(1.30); label("Table S4 'T b PEB' (fitted) (unitless)")
    MEB_T_min <- fixed(62); label("Table S4 'T min MEB' (h) (h)")
    MEB_T_nor <- fixed(60); label("Table S4 'T nor MEB' (h, fitted) (h)")
    MEB_T_max <- fixed(31); label("Table S4 'T max MEB' (h, fitted) (h)")
    MEB_T_b <- fixed(0.329); label("Table S4 'T bMEB' (fitted) (unitless)")

    # Reticulocyte / erythrocyte parameters (Supp. Table S3)
    f_reticulocyte <- fixed(0.016); label("Table S3 'qRET'; reticulocyte fraction of red cells (fraction)")
    ERY_T_rnd <- fixed(1020); label("Table S3 'T rnd ERY' (h); random-removal transit (h)")
    ERY_T_age <- fixed(3060); label("Table S3 'T age ERY' (h); age-removal transit (~127.5 d) (h)")
    ERY_s_nor <- fixed(0.9); label("Table S3 'snor ERY'; age-vs-random split at steady state (fraction)")

    # Observable scaling constants (Supp. Table S3 / S8; simulation spec file)
    RETnor <- fixed(100); label("Table S3 'RETnor'; reticulocyte count scale (not stated)")
    RETprnor <- fixed(9.5); label("Table S3 'RET%nor'; reticulocyte-% scale (%)")
    ERYnor <- fixed(4.5); label("Table S3 'ERYnor'; erythrocyte count scale (not stated)")
    RBC_nor <- fixed(5.04); label("simulation spec 'RBC_nor'; red-cell count scale (not stated)")
    HK_nor <- fixed(0.43); label("Table S3 'HKnor'; haematocrit at steady state (fraction)")
    Blood_P_nor <- fixed(1418868.8); label("simulation spec 'Blood_P_nor'; plasma pool for haematocrit (not stated)")
    FERR_P_nor <- fixed(63.9); label("Table S8 'FERRPnor' (ug/L); ferritin scale (ug/L)")
    TRF_nor <- fixed(3); label("Table S8 'TRFnor' (g/L); transferrin scale (g/L)")
    TSAT_0 <- fixed(0.333); label("Table S8 'TSAT0'; steady-state transferrin saturation (fraction)")

    # ===================================================================
    # Iron-metabolism parameters (Supp. Table S7)
    # ===================================================================
    f_iron_recycling_loss <- fixed(0.364); label("Table S7 'dFe'; fraction of recycled iron lost (fraction)")
    k_TRFu_TRFl <- fixed(38.4); label("Table S7 'kul'; transferrin iron-binding rate (fitted) (1/h)")
    k_PEB <- fixed(0.206); label("Table S7 'kPEB'; erythroblast iron absorption (fitted) (1/h)")
    km_iron_binding_transferrin <- fixed(9.88); label("Table S7 'kMM'; Michaelis constant of TRF iron uptake (fitted) (unitless)")
    TRFZ_max <- fixed(0.999); label("Table S7 'TRFZmax' (fitted) (unitless)")
    TRFZ_min <- fixed(1.04); label("Table S7 'TRFZmin' (fitted) (unitless)")
    TRFZ_nor <- fixed(1.0); label("Table S7 'TRFZnor' (unitless)")
    TRFZ_b <- fixed(75.4); label("Table S7 'TRFZb' (fitted) (unitless)")
    k_TRFFP <- fixed(0.894); label("Table S7 'kTRFFP' (fitted) (unitless)")
    k_TRFHB <- fixed(35200); label("Table S7 'kTRFHB' (fitted) (unitless)")
    k_TRFFS <- fixed(47.8); label("Table S7 'kTRFFS' (fitted) (unitless)")
    k_TRFHEP <- fixed(4.42); label("Table S7 'kTRFHEP' (fitted) (unitless)")
    k_TRFu <- fixed(0.0209); label("Table S7 'kTRFu'; steady-state TRF production (fitted) (1/h)")
    d_TRFl <- fixed(0.0169); label("Table S7 'dTRFl'; loaded-transferrin degradation (fitted) (1/h)")
    ZFerro_max <- fixed(0.0395); label("Table S7 'ZFerromax' (fitted) (unitless)")
    ZFerro_min <- fixed(15.9); label("Table S7 'ZFerromin' (fitted) (unitless)")
    ZFerro_nor <- fixed(1.0); label("Table S7 'ZFerronor' (unitless)")
    ZFerro_b <- fixed(0.0573); label("Table S7 'ZFerroportb' (fitted) (unitless)")
    k_HEPFS <- fixed(0.0078); label("Table S7 'kHEPFS' (fitted) (unitless)")
    k_HEPFP <- fixed(0.0224); label("Table S7 'kHEPFP' (fitted) (unitless)")
    k_HEPHB <- fixed(0.000674); label("Table S7 'kHEPHB' (fitted) (unitless)")
    HEP_max <- fixed(2.24); label("Table S7 'HEPmax' (fitted) (unitless)")
    HEP_min <- fixed(0.00422); label("Table S7 'HEPmin' (fitted) (unitless)")
    HEP_nor <- fixed(1.0); label("Table S7 'HEPnor' (unitless)")
    HEP_b <- fixed(1.10); label("Table S7 'HEPb' (fitted) (unitless)")
    pow_iron_uptake_erythroblast <- fixed(1.0); label("Table S7 'alpha'; non-linearity of erythroblast iron uptake (unitless)")
    kiron_storage <- fixed(1.30); label("Table S7 'kS'; iron transfer to storage (fitted) (1/h)")
    Fe_intest_max <- fixed(1820); label("Table S7 'Feintestmax'; max intestinal absorption (unitless)")
    Delay_intest <- fixed(0.0417); label("Table S7 'Delayintest' (1/h); intestinal delay (1/h)")
    d_entero <- fixed(1.50); label("Table S7 'dentero' (1/h); enterocyte loss rate (1/h)")
    FeDiet_nor <- fixed(0.364); label("Table S7 'FeDietnor'; dietary iron (scale down for deficiency) (unitless)")

    # ===================================================================
    # Chemotherapy (CHOP) myelosuppression (Supp. Table S6)
    # ===================================================================
    k_cyclodox_delay <- fixed(0.0635); label("Table S6 'kCDCHOP Delay' (1/h); toxicity delay (fitted) (1/h)")
    k_cyclodox_S <- fixed(0.216); label("Table S6 'kCDCHOP S'; stem-cell toxicity (fitted) (unitless)")
    k_cyclodox_BE <- fixed(0.000191); label("Table S6 'kCDCHOP BE'; BE toxicity (fitted) (unitless)")
    k_cyclodox_CE <- fixed(0.0839); label("Table S6 'kCDCHOP CE'; CE toxicity (fitted) (unitless)")
    k_cyclodox_PEB <- fixed(0.0557); label("Table S6 'kCDCHOP PEB'; PEB toxicity (fitted) (unitless)")
    k_cyclodox_MEB <- fixed(0); label("Table S6 'kCDCHOP MEB' (set 0) (unitless)")
    k_cyclodox_RET <- fixed(0); label("Table S6 'kCDCHOP RET' (set 0) (unitless)")

    # ===================================================================
    # Scenario inputs (default 0; overridden per simulation scenario)
    # ===================================================================
    HEP_inflam <- fixed(0); label("additional constant hepcidin influx; >0 inflammation, <0 haemochromatosis (paper Model behaviour) (unitless)")
    DIET_FRAC <- fixed(1); label("fraction of normal dietary iron actually available; <1 models iron malnutrition (paper Iron deficiency scenario uses 0.5) (fraction)")
  })

  model({
    # ===================================================================
    # Steady-state ('_nor') quantities derived from the parameters.
    # These reproduce the initialisation in the authors' C++ code
    # (functionsdefliberythro.cpp); every relative iron compartment equals 1
    # at steady state and every '_0' initial value in Table S8 equals 1
    # (except TSAT_0 = 0.333). Computing them here (rather than using the
    # rounded Table-S7 'set' values) makes the steady state exact.
    # ===================================================================
    F_S_0 <- 1 # Table S8 'FS0'
    FHB_0 <- 1 # Table S8 'FHB0'
    TRFu_0 <- 1 # Table S8 'TRFu0'
    TRFl_0 <- 1 # Table S8 'TRFl0'
    NTBI_0 <- 1 # Table S8 'NTBI0' (code variable FERR_P_0)
    HEP_0 <- 1 # Table S8 'HEP0'

    # --- cell-lineage steady-state amplification chain (paper Eq. S5) ---
    Csout_nor <- S_a_nor / cycle_duration_stem_cell
    BE_A_nor_in <- (BE_A_nor - 1) / (log(BE_A_nor) / log(2))
    CBE_nor <- f_commit_erythroid * Csout_nor * BE_A_nor_in * BE_T_nor / BE_a_nor
    CBEout_nor <- f_commit_erythroid * Csout_nor * BE_A_nor
    CE_A_nor_in <- (CE_A_nor - 1) / (log(CE_A_nor) / log(2))
    CCE_nor <- CBEout_nor * CE_A_nor_in * CE_T_nor
    CCEout_nor <- CBEout_nor * CE_A_nor
    PEB_A_nor_in <- (PEB_A_nor - 1) / (log(PEB_A_nor) / log(2))
    CPEB_nor <- CCEout_nor * PEB_A_nor_in * PEB_T_nor
    CPEBout_nor <- CCEout_nor * PEB_A_nor
    CMEB_norsum <- CPEBout_nor * MEB_T_nor
    CMEB_nor_each <- CPEBout_nor * MEB_T_nor / 15
    CRETout_nor <- CPEBout_nor
    CERY_age_each <- ERY_s_nor * CPEBout_nor * ERY_T_age / 10
    CERY_rnd_nor <- (1 - ERY_s_nor) * CPEBout_nor * ERY_T_rnd
    CERY_nor <- ERY_s_nor * CPEBout_nor * ERY_T_age + (1 - ERY_s_nor) * CPEBout_nor * ERY_T_rnd
    CRET_nor <- CERY_nor * f_reticulocyte / (1 - f_reticulocyte)
    RET_T_nor <- (f_reticulocyte / (1 - f_reticulocyte)) * ((1 - ERY_s_nor) * ERY_T_rnd + ERY_s_nor * ERY_T_age)

    # --- iron carried through the lineage ---
    CFeUnitfactor <- CPEBout_nor / (k_PEB + d_TRFl) # normfe = (k_PEB+d_TRFl)*TRFl_0^alpha
    CFeMEB_nor_each <- CPEBout_nor * MEB_T_nor / 15
    CFeRETout_nor <- CPEBout_nor
    CFeERY_age_each <- ERY_s_nor * CPEBout_nor * ERY_T_age / 10
    CFeERY_rnd_nor <- (1 - ERY_s_nor) * CPEBout_nor * ERY_T_rnd
    CFeERY_nor <- ERY_s_nor * CPEBout_nor * ERY_T_age + (1 - ERY_s_nor) * CPEBout_nor * ERY_T_rnd
    CFeERyout_nor <- CPEBout_nor
    CFeRET_nor <- CFeERY_nor * f_reticulocyte / (1 - f_reticulocyte)

    # --- EPO PK-PD steady state ---
    CEPO_rb_0 <- (kon / (koff + kint)) * rbase * EPO_serum
    k_syn <- kdeg * rbase + kint * CEPO_rb_0
    CEPO_peri_0 <- (kepo12 / kepo21) * EPO_serum * EPO_Vc
    S_t_nor_O2 <- 100 / ((p50_oxygen_hemoglobin / PA_nor_O2)^hill_oxygen_hemoglobin + 1) - diff_so2_arteriovenous
    P_t_nor_O2 <- p50_oxygen_hemoglobin * (S_t_nor_O2 / (100 - S_t_nor_O2))^(1 / hill_oxygen_hemoglobin)

    # --- iron-metabolism steady-state-derived rate constants ---
    F_entero_nor <- FeDiet_nor
    Fe_oral_in_nor <- FeDiet_nor * (1 + d_entero + ZFerro_nor)
    k_intest <- F_entero_nor / (Fe_oral_in_nor / (Fe_intest_max + Fe_oral_in_nor) / (d_entero + ZFerro_nor))
    k_HB <- (1 - f_iron_recycling_loss) / (FHB_0 * ZFerro_nor)
    k_lu <- (k_TRFu_TRFl * TRFu_0 * NTBI_0 / (km_iron_binding_transferrin + NTBI_0) - (k_PEB + d_TRFl) * TRFl_0^pow_iron_uptake_erythroblast) / TRFl_0
    kFeTRF <- (-(F_entero_nor + kiron_storage * F_S_0 + k_HB * FHB_0) * ZFerro_nor + kiron_storage * NTBI_0 + k_TRFu_TRFl * TRFu_0 * NTBI_0 / (km_iron_binding_transferrin + NTBI_0)) / (k_lu * TRFl_0)
    d_TRFu <- (-k_TRFu_TRFl * TRFu_0 * NTBI_0 / (km_iron_binding_transferrin + NTBI_0) + k_lu * TRFl_0 + k_PEB * TRFl_0^pow_iron_uptake_erythroblast + k_TRFu * TRFZ_nor) / TRFu_0
    hep_deg <- HEP_nor / HEP_0
    F_P_0 <- kFeTRF * TRFl_0 + NTBI_0

    # haematocrit steady-state normaliser
    BLUT_Hknor <- (CRET_nor + CERY_nor) / ((CRET_nor + CERY_nor) + Blood_P_nor)

    # ===================================================================
    # Running sums and relative drivers
    # ===================================================================
    CMEBsum <- CMEB1 + CMEB2 + CMEB3 + CMEB4 + CMEB5 + CMEB6 + CMEB7 + CMEB8 +
      CMEB9 + CMEB10 + CMEB11 + CMEB12 + CMEB13 + CMEB14 + CMEB15
    CERYagesum <- CERYage1 + CERYage2 + CERYage3 + CERYage4 + CERYage5 +
      CERYage6 + CERYage7 + CERYage8 + CERYage9 + CERYage10
    CFeERYagesum <- CFeERYage1 + CFeERYage2 + CFeERYage3 + CFeERYage4 + CFeERYage5 +
      CFeERYage6 + CFeERYage7 + CFeERYage8 + CFeERYage9 + CFeERYage10
    CERYtot <- CERYrnd + CERYagesum
    CFeERYtot <- CFeERYrnd + CFeERYagesum

    # --- haemoglobin from erythrocyte iron content (paper, HB observable) ---
    HB <- HB_nor * CFeERYtot / CFeERY_nor

    # --- endogenous EPO production (paper Eq. S endogenous EPO) ---
    S_t_O2 <- 100 / ((p50_oxygen_hemoglobin / PA_nor_O2)^hill_oxygen_hemoglobin + 1) - diff_so2_arteriovenous * (HB_nor / HB)
    P_t_O2 <- p50_oxygen_hemoglobin * (S_t_O2 / (100 - S_t_O2))^(1 / hill_oxygen_hemoglobin)
    EPO_prod <- P_endo_max * exp(-b_EPO * P_t_O2 / P_t_nor_O2)
    P_endo_EPO <- (EPO_serum * kel - CEPO_rb_0 * koff + kon * rbase * EPO_serum) * EPO_prod

    # --- internalised-EPO relative signal (drives A and T functions) ---
    CEPO_int_rel <- EPOrb / CEPO_rb_0

    # --- free-receptor production feedback (paper Eq. 5) ---
    R_erythro_rel <- (w_RET * CRET + w_MEB * CMEBsum + w_PEB * CPEB + sf_epor_density_cfu_e * CCE + sf_epor_density_bfu_e * CBE) /
      (w_RET * CRET_nor + w_MEB * CMEB_norsum + w_PEB * CPEB_nor + sf_epor_density_cfu_e * CCE_nor + sf_epor_density_bfu_e * CBE_nor)

    # --- stem / progenitor relative pools ---
    Cs_rel <- Cs
    CE_rel <- (CBE + CCE + CPEB + CMEBsum) / (CBE_nor + CCE_nor + CPEB_nor + CMEB_norsum)

    # ===================================================================
    # Regulatory functions (self-renewal p, proliferative fractions a,
    # amplifications A and transit times T). Translated from the authors'
    # functionsliberythro.cpp (erythro_selfrenewal_p, erythro_prolif_f,
    # in_out_from_amplif_erythro, Zfun_erythro).
    # ===================================================================
    # self-renewal probability p (tanh feedback)
    thet_S <- (Cs_rel <= 1) * (2 / Cs_rel^0.6) + (Cs_rel > 1) * 2
    p <- amp_self_renewal * tanh(-thet_S * (Cs_rel - 1) - sf_self_renewal_feedback_erythroid * (CE_rel - 1)) + 0.5

    # proliferative fraction S_a (sigmoidal in log pool ratios)
    xS <- sf_proliferation_feedback_erythroid * log(CE_rel) + sf_proliferation_feedback_stem_cell * ((Cs_rel <= 1) * log(Cs_rel) + (Cs_rel > 1) * (Cs_rel - 1))
    yS <- -(0.5 / log(2)) *
      (log((S_a_int - S_a_max) / (S_a_min - S_a_int)) - log((S_a_nor - S_a_max) / (S_a_min - S_a_nor))) * xS +
      0.5 * log((S_a_nor - S_a_max) / (S_a_min - S_a_nor))
    S_a <- (S_a_max * exp(-yS) + S_a_min * exp(yS)) / (exp(-yS) + exp(yS))

    # proliferative fraction BE_a
    yBE <- -(0.5 / log(2)) *
      (log((BE_a_int - BE_a_max) / (BE_a_min - BE_a_int)) - log((BE_a_nor - BE_a_max) / (BE_a_min - BE_a_nor))) * xS +
      0.5 * log((BE_a_nor - BE_a_max) / (BE_a_min - BE_a_nor))
    BE_a <- (BE_a_max * exp(-yBE) + BE_a_min * exp(yBE)) / (exp(-yBE) + exp(yBE))

    # amplifications and transit times (Z-functions of internalised EPO)
    BE_A <- BE_A_max - (BE_A_max - BE_A_min) * exp(-log((BE_A_max - BE_A_min) / (BE_A_max - BE_A_nor)) * CEPO_int_rel^BE_A_b)
    BE_T <- BE_T_max - (BE_T_max - BE_T_min) * exp(-log((BE_T_max - BE_T_min) / (BE_T_max - BE_T_nor)) * CEPO_int_rel^BE_T_b)
    CE_A <- CE_A_max - (CE_A_max - CE_A_min) * exp(-log((CE_A_max - CE_A_min) / (CE_A_max - CE_A_nor)) * CEPO_int_rel^CE_A_b)
    CE_T <- CE_T_max - (CE_T_max - CE_T_min) * exp(-log((CE_T_max - CE_T_min) / (CE_T_max - CE_T_nor)) * CEPO_int_rel^CE_T_b)
    PEB_A <- PEB_A_max - (PEB_A_max - PEB_A_min) * exp(-log((PEB_A_max - PEB_A_min) / (PEB_A_max - PEB_A_nor)) * CEPO_int_rel^PEB_A_b)
    PEB_T <- PEB_T_max - (PEB_T_max - PEB_T_min) * exp(-log((PEB_T_max - PEB_T_min) / (PEB_T_max - PEB_T_nor)) * CEPO_int_rel^PEB_T_b)
    MEB_T <- MEB_T_max - (MEB_T_max - MEB_T_min) * exp(-log((MEB_T_max - MEB_T_min) / (MEB_T_max - MEB_T_nor)) * CEPO_int_rel^MEB_T_b)

    # amplification in/out split (A_in * A_out = A); A_in = (A-1)/log2(A)
    BE_A_in <- (BE_A - 1) / (log(BE_A) / log(2))
    BE_A_out <- BE_A / BE_A_in
    CE_A_in <- (CE_A - 1) / (log(CE_A) / log(2))
    CE_A_out <- CE_A / CE_A_in
    PEB_A_in <- (PEB_A - 1) / (log(PEB_A) / log(2))
    PEB_A_out <- PEB_A / PEB_A_in

    # ===================================================================
    # Ferroportin efficacy and plasma iron (paper Eq. 2, FP definition)
    # ===================================================================
    ZFerro <- ZFerro_max - (ZFerro_max - ZFerro_min) * exp(-log((ZFerro_max - ZFerro_min) / (ZFerro_max - ZFerro_nor)) * HEP^ZFerro_b)
    F_P <- kFeTRF * TRFl + NTBI

    # ===================================================================
    # Chemotherapy toxic insult (delayed), driving cell-stage kill rates.
    # The constant 1.1106781112 is the authors' fixed toxicity-scaling
    # factor applied to every stage (functionsliberythro.cpp / erythroksi).
    # ===================================================================
    drugout <- k_cyclodox_delay * ksiCD4
    Ksis <- 1.1106781112 * k_cyclodox_S * drugout
    Ksi_BE <- 1.1106781112 * k_cyclodox_BE * drugout
    Ksi_CE <- 1.1106781112 * k_cyclodox_CE * drugout
    Ksi_PEB <- 1.1106781112 * k_cyclodox_PEB * drugout
    Ksi_MEB <- 1.1106781112 * k_cyclodox_MEB * drugout
    Ksi_RET <- 1.1106781112 * k_cyclodox_RET * drugout

    # ===================================================================
    # EPO absorption model (paper Eqs. S7-S10); EPO is dosed into EPOsc.
    # ===================================================================
    d/dt(EPOsc) <- -EPOsc * (ka_direct_EPO + k_sc_lymph_EPO + kel_sc_EPO)
    d/dt(EPOF1) <- EPOsc * ka_direct_EPO - kFDelay * EPOF1
    d/dt(EPOF2) <- kFDelay * EPOF1 - kFDelay * EPOF2
    d/dt(EPOF3) <- kFDelay * EPOF2 - kFDelay * EPOF3
    d/dt(EPOF4) <- kFDelay * EPOF3 - kFDelay * EPOF4
    d/dt(EPOL1) <- EPOsc * k_sc_lymph_EPO - kLDelay * EPOL1
    d/dt(EPOL2) <- kLDelay * EPOL1 - kLDelay * EPOL2
    d/dt(EPOL3) <- kLDelay * EPOL2 - kLDelay * EPOL3
    d/dt(EPOL4) <- kLDelay * EPOL3 - kLDelay * EPOL4
    d/dt(EPOLy) <- kLDelay * EPOL4 - EPOLy * (ka_lymph_EPO + kel_lymph_EPO)
    EPO_exog <- (EPOLy * ka_lymph_EPO + kFDelay * EPOF4) / EPO_Vc

    # ===================================================================
    # EPO PK-PD (paper Eqs. 3-5)
    # ===================================================================
    d/dt(EPOcent) <- P_endo_EPO - kon * Rerythro * EPOcent + koff * EPOrb -
      kel * EPOcent - kepo12 * EPOcent + kepo21 * EPOperi / EPO_Vc + EPO_exog
    d/dt(EPOperi) <- kepo12 * EPO_Vc * EPOcent - kepo21 * EPOperi
    d/dt(EPOrb) <- kon * Rerythro * EPOcent - (koff + kint) * EPOrb
    d/dt(Rerythro) <- koff * EPOrb - kon * Rerythro * EPOcent - kdeg * Rerythro + k_syn * R_erythro_rel

    # ===================================================================
    # Erythropoietic cell lineage
    # ===================================================================
    Csout <- 2 * (1 - p) * Cs * S_a / cycle_duration_stem_cell
    d/dt(Cs) <- (2 * p - 1) * Cs * S_a / cycle_duration_stem_cell - Ksis * Cs

    d/dt(CBE) <- f_commit_erythroid * Csout * BE_A_in - CBE * BE_a / BE_T - CBE * Ksi_BE
    CBEout <- BE_A_out * CBE * BE_a / BE_T
    d/dt(CCE) <- CBEout * CE_A_in - CCE / CE_T - CCE * Ksi_CE # CE_a = 1
    CCEout <- CE_A_out * CCE / CE_T
    d/dt(CPEB) <- CCEout * PEB_A_in - CPEB / PEB_T - CPEB * Ksi_PEB # PEB_a = 1
    CPEBout <- PEB_A_out * CPEB / PEB_T
    CPEBout_rel <- CPEBout / CPEBout_nor

    # maturing erythroblasts (15 transit sub-compartments)
    d/dt(CMEB1) <- CPEBout - CMEB1 * 15 / MEB_T - CMEB1 * Ksi_MEB
    d/dt(CMEB2) <- CMEB1 * 15 / MEB_T - CMEB2 * 15 / MEB_T - CMEB2 * Ksi_MEB
    d/dt(CMEB3) <- CMEB2 * 15 / MEB_T - CMEB3 * 15 / MEB_T - CMEB3 * Ksi_MEB
    d/dt(CMEB4) <- CMEB3 * 15 / MEB_T - CMEB4 * 15 / MEB_T - CMEB4 * Ksi_MEB
    d/dt(CMEB5) <- CMEB4 * 15 / MEB_T - CMEB5 * 15 / MEB_T - CMEB5 * Ksi_MEB
    d/dt(CMEB6) <- CMEB5 * 15 / MEB_T - CMEB6 * 15 / MEB_T - CMEB6 * Ksi_MEB
    d/dt(CMEB7) <- CMEB6 * 15 / MEB_T - CMEB7 * 15 / MEB_T - CMEB7 * Ksi_MEB
    d/dt(CMEB8) <- CMEB7 * 15 / MEB_T - CMEB8 * 15 / MEB_T - CMEB8 * Ksi_MEB
    d/dt(CMEB9) <- CMEB8 * 15 / MEB_T - CMEB9 * 15 / MEB_T - CMEB9 * Ksi_MEB
    d/dt(CMEB10) <- CMEB9 * 15 / MEB_T - CMEB10 * 15 / MEB_T - CMEB10 * Ksi_MEB
    d/dt(CMEB11) <- CMEB10 * 15 / MEB_T - CMEB11 * 15 / MEB_T - CMEB11 * Ksi_MEB
    d/dt(CMEB12) <- CMEB11 * 15 / MEB_T - CMEB12 * 15 / MEB_T - CMEB12 * Ksi_MEB
    d/dt(CMEB13) <- CMEB12 * 15 / MEB_T - CMEB13 * 15 / MEB_T - CMEB13 * Ksi_MEB
    d/dt(CMEB14) <- CMEB13 * 15 / MEB_T - CMEB14 * 15 / MEB_T - CMEB14 * Ksi_MEB
    d/dt(CMEB15) <- CMEB14 * 15 / MEB_T - CMEB15 * 15 / MEB_T - CMEB15 * Ksi_MEB
    CMEBout_last <- CMEB15 * 15 / MEB_T

    # reticulocytes
    RET_T <- RET_T_nor + MEB_T_nor - MEB_T
    d/dt(CRET) <- CMEBout_last - CRET / RET_T - Ksi_RET * CRET
    CRETout <- CRET / RET_T

    # erythrocytes: age-vs-random split regulated by reticulocyte output
    ERY_s <- exp(log(ERY_s_nor) * (CRETout / CRETout_nor)^2)
    d/dt(CERYage1) <- ERY_s * CRETout - CERYage1 * 10 / ERY_T_age
    d/dt(CERYage2) <- CERYage1 * 10 / ERY_T_age - CERYage2 * 10 / ERY_T_age
    d/dt(CERYage3) <- CERYage2 * 10 / ERY_T_age - CERYage3 * 10 / ERY_T_age
    d/dt(CERYage4) <- CERYage3 * 10 / ERY_T_age - CERYage4 * 10 / ERY_T_age
    d/dt(CERYage5) <- CERYage4 * 10 / ERY_T_age - CERYage5 * 10 / ERY_T_age
    d/dt(CERYage6) <- CERYage5 * 10 / ERY_T_age - CERYage6 * 10 / ERY_T_age
    d/dt(CERYage7) <- CERYage6 * 10 / ERY_T_age - CERYage7 * 10 / ERY_T_age
    d/dt(CERYage8) <- CERYage7 * 10 / ERY_T_age - CERYage8 * 10 / ERY_T_age
    d/dt(CERYage9) <- CERYage8 * 10 / ERY_T_age - CERYage9 * 10 / ERY_T_age
    d/dt(CERYage10) <- CERYage9 * 10 / ERY_T_age - CERYage10 * 10 / ERY_T_age
    d/dt(CERYrnd) <- (1 - ERY_s) * CRETout - CERYrnd / ERY_T_rnd

    # ===================================================================
    # Iron carried through the erythropoietic lineage
    # ===================================================================
    CFeMEBin <- (k_PEB + d_TRFl) * CPEBout_rel * TRFl^pow_iron_uptake_erythroblast * CFeUnitfactor
    d/dt(CFeMEB1) <- CFeMEBin - CFeMEB1 * 15 / MEB_T
    d/dt(CFeMEB2) <- CFeMEB1 * 15 / MEB_T - CFeMEB2 * 15 / MEB_T
    d/dt(CFeMEB3) <- CFeMEB2 * 15 / MEB_T - CFeMEB3 * 15 / MEB_T
    d/dt(CFeMEB4) <- CFeMEB3 * 15 / MEB_T - CFeMEB4 * 15 / MEB_T
    d/dt(CFeMEB5) <- CFeMEB4 * 15 / MEB_T - CFeMEB5 * 15 / MEB_T
    d/dt(CFeMEB6) <- CFeMEB5 * 15 / MEB_T - CFeMEB6 * 15 / MEB_T
    d/dt(CFeMEB7) <- CFeMEB6 * 15 / MEB_T - CFeMEB7 * 15 / MEB_T
    d/dt(CFeMEB8) <- CFeMEB7 * 15 / MEB_T - CFeMEB8 * 15 / MEB_T
    d/dt(CFeMEB9) <- CFeMEB8 * 15 / MEB_T - CFeMEB9 * 15 / MEB_T
    d/dt(CFeMEB10) <- CFeMEB9 * 15 / MEB_T - CFeMEB10 * 15 / MEB_T
    d/dt(CFeMEB11) <- CFeMEB10 * 15 / MEB_T - CFeMEB11 * 15 / MEB_T
    d/dt(CFeMEB12) <- CFeMEB11 * 15 / MEB_T - CFeMEB12 * 15 / MEB_T
    d/dt(CFeMEB13) <- CFeMEB12 * 15 / MEB_T - CFeMEB13 * 15 / MEB_T
    d/dt(CFeMEB14) <- CFeMEB13 * 15 / MEB_T - CFeMEB14 * 15 / MEB_T
    d/dt(CFeMEB15) <- CFeMEB14 * 15 / MEB_T - CFeMEB15 * 15 / MEB_T
    CFeMEBout_last <- CFeMEB15 * 15 / MEB_T

    d/dt(CFeRET) <- CFeMEBout_last - CFeRET / RET_T
    CFeRETout <- CFeRET / RET_T

    FeERY_s <- exp(log(ERY_s_nor) * (CFeRETout / CFeRETout_nor)^2)
    d/dt(CFeERYage1) <- FeERY_s * CFeRETout - CFeERYage1 * 10 / ERY_T_age
    d/dt(CFeERYage2) <- CFeERYage1 * 10 / ERY_T_age - CFeERYage2 * 10 / ERY_T_age
    d/dt(CFeERYage3) <- CFeERYage2 * 10 / ERY_T_age - CFeERYage3 * 10 / ERY_T_age
    d/dt(CFeERYage4) <- CFeERYage3 * 10 / ERY_T_age - CFeERYage4 * 10 / ERY_T_age
    d/dt(CFeERYage5) <- CFeERYage4 * 10 / ERY_T_age - CFeERYage5 * 10 / ERY_T_age
    d/dt(CFeERYage6) <- CFeERYage5 * 10 / ERY_T_age - CFeERYage6 * 10 / ERY_T_age
    d/dt(CFeERYage7) <- CFeERYage6 * 10 / ERY_T_age - CFeERYage7 * 10 / ERY_T_age
    d/dt(CFeERYage8) <- CFeERYage7 * 10 / ERY_T_age - CFeERYage8 * 10 / ERY_T_age
    d/dt(CFeERYage9) <- CFeERYage8 * 10 / ERY_T_age - CFeERYage9 * 10 / ERY_T_age
    d/dt(CFeERYage10) <- CFeERYage9 * 10 / ERY_T_age - CFeERYage10 * 10 / ERY_T_age
    d/dt(CFeERYrnd) <- (1 - FeERY_s) * CFeRETout - CFeERYrnd / ERY_T_rnd
    CFeERyout <- CFeERYage10 * 10 / ERY_T_age + CFeERYrnd / ERY_T_rnd
    CFeERyout_rel <- CFeERyout / CFeERyout_nor

    # ===================================================================
    # Iron metabolism (paper Eqs. 1, 4-7 and NTBI/TRF equations)
    # NTBI is the authors' plasma non-transferrin-bound-iron pool
    # (code variable FERR_P); FS is storage iron (serum-ferritin surrogate).
    # ===================================================================
    AHEP <- (k_HEPFS * FS / F_S_0 + k_HEPFP * F_P / F_P_0 + k_HEPHB * HB / HB_nor) /
      (k_HEPFS + k_HEPFP + k_HEPHB)
    HEP_prod <- HEP_max - (HEP_max - HEP_min) * exp(-log((HEP_max - HEP_min) / (HEP_max - HEP_nor)) * AHEP^HEP_b)
    d/dt(HEP) <- HEP_prod - hep_deg * HEP + HEP_inflam

    # intestinal / enterocyte iron absorption (oral iron is dosed into CFe)
    d/dt(CFe) <- -Delay_intest * CFe
    F_oral_in <- (1 + d_entero + ZFerro_nor) * FeDiet_nor * DIET_FRAC + Delay_intest * CFe
    d/dt(Fentero) <- k_intest * F_oral_in / (F_oral_in + Fe_intest_max) - (d_entero + ZFerro) * Fentero

    # non-transferrin-bound iron (IV iron is dosed into NTBI)
    d/dt(NTBI) <- (Fentero + kiron_storage * FS + k_HB * FHB) * ZFerro + k_lu * kFeTRF * TRFl -
      kiron_storage * NTBI - k_TRFu_TRFl * TRFu * NTBI / (km_iron_binding_transferrin + NTBI)

    # storage iron (liver)
    d/dt(FS) <- -kiron_storage * FS * ZFerro + kiron_storage * NTBI

    # transferrin (loaded / free), production regulated by a Z-function
    z_var <- (k_TRFFP * F_P / F_P_0 + k_TRFHB * HB / HB_nor + k_TRFFS * FS / F_S_0 + k_TRFHEP * HEP / HEP_0) /
      (k_TRFFP + k_TRFHB + k_TRFFS + k_TRFHEP)
    TRFZ <- TRFZ_max - (TRFZ_max - TRFZ_min) * exp(-log((TRFZ_max - TRFZ_min) / (TRFZ_max - TRFZ_nor)) * z_var^TRFZ_b)
    d/dt(TRFl) <- k_TRFu_TRFl * TRFu * NTBI / (km_iron_binding_transferrin + NTBI) - k_lu * TRFl - (k_PEB + d_TRFl) * CPEBout_rel * TRFl^pow_iron_uptake_erythroblast
    d/dt(TRFu) <- -k_TRFu_TRFl * TRFu * NTBI / (km_iron_binding_transferrin + NTBI) + k_lu * TRFl + k_PEB * CPEBout_rel * TRFl^pow_iron_uptake_erythroblast +
      k_TRFu * CPEBout_rel * TRFZ - d_TRFu * TRFu

    # haemoglobin-recycling iron
    d/dt(FHB) <- (1 - f_iron_recycling_loss) * CFeERyout_rel - k_HB * FHB * ZFerro

    # chemotherapy toxic-insult delay chain (dosed into ksiCD1)
    d/dt(ksiCD1) <- -k_cyclodox_delay * ksiCD1
    d/dt(ksiCD2) <- k_cyclodox_delay * ksiCD1 - k_cyclodox_delay * ksiCD2
    d/dt(ksiCD3) <- k_cyclodox_delay * ksiCD2 - k_cyclodox_delay * ksiCD3
    d/dt(ksiCD4) <- k_cyclodox_delay * ksiCD3 - k_cyclodox_delay * ksiCD4

    # ===================================================================
    # Initial conditions: physiological steady state (Table S8; the '_nor'
    # cell values and the relative iron values all computed above).
    # ===================================================================
    EPOcent(0) <- EPO_serum
    EPOperi(0) <- CEPO_peri_0
    EPOrb(0) <- CEPO_rb_0
    Rerythro(0) <- rbase
    Cs(0) <- 1
    CBE(0) <- CBE_nor
    CCE(0) <- CCE_nor
    CPEB(0) <- CPEB_nor
    CMEB1(0) <- CMEB_nor_each
    CMEB2(0) <- CMEB_nor_each
    CMEB3(0) <- CMEB_nor_each
    CMEB4(0) <- CMEB_nor_each
    CMEB5(0) <- CMEB_nor_each
    CMEB6(0) <- CMEB_nor_each
    CMEB7(0) <- CMEB_nor_each
    CMEB8(0) <- CMEB_nor_each
    CMEB9(0) <- CMEB_nor_each
    CMEB10(0) <- CMEB_nor_each
    CMEB11(0) <- CMEB_nor_each
    CMEB12(0) <- CMEB_nor_each
    CMEB13(0) <- CMEB_nor_each
    CMEB14(0) <- CMEB_nor_each
    CMEB15(0) <- CMEB_nor_each
    CRET(0) <- CRET_nor
    CERYrnd(0) <- CERY_rnd_nor
    CERYage1(0) <- CERY_age_each
    CERYage2(0) <- CERY_age_each
    CERYage3(0) <- CERY_age_each
    CERYage4(0) <- CERY_age_each
    CERYage5(0) <- CERY_age_each
    CERYage6(0) <- CERY_age_each
    CERYage7(0) <- CERY_age_each
    CERYage8(0) <- CERY_age_each
    CERYage9(0) <- CERY_age_each
    CERYage10(0) <- CERY_age_each
    CFeMEB1(0) <- CFeMEB_nor_each
    CFeMEB2(0) <- CFeMEB_nor_each
    CFeMEB3(0) <- CFeMEB_nor_each
    CFeMEB4(0) <- CFeMEB_nor_each
    CFeMEB5(0) <- CFeMEB_nor_each
    CFeMEB6(0) <- CFeMEB_nor_each
    CFeMEB7(0) <- CFeMEB_nor_each
    CFeMEB8(0) <- CFeMEB_nor_each
    CFeMEB9(0) <- CFeMEB_nor_each
    CFeMEB10(0) <- CFeMEB_nor_each
    CFeMEB11(0) <- CFeMEB_nor_each
    CFeMEB12(0) <- CFeMEB_nor_each
    CFeMEB13(0) <- CFeMEB_nor_each
    CFeMEB14(0) <- CFeMEB_nor_each
    CFeMEB15(0) <- CFeMEB_nor_each
    CFeRET(0) <- CFeRET_nor
    CFeERYrnd(0) <- CFeERY_rnd_nor
    CFeERYage1(0) <- CFeERY_age_each
    CFeERYage2(0) <- CFeERY_age_each
    CFeERYage3(0) <- CFeERY_age_each
    CFeERYage4(0) <- CFeERY_age_each
    CFeERYage5(0) <- CFeERY_age_each
    CFeERYage6(0) <- CFeERY_age_each
    CFeERYage7(0) <- CFeERY_age_each
    CFeERYage8(0) <- CFeERY_age_each
    CFeERYage9(0) <- CFeERY_age_each
    CFeERYage10(0) <- CFeERY_age_each
    HEP(0) <- 1
    NTBI(0) <- 1
    FS(0) <- 1
    TRFl(0) <- 1
    TRFu(0) <- 1
    Fentero(0) <- F_entero_nor

    # ===================================================================
    # Clinically observable outputs (paper, CalculateOutput mapping)
    # ===================================================================
    Ferritin <- FERR_P_nor * FS # serum ferritin (ug/L)
    TSAT <- TRFl / (TRFl + TRFu) * (TRFl_0 + TRFu_0) / TRFl_0 * TSAT_0 # transferrin saturation (fraction)
    Transferrin <- TRF_nor * (TRFl + TRFu) / (TRFl_0 + TRFu_0) # serum transferrin (g/L)
    SerumIron <- F_P / F_P_0 # serum iron (relative to steady state)
    Ferroportin <- ZFerro # ferroportin efficacy (relative)
    EPOserum_obs <- EPOcent # serum EPO (IU/L)
    Reticulocytes <- RETnor * CRET / CRET_nor # reticulocyte count (relative scale)
    ReticulocytePct <- RETprnor * CRET / ((CRET_nor / (CERY_nor + CRET_nor)) * (CRET + CERYtot)) # reticulocyte %
    RBC <- RBC_nor * (CRET + CERYtot) / (CERY_nor + CRET_nor) # red blood cell count (10^12/L)
    Erythrocytes <- ERYnor * CERYtot / CERY_nor # erythrocyte count
    Haematocrit <- (CRET + CERYtot) / ((CRET + CERYtot) + Blood_P_nor) / BLUT_Hknor * HK_nor # haematocrit (fraction)
    Haemoglobin <- HB # haemoglobin (g/dL)
  })
}
