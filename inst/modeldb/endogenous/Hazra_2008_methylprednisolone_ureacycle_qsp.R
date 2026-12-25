Hazra_2008_methylprednisolone_ureacycle_qsp <- function() {
  description <- paste(
    "Preclinical (rat).",
    "QSP / pharmacogenomic systems model of methylprednisolone (MPL) effects on",
    "hepatic urea-cycle gene expression in adrenalectomized male Wistar rats.",
    "A fixed two-compartment MPL PK model drives a fifth-generation",
    "glucocorticoid-receptor cascade (GR mRNA, free receptor, cytosolic and",
    "nuclear drug-receptor complex); the nuclear complex DR(N) is the common",
    "driving force for indirect-response models of 15 urea-cycle-related genes",
    "across six model types (A linear stimulation, B saturable stimulation, C",
    "biphasic stimulation with a biosignal inhibitor, D/E biphasic degradation",
    "with a biosignal stimulator, F down-regulation). Acute (50 mg/kg IV bolus)",
    "and chronic (0.3 mg/kg/hr continuous infusion for 7 days) regimens were fit",
    "simultaneously and are selected by the REGIMEN_CONTINF covariate, which",
    "switches the regimen-specific fixed PK and receptor baselines and applies",
    "the chronic microarray scaling factor. Time in hours; mRNA as normalized",
    "intensity (1 at baseline). Deterministic: no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Hazra A, Pyszczynski NA, DuBois DC, Almon RR, Jusko WJ.",
    "Pharmacodynamic Modeling of Acute and Chronic Effects of Methylprednisolone",
    "on Hepatic Urea Cycle Genes in Rats. Gene Regul Syst Bio. 2008;2:1-19.",
    "PMCID: PMC2733100. PMID: 19787073.",
    "Fixed PK and receptor parameters from Table 1; gene parameters from",
    "Tables 2-5; equations 1-17. Receptor-model parameters were fixed from",
    "Hazra et al. 2007 and Sun et al. 1998; PK from Ramakrishnan et al. 2002",
    "and Sun et al. 1998.",
    sep = " "
  )
  vignette <- "Hazra_2008_methylprednisolone_ureacycle"

  units <- list(
    time = "h",
    dosing = "mg/kg (MPL amount in the central compartment; 50 mg/kg IV bolus for the acute regimen, 0.3 mg/kg/hr zero-order infusion for the chronic regimen)",
    concentration = "mg/L for MPL in central (converted internally to free nM for receptor binding); normalized intensity (unitless, 1 at baseline) for every gene mRNA output"
  )

  # The GR-cascade and gene/biosignal states are species of the published
  # pharmacogenomic network; none maps onto a canonical PK compartment role.
  # mrna_gr, r, dr, drn are the receptor model (Eqs 3-6). Each gene has an mrna
  # state; the biphasic genes (Models C/D/E) carry a biosignal (bs_*) state too.
  paper_specific_compartments <- c(
    "mrna_gr",
    "r",
    "dr",
    "drn",
    "mrna_tat",
    "mrna_aspat",
    "mrna_ass",
    "mrna_mdh",
    "mrna_odc",
    "bs_odc",
    "mrna_asl",
    "bs_asl",
    "mrna_cebp",
    "bs_cebp",
    "mrna_cps",
    "bs_cps",
    "mrna_alt",
    "bs_alt",
    "mrna_otc",
    "bs_otc",
    "mrna_arg",
    "bs_arg",
    "mrna_gdh",
    "bs_gdh",
    "mrna_grarr",
    "mrna_ca",
    "mrna_ga"
  )
  paper_specific_parameters <- c(
    "b0_alt",
    "b0_arg",
    "b0_asl",
    "b0_aspat_bolus",
    "b0_aspat_cinf",
    "b0_ass_bolus",
    "b0_ass_cinf",
    "b0_ca",
    "b0_cebp",
    "b0_cps",
    "b0_ga",
    "b0_gdh",
    "b0_grarr_bolus",
    "b0_grarr_cinf",
    "b0_mdh",
    "b0_odc_bolus",
    "b0_odc_cinf",
    "b0_otc_bolus",
    "b0_otc_cinf",
    "b0_tat_bolus",
    "b0_tat_cinf",
    "gam_asl",
    "gam_cebp",
    "gam_odc",
    "ic50_asl",
    "ic50_ca",
    "ic50_cebp",
    "ic50_ga",
    "ic50_grarr",
    "ic50_grmrna",
    "ic50_odc",
    "kdgr_alt",
    "kdgr_arg",
    "kdgr_asl",
    "kdgr_aspat",
    "kdgr_ass",
    "kdgr_ca",
    "kdgr_cebp",
    "kdgr_cps",
    "kdgr_ga",
    "kdgr_gdh",
    "kdgr_gr",
    "kdgr_grarr",
    "kdgr_grmrna",
    "kdgr_mdh",
    "kdgr_odc",
    "kdgr_otc",
    "kdgr_tat",
    "ke_alt",
    "ke_arg",
    "ke_asl",
    "ke_cebp",
    "ke_cps",
    "ke_gdh",
    "ke_odc",
    "ke_otc",
    "mrna0_gr_bolus",
    "mrna0_gr_cinf",
    "r0_bolus",
    "r0_cinf",
    "s_asl",
    "s_cebp",
    "s_odc",
    "s_tat",
    "sbs_alt",
    "sbs_cps",
    "sbs_otc",
    "sc50_arg",
    "sc50_aspat",
    "sc50_ass",
    "sc50_gdh",
    "sc50_mdh",
    "sdrn_alt",
    "sdrn_arg",
    "sdrn_cps",
    "sdrn_gdh",
    "sdrn_otc",
    "sf_alt",
    "sf_arg",
    "sf_asl",
    "sf_aspat",
    "sf_ass",
    "sf_cebp",
    "sf_cps",
    "sf_gdh",
    "sf_grarr",
    "sf_mdh",
    "sf_odc",
    "sf_otc",
    "sf_tat"
  )

  compartmentData <- list(
    central = list(analyte = "methylprednisolone", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "methylprednisolone", units = "mg/kg", specimen = "tissue", verified = TRUE),
    mrna_gr = list(
      analyte = "glucocorticoid-receptor mRNA (driving the receptor cascade)",
      units = "fmol/g",
      specimen = "tissue",
      verified = TRUE
    ),
    r = list(
      analyte = "free cytosolic glucocorticoid receptor",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    dr = list(
      analyte = "cytosolic drug-receptor complex (DR)",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    drn = list(
      analyte = "nuclear drug-receptor complex DR(N) (common driving force)",
      units = "fmol/mg protein (treated as nM)",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_tat = list(
      analyte = "tyrosine aminotransferase mRNA (normalized intensity)",
      units = "(normalized intensity)",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_aspat = list(
      analyte = "aspartate aminotransferase mRNA (normalized intensity)",
      units = "(normalized intensity)",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_ass = list(
      analyte = "argininosuccinate synthetase mRNA (normalized intensity)",
      units = "(normalized intensity)",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_mdh = list(
      analyte = "malate dehydrogenase mRNA (normalized intensity)",
      units = "(normalized intensity)",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_odc = list(
      analyte = "ornithine decarboxylase mRNA (normalized intensity)",
      units = "(normalized intensity)",
      specimen = "tissue",
      verified = TRUE
    ),
    bs_odc = list(
      analyte = "biosignal transduction state for ODC",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_asl = list(
      analyte = "argininosuccinate lyase mRNA (normalized intensity)",
      units = "(normalized intensity)",
      specimen = "tissue",
      verified = TRUE
    ),
    bs_asl = list(
      analyte = "biosignal transduction state for ASL",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_cebp = list(
      analyte = "CCAAT/enhancer binding protein beta mRNA (normalized intensity)",
      units = "(normalized intensity)",
      specimen = "tissue",
      verified = TRUE
    ),
    bs_cebp = list(
      analyte = "biosignal transduction state for CEBP-beta",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_cps = list(
      analyte = "carbamoyl phosphate synthetase mRNA (normalized intensity)",
      units = "(normalized intensity)",
      specimen = "tissue",
      verified = TRUE
    ),
    bs_cps = list(
      analyte = "biosignal transduction state for CPS",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_alt = list(
      analyte = "alanine aminotransferase mRNA (normalized intensity)",
      units = "(normalized intensity)",
      specimen = "tissue",
      verified = TRUE
    ),
    bs_alt = list(
      analyte = "biosignal transduction state for ALT",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_otc = list(
      analyte = "ornithine transcarbamoylase mRNA (normalized intensity)",
      units = "(normalized intensity)",
      specimen = "tissue",
      verified = TRUE
    ),
    bs_otc = list(
      analyte = "biosignal transduction state for OTC",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_arg = list(
      analyte = "arginase mRNA (normalized intensity)",
      units = "(normalized intensity)",
      specimen = "tissue",
      verified = TRUE
    ),
    bs_arg = list(
      analyte = "biosignal transduction state for ARG",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_gdh = list(
      analyte = "glutamate dehydrogenase mRNA (normalized intensity)",
      units = "(normalized intensity)",
      specimen = "tissue",
      verified = TRUE
    ),
    bs_gdh = list(
      analyte = "biosignal transduction state for GDH",
      units = "fmol/mg protein",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_grarr = list(
      analyte = "glucocorticoid-receptor mRNA (gene-array measurement, Class 4A)",
      units = "(normalized intensity)",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_ca = list(
      analyte = "carbonic anhydrase mRNA (normalized intensity, acute only)",
      units = "(normalized intensity)",
      specimen = "tissue",
      verified = TRUE
    ),
    mrna_ga = list(
      analyte = "glutaminase mRNA (normalized intensity, acute only)",
      units = "(normalized intensity)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    REGIMEN_CONTINF = list(
      description = "Dosing-regimen (administration-mode) indicator selecting the regimen-specific fixed parameter set",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (acute single 50 mg/kg IV bolus)",
      notes = paste(
        "1 = chronic 0.3 mg/kg/hr continuous (zero-order) infusion for 7 days;",
        "0 = acute single 50 mg/kg IV bolus. Time-fixed per simulation. Unlike a",
        "simple disposition-parameter shift, here the indicator switches the whole",
        "regimen-specific fixed set because the two regimens' fixed PK and receptor",
        "baselines came from two different prior studies (acute: Sun 1998; chronic:",
        "Ramakrishnan 2002): clearance (5.61 vs 3.48 L/hr/kg; the lower chronic CL",
        "reflects saturation of metabolism at the high bolus dose), central volume,",
        "k12, k21 (Table 1), the GR mRNA and receptor baselines mRNA0GR and R0",
        "(Table 1), six genes' acute-vs-chronic mRNA baselines (Tables 2-5), and",
        "whether the chronic microarray scaling factor SF is applied to the output",
        "(Eq. 17, Ychronic = mRNA^SF; the acute output is the raw mRNA). Supply a",
        "matching dosing event (bolus for 0, infusion for 1)."
      ),
      source_name = "study regimen (acute bolus vs chronic infusion); derived, not a source column"
    )
  )

  population <- list(
    species = "rat (Wistar, adrenalectomized male)",
    n_subjects = 95,
    n_subjects_acute = "51 (47 MPL-treated + 4 vehicle controls)",
    n_subjects_chronic = "44 (40 MPL-treated + 4 saline-pump controls)",
    n_studies = 2,
    weight_range = "225-250 g (acute study); 300-350 g (chronic study)",
    sex_female_pct = 0,
    disease_state = "adrenalectomized (ADX) to remove endogenous corticosterone so gene baselines are stationary",
    dose_range = "acute: single 50 mg/kg IV bolus (external jugular cannula); chronic: 0.3 mg/kg/hr subcutaneous continuous infusion via Alzet osmotic pump for 7 days",
    regions = "USA",
    notes = paste(
      "Liver gene expression measured by Affymetrix microarrays (RG-U34A for the",
      "acute study, RAE-230A for the chronic study; the SF scaling factor",
      "reconciles the two chip platforms). Rats sacrificed at serial times over",
      "72 h (acute) or 168 h (chronic). Data submitted to NCBI GEO (GDS253,",
      "GDS972). Both studies modeled simultaneously per gene in ADAPT II by",
      "maximum likelihood (Eq. 18 power variance model). The underlying PK and",
      "receptor-dynamics parameters were fixed from prior publications and act as",
      "the driving force; only the gene-level parameters were estimated here."
    )
  )

  ini({
    # =====================================================================
    # Every value is FIXED. The PK (Table 1) and glucocorticoid-receptor
    # cascade (Table 1, Eqs 3-8) were fixed from prior publications and used
    # as the driving force; the gene parameters (Tables 2-5) were estimated
    # per gene in ADAPT II but are shipped as fixed point estimates (this
    # library model carries no IIV or residual error). Regimen-specific
    # values carry a _bolus (acute) or _cinf (chronic continuous infusion)
    # suffix and are selected in model() by REGIMEN_CONTINF. Time is in
    # HOURS; DR(N), SC50, IC50 are in fmol/mg protein (treated numerically as
    # nM, per the paper's convention).
    # =====================================================================

    # --- MPL physical constants
    mw <- fixed(374.48) ; label("Methylprednisolone molar mass (g/mol)")  # methylprednisolone free base MW
    fu <- fixed(0.23) ; label("Unbound fraction of MPL in plasma (unitless)")  # Methods, fixed from Kong and Jusko 1991

    # --- Two-compartment MPL PK (Table 1), regimen-specific fixed values
    cl_bolus <- fixed(5.61) ; label("Clearance, acute bolus (L/h/kg)")  # Table 1 'CL' acute = 5.61
    cl_cinf <- fixed(3.48) ; label("Clearance, chronic infusion (L/h/kg)")  # Table 1 'CL' chronic = 3.48
    vc_bolus <- fixed(0.82) ; label("Central volume, acute bolus (L/kg)")  # Table 1 'Vp' (central volume) acute = 0.82
    vc_cinf <- fixed(0.73) ; label("Central volume, chronic infusion (L/kg)")  # Table 1 'Vp' chronic = 0.73
    k12_bolus <- fixed(0.32) ; label("Central-to-tissue rate, acute (1/h)")  # Table 1 'k12' acute = 0.32
    k12_cinf <- fixed(0.98) ; label("Central-to-tissue rate, chronic (1/h)")  # Table 1 'k12' chronic = 0.98
    k21_bolus <- fixed(0.69) ; label("Tissue-to-central rate, acute (1/h)")  # Table 1 'k21' acute = 0.69
    k21_cinf <- fixed(1.78) ; label("Tissue-to-central rate, chronic (1/h)")  # Table 1 'k21' chronic = 1.78

    # --- GR receptor dynamics (Table 1, Eqs 3-8), shared constants
    kdgr_grmrna <- fixed(0.122) ; label("GR mRNA loss rate constant (1/h)")  # Table 1 'kdgr,GRmRNA' = 0.122
    ic50_grmrna <- fixed(123.7) ; label("DR(N) for 50% inhibition of GR mRNA synthesis (fmol/mg)")  # Table 1 'IC50' = 123.7
    kon <- fixed(0.019) ; label("Association rate constant for steroid-GR binding (1/(nM*h))")  # Table 1 'kon' = 1.9e-2
    k_nuclear_translocation <- fixed(58.1) ; label("Translocation rate constant DR to nucleus (1/h)")  # Table 1 'kT' = 58.1
    k_nuclear_recycling <- fixed(0.402) ; label("Overall turnover rate of DR(N) (1/h)")  # Table 1 'kre' = 0.402
    f_receptor_recycled <- fixed(0.690) ; label("Fraction of GR recycled from nucleus (unitless)")  # Table 1 'Rf' = 0.690
    kdgr_gr <- fixed(0.0403) ; label("Free GR loss rate constant (1/h)")  # Table 1 'kdgr,GR' = 0.0403
    # Regimen-specific receptor baselines (used to derive ksyn via Eqs 7-8 and
    # as initial conditions). ksyn,GRmRNA = kdgr,GRmRNA*mRNA0GR gives the
    # Table 1 values (0.122*25.8 = 3.15 acute; 0.122*3.65 = 0.45 chronic);
    # ksyn,GR = (R0/mRNA0GR)*kdgr,GR gives 0.84 acute and 3.63 chronic.
    mrna0_gr_bolus <- fixed(25.8) ; label("GR mRNA baseline, acute (fmol/g)")  # Table 1 'mRNA0GR' acute = 25.8
    mrna0_gr_cinf <- fixed(3.65) ; label("GR mRNA baseline, chronic (fmol/g)")  # Table 1 'mRNA0GR' chronic = 3.65
    r0_bolus <- fixed(540.7) ; label("GR baseline, acute (fmol/mg)")  # Table 1 'R0' acute = 540.7
    r0_cinf <- fixed(328.7) ; label("GR baseline, chronic (fmol/mg)")  # Table 1 'R0' chronic = 328.7

    # ===================== Class 1 genes (Table 2) =====================
    # TAT: Model A (linear stimulation, Eq. 11a)
    kdgr_tat <- fixed(0.448) ; label("TAT mRNA loss rate (1/h)")  # Table 2 'kdgr,Enz' TAT = 0.448
    s_tat <- fixed(0.003) ; label("TAT linear stimulation constant by DR(N) (1/(fmol/mg))")  # Table 2 'SDR(N)' TAT = 0.003
    sf_tat <- fixed(2.7) ; label("TAT chronic scaling factor (unitless)")  # Table 2 'SF' TAT = 2.7
    b0_tat_bolus <- fixed(0.89) ; label("TAT mRNA baseline, acute (unitless)")  # Table 2 'Enzm0,acute' TAT = 0.89
    b0_tat_cinf <- fixed(1.05) ; label("TAT mRNA baseline, chronic (unitless)")  # Table 2 'Enzm0,chronic' TAT = 1.05
    # aspAT: Model B (saturable stimulation, Eq. 11b)
    kdgr_aspat <- fixed(0.81) ; label("aspAT mRNA loss rate (1/h)")  # Table 2 'kdgr,Enz' ASP-AT = 0.81
    smax_aspat <- fixed(7.5) ; label("aspAT maximum stimulation (1/(fmol/mg))")  # Table 2 'Smax' ASP-AT = 7.5
    sc50_aspat <- fixed(107.4) ; label("aspAT DR(N) for half-maximal stimulation (fmol/mg)")  # Table 2 'SC50' ASP-AT = 107.4
    sf_aspat <- fixed(1.6) ; label("aspAT chronic scaling factor (unitless)")  # Table 2 'SF' ASP-AT = 1.6
    b0_aspat_bolus <- fixed(1.0) ; label("aspAT mRNA baseline, acute (unitless)")  # Table 2 'Enzm0,acute' ASP-AT = 1.0
    b0_aspat_cinf <- fixed(1.02) ; label("aspAT mRNA baseline, chronic (unitless)")  # Table 2 'Enzm0,chronic' ASP-AT = 1.02
    # ASS: Model B
    kdgr_ass <- fixed(0.15) ; label("ASS mRNA loss rate (1/h)")  # Table 2 'kdgr,Enz' ASS = 0.15
    smax_ass <- fixed(1.34) ; label("ASS maximum stimulation (1/(fmol/mg))")  # Table 2 'Smax' ASS = 1.34
    sc50_ass <- fixed(4.1) ; label("ASS DR(N) for half-maximal stimulation (fmol/mg)")  # Table 2 'SC50' ASS = 4.1
    sf_ass <- fixed(1.14) ; label("ASS chronic scaling factor (unitless)")  # Table 2 'SF' ASS = 1.14
    b0_ass_bolus <- fixed(0.93) ; label("ASS mRNA baseline, acute (unitless)")  # Table 2 'Enzm0,acute' ASS = 0.93
    b0_ass_cinf <- fixed(0.97) ; label("ASS mRNA baseline, chronic (unitless)")  # Table 2 'Enzm0,chronic' ASS = 0.97
    # MDH: Model B
    kdgr_mdh <- fixed(0.066) ; label("MDH mRNA loss rate (1/h)")  # Table 2 'kdgr,Enz' MDH = 0.066
    smax_mdh <- fixed(0.95) ; label("MDH maximum stimulation (1/(fmol/mg))")  # Table 2 'Smax' MDH = 0.95
    sc50_mdh <- fixed(14.0) ; label("MDH DR(N) for half-maximal stimulation (fmol/mg)")  # Table 2 'SC50' MDH = 14.0
    sf_mdh <- fixed(1.6) ; label("MDH chronic scaling factor (unitless)")  # Table 2 'SF' MDH = 1.6
    b0_mdh <- fixed(1.0) ; label("MDH mRNA baseline (unitless)")  # Table 2 'Enzm0' MDH = 1.0 (acute and chronic)

    # ===================== Class 2 genes (Table 3), Model C =====================
    # ODC
    ke_odc <- fixed(0.05) ; label("ODC biosignal transduction rate (1/h)")  # Table 3 'ke' ODC = 0.05
    kdgr_odc <- fixed(0.146) ; label("ODC mRNA loss rate (1/h)")  # Table 3 'kdgr,Enz' ODC = 0.146
    s_odc <- fixed(0.06) ; label("ODC linear stimulation constant by DR(N) (1/(fmol/mg))")  # Table 3 'S' ODC = 0.06
    gam_odc <- fixed(13.6) ; label("ODC biosignal amplification (Hill) coefficient (unitless)")  # Table 3 'gamma' ODC = 13.6
    ic50_odc <- fixed(66.1) ; label("ODC biosignal for 50% inhibition of synthesis (fmol/mg)")  # Table 3 'IC50' ODC = 66.1
    sf_odc <- fixed(0.70) ; label("ODC chronic scaling factor (unitless)")  # Table 3 'SF' ODC = 0.70
    b0_odc_bolus <- fixed(1.0) ; label("ODC mRNA baseline, acute (unitless)")  # Table 3 'Enzm0,acute' ODC = 1 (fixed)
    b0_odc_cinf <- fixed(0.99) ; label("ODC mRNA baseline, chronic (unitless)")  # Table 3 'Enzm0,chronic' ODC = 0.99
    # ASL
    ke_asl <- fixed(0.026) ; label("ASL biosignal transduction rate (1/h)")  # Table 3 'ke' ASL = 0.026
    kdgr_asl <- fixed(0.413) ; label("ASL mRNA loss rate (1/h)")  # Table 3 'kdgr,Enz' ASL = 0.413
    s_asl <- fixed(0.009) ; label("ASL linear stimulation constant by DR(N) (1/(fmol/mg))")  # Table 3 'S' ASL = 0.009
    gam_asl <- fixed(3.8) ; label("ASL biosignal amplification (Hill) coefficient (unitless)")  # Table 3 'gamma' ASL = 3.8
    ic50_asl <- fixed(76.0) ; label("ASL biosignal for 50% inhibition of synthesis (fmol/mg)")  # Table 3 'IC50' ASL = 76.0
    sf_asl <- fixed(1.5) ; label("ASL chronic scaling factor (unitless)")  # Table 3 'SF' ASL = 1.5
    b0_asl <- fixed(1.0) ; label("ASL mRNA baseline (unitless)")  # Table 3 'Enzm0' ASL = 1 (fixed, acute and chronic)
    # CEBP-beta
    ke_cebp <- fixed(0.1) ; label("CEBP-beta biosignal transduction rate (1/h)")  # Table 3 'ke' CEBP = 0.1 (fixed)
    kdgr_cebp <- fixed(0.074) ; label("CEBP-beta mRNA loss rate (1/h)")  # Table 3 'kdgr,Enz' CEBP = 0.074
    s_cebp <- fixed(0.04) ; label("CEBP-beta linear stimulation constant by DR(N) (1/(fmol/mg))")  # Table 3 'S' CEBP = 0.04
    gam_cebp <- fixed(5.2) ; label("CEBP-beta biosignal amplification (Hill) coefficient (unitless)")  # Table 3 'gamma' CEBP = 5.2
    ic50_cebp <- fixed(70.4) ; label("CEBP-beta biosignal for 50% inhibition of synthesis (fmol/mg)")  # Table 3 'IC50' CEBP = 70.4
    sf_cebp <- fixed(1.1) ; label("CEBP-beta chronic scaling factor (unitless)")  # Table 3 'SF' CEBP = 1.1
    b0_cebp <- fixed(1.0) ; label("CEBP-beta mRNA baseline (unitless)")  # Table 3 'Enzm0' CEBP = 1 (fixed)

    # ===================== Class 3 genes (Table 4) =====================
    # CPS: Model D (linear biosignal stimulation of production, DR(N) stimulates degradation)
    ke_cps <- fixed(1.01) ; label("CPS biosignal transduction rate (1/h)")  # Table 4 'ke' CPS = 1.01
    kdgr_cps <- fixed(0.039) ; label("CPS mRNA loss rate (1/h)")  # Table 4 'kdgr,Enz' CPS = 0.039
    sbs_cps <- fixed(0.027) ; label("CPS linear stimulation by biosignal (1/(fmol/mg))")  # Table 4 'SBS' CPS = 0.027
    sdrn_cps <- fixed(0.023) ; label("CPS stimulation of degradation by DR(N) (1/(fmol/mg))")  # Table 4 'SDR(N)' CPS = 0.023
    sf_cps <- fixed(3.5) ; label("CPS chronic scaling factor (unitless)")  # Table 4 'SF' CPS = 3.5
    b0_cps <- fixed(1.0) ; label("CPS mRNA baseline (unitless)")  # Table 4 'Enzm0' CPS = 1 (fixed)
    # ALT: Model D
    ke_alt <- fixed(0.034) ; label("ALT biosignal transduction rate (1/h)")  # Table 4 'ke' ALT = 0.034
    kdgr_alt <- fixed(0.521) ; label("ALT mRNA loss rate (1/h)")  # Table 4 'kdgr,Enz' ALT = 0.521
    sbs_alt <- fixed(0.044) ; label("ALT linear stimulation by biosignal (1/(fmol/mg))")  # Table 4 'SBS' ALT = 0.044
    sdrn_alt <- fixed(0.004) ; label("ALT stimulation of degradation by DR(N) (1/(fmol/mg))")  # Table 4 'SDR(N)' ALT = 0.004
    sf_alt <- fixed(3.2) ; label("ALT chronic scaling factor (unitless)")  # Table 4 'SF' ALT = 3.2
    b0_alt <- fixed(1.0) ; label("ALT mRNA baseline (unitless)")  # Table 4 'Enzm0' ALT = 1 (fixed)
    # OTC: Model D
    ke_otc <- fixed(0.064) ; label("OTC biosignal transduction rate (1/h)")  # Table 4 'ke' OTC = 0.064
    kdgr_otc <- fixed(0.04) ; label("OTC mRNA loss rate (1/h)")  # Table 4 'kdgr,Enz' OTC = 0.04
    sbs_otc <- fixed(0.015) ; label("OTC linear stimulation by biosignal (1/(fmol/mg))")  # Table 4 'SBS' OTC = 0.015
    sdrn_otc <- fixed(0.012) ; label("OTC stimulation of degradation by DR(N) (1/(fmol/mg))")  # Table 4 'SDR(N)' OTC = 0.012
    sf_otc <- fixed(1.24) ; label("OTC chronic scaling factor (unitless)")  # Table 4 'SF' OTC = 1.24
    b0_otc_bolus <- fixed(0.81) ; label("OTC mRNA baseline, acute (unitless)")  # Table 4 'Enzm0,acute' OTC = 0.81
    b0_otc_cinf <- fixed(1.16) ; label("OTC mRNA baseline, chronic (unitless)")  # Table 4 'Enzm0,chronic' OTC = 1.16
    # ARG: Model E (saturable biosignal stimulation, DR(N) stimulates degradation)
    ke_arg <- fixed(0.23) ; label("ARG biosignal transduction rate (1/h)")  # Table 4 'ke' ARG = 0.23
    kdgr_arg <- fixed(1.75) ; label("ARG mRNA loss rate (1/h)")  # Table 4 'kdgr,Enz' ARG = 1.75
    smax_arg <- fixed(1.5) ; label("ARG maximum stimulation by biosignal (1/(fmol/mg))")  # Table 4 'Smax' ARG = 1.5
    sc50_arg <- fixed(11.0) ; label("ARG biosignal for half-maximal stimulation (fmol/mg)")  # Table 4 'SC50' ARG = 11.0 (fixed)
    sdrn_arg <- fixed(0.005) ; label("ARG stimulation of degradation by DR(N) (1/(fmol/mg))")  # Table 4 'SDR(N)' ARG = 0.005
    sf_arg <- fixed(1.9) ; label("ARG chronic scaling factor (unitless)")  # Table 4 'SF' ARG = 1.9
    b0_arg <- fixed(1.0) ; label("ARG mRNA baseline (unitless)")  # Table 4 'Enzm0' ARG = 1 (fixed)
    # GDH: Model E
    ke_gdh <- fixed(10.0) ; label("GDH biosignal transduction rate (1/h)")  # Table 4 'ke' GDH = 10 (fixed; interpret with caution)
    kdgr_gdh <- fixed(0.25) ; label("GDH mRNA loss rate (1/h)")  # Table 4 'kdgr,Enz' GDH = 0.25
    smax_gdh <- fixed(2.64) ; label("GDH maximum stimulation by biosignal (1/(fmol/mg))")  # Table 4 'Smax' GDH = 2.64
    sc50_gdh <- fixed(100.0) ; label("GDH biosignal for half-maximal stimulation (fmol/mg)")  # Table 4 'SC50' GDH = 100 (fixed; interpret with caution)
    sdrn_gdh <- fixed(0.008) ; label("GDH stimulation of degradation by DR(N) (1/(fmol/mg))")  # Table 4 'SDR(N)' GDH = 0.008
    sf_gdh <- fixed(2.59) ; label("GDH chronic scaling factor (unitless)")  # Table 4 'SF' GDH = 2.59
    b0_gdh <- fixed(1.0) ; label("GDH mRNA baseline (unitless)")  # Table 4 'Enzm0' GDH = 1 (fixed)

    # ===================== Class 4 genes (Table 5), Model F =====================
    # GR (Class 4A, gene-array measurement; down-regulation, acute + chronic)
    kdgr_grarr <- fixed(0.16) ; label("GR-array mRNA loss rate (1/h)")  # Table 5 'kdgr,GR' GR = 0.16
    ic50_grarr <- fixed(162.8) ; label("DR(N) for half-maximal inhibition of GR-array synthesis (fmol/mg)")  # Table 5 'IC50' GR = 162.8
    sf_grarr <- fixed(1.09) ; label("GR-array chronic scaling factor (unitless)")  # Table 5 'SF' GR = 1.09
    b0_grarr_bolus <- fixed(1.0) ; label("GR-array mRNA baseline, acute (unitless)")  # Table 5 'GRm0,acute' = 1.0 (fixed)
    b0_grarr_cinf <- fixed(1.26) ; label("GR-array mRNA baseline, chronic (unitless)")  # Table 5 'GRm0,chronic' = 1.26
    # CA (Class 4B, acute only)
    kdgr_ca <- fixed(1.39) ; label("CA mRNA loss rate (1/h)")  # Table 5 'kdgr,GR' CA = 1.39
    ic50_ca <- fixed(385.1) ; label("DR(N) for half-maximal inhibition of CA synthesis (fmol/mg)")  # Table 5 'IC50' CA = 385.1
    b0_ca <- fixed(1.0) ; label("CA mRNA baseline (unitless)")  # Table 5 'GRm0,acute' CA = 1 (fixed; acute only)
    # GA (Class 4B, acute only)
    kdgr_ga <- fixed(0.13) ; label("GA mRNA loss rate (1/h)")  # Table 5 'kdgr,GR' GA = 0.13
    ic50_ga <- fixed(14.92) ; label("DR(N) for half-maximal inhibition of GA synthesis (fmol/mg)")  # Table 5 'IC50' GA = 14.92
    b0_ga <- fixed(1.0) ; label("GA mRNA baseline (unitless)")  # Table 5 'GRm0,acute' GA = 1 (fixed; acute only)
  })

  model({
    # ---------------------------------------------------------------
    # Regimen selection (REGIMEN_CONTINF: 0 = acute bolus, 1 = chronic
    # continuous infusion). reg switches the regimen-specific fixed set.
    # ---------------------------------------------------------------
    reg <- REGIMEN_CONTINF
    cl <- cl_bolus * (1 - reg) + cl_cinf * reg
    vc <- vc_bolus * (1 - reg) + vc_cinf * reg
    k12 <- k12_bolus * (1 - reg) + k12_cinf * reg
    k21 <- k21_bolus * (1 - reg) + k21_cinf * reg
    mrna0_gr <- mrna0_gr_bolus * (1 - reg) + mrna0_gr_cinf * reg
    r0 <- r0_bolus * (1 - reg) + r0_cinf * reg

    # Derived receptor synthesis (Eqs 7-8)
    ksyn_grmrna <- kdgr_grmrna * mrna0_gr
    ksyn_gr <- (r0 / mrna0_gr) * kdgr_gr

    # ---------------------------------------------------------------
    # Two-compartment MPL PK (Eqs 1-2). Amounts in mg/kg; free MPL in nM
    # drives receptor binding. cp_nm = (mg/L) * 1e6 / MW (mg/L -> nmol/L).
    # ---------------------------------------------------------------
    Cc <- central / vc
    cp_nm <- Cc * 1e6 / mw
    cmplf <- fu * cp_nm

    d/dt(central) <- k21 * peripheral1 - (k12 + cl / vc) * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ---------------------------------------------------------------
    # Glucocorticoid-receptor dynamics (Eqs 3-6). DR(N) = drn is the
    # common driving force for all gene models.
    # ---------------------------------------------------------------
    d/dt(mrna_gr) <- ksyn_grmrna * (1 - drn / (ic50_grmrna + drn)) - kdgr_grmrna * mrna_gr
    d/dt(r) <- ksyn_gr * mrna_gr + f_receptor_recycled * k_nuclear_recycling * drn - kon * cmplf * r - kdgr_gr * r
    d/dt(dr) <- kon * cmplf * r - k_nuclear_translocation * dr
    d/dt(drn) <- k_nuclear_translocation * dr - k_nuclear_recycling * drn
    mrna_gr(0) <- mrna0_gr
    r(0) <- r0

    # ===================== Class 1 genes =====================
    # TAT: Model A (Eq. 11a) linear stimulation of synthesis by DR(N)
    b0_tat <- b0_tat_bolus * (1 - reg) + b0_tat_cinf * reg
    ksyn_tat <- kdgr_tat * b0_tat
    d/dt(mrna_tat) <- ksyn_tat * (1 + s_tat * drn) - kdgr_tat * mrna_tat
    mrna_tat(0) <- b0_tat

    # aspAT, ASS, MDH: Model B (Eq. 11b) saturable stimulation of synthesis
    b0_aspat <- b0_aspat_bolus * (1 - reg) + b0_aspat_cinf * reg
    ksyn_aspat <- kdgr_aspat * b0_aspat
    d/dt(mrna_aspat) <- ksyn_aspat * (1 + smax_aspat * drn / (sc50_aspat + drn)) - kdgr_aspat * mrna_aspat
    mrna_aspat(0) <- b0_aspat

    b0_ass <- b0_ass_bolus * (1 - reg) + b0_ass_cinf * reg
    ksyn_ass <- kdgr_ass * b0_ass
    d/dt(mrna_ass) <- ksyn_ass * (1 + smax_ass * drn / (sc50_ass + drn)) - kdgr_ass * mrna_ass
    mrna_ass(0) <- b0_ass

    ksyn_mdh <- kdgr_mdh * b0_mdh
    d/dt(mrna_mdh) <- ksyn_mdh * (1 + smax_mdh * drn / (sc50_mdh + drn)) - kdgr_mdh * mrna_mdh
    mrna_mdh(0) <- b0_mdh

    # ===================== Class 2 genes: Model C =====================
    # DR(N) linearly stimulates synthesis; a biosignal derived from DR(N)
    # inhibits synthesis with Hill amplification (Eqs 12-13). BS(0) = 0.
    ksyn_odc <- kdgr_odc * (b0_odc_bolus * (1 - reg) + b0_odc_cinf * reg)
    b0_odc <- b0_odc_bolus * (1 - reg) + b0_odc_cinf * reg
    d/dt(bs_odc) <- ke_odc * (drn - bs_odc)
    d/dt(mrna_odc) <- ksyn_odc * (1 + s_odc * drn) *
      (1 - bs_odc^gam_odc / (ic50_odc^gam_odc + bs_odc^gam_odc)) - kdgr_odc * mrna_odc
    mrna_odc(0) <- b0_odc

    ksyn_asl <- kdgr_asl * b0_asl
    d/dt(bs_asl) <- ke_asl * (drn - bs_asl)
    d/dt(mrna_asl) <- ksyn_asl * (1 + s_asl * drn) *
      (1 - bs_asl^gam_asl / (ic50_asl^gam_asl + bs_asl^gam_asl)) - kdgr_asl * mrna_asl
    mrna_asl(0) <- b0_asl

    ksyn_cebp <- kdgr_cebp * b0_cebp
    d/dt(bs_cebp) <- ke_cebp * (drn - bs_cebp)
    d/dt(mrna_cebp) <- ksyn_cebp * (1 + s_cebp * drn) *
      (1 - bs_cebp^gam_cebp / (ic50_cebp^gam_cebp + bs_cebp^gam_cebp)) - kdgr_cebp * mrna_cebp
    mrna_cebp(0) <- b0_cebp

    # ===================== Class 3 genes: Models D and E =====================
    # Model D (Eq. 14): biosignal linearly stimulates production; DR(N)
    # stimulates degradation. CPS, ALT, OTC.
    ksyn_cps <- kdgr_cps * b0_cps
    d/dt(bs_cps) <- ke_cps * (drn - bs_cps)
    d/dt(mrna_cps) <- ksyn_cps * (1 + sbs_cps * bs_cps) - kdgr_cps * (1 + sdrn_cps * drn) * mrna_cps
    mrna_cps(0) <- b0_cps

    ksyn_alt <- kdgr_alt * b0_alt
    d/dt(bs_alt) <- ke_alt * (drn - bs_alt)
    d/dt(mrna_alt) <- ksyn_alt * (1 + sbs_alt * bs_alt) - kdgr_alt * (1 + sdrn_alt * drn) * mrna_alt
    mrna_alt(0) <- b0_alt

    b0_otc <- b0_otc_bolus * (1 - reg) + b0_otc_cinf * reg
    ksyn_otc <- kdgr_otc * b0_otc
    d/dt(bs_otc) <- ke_otc * (drn - bs_otc)
    d/dt(mrna_otc) <- ksyn_otc * (1 + sbs_otc * bs_otc) - kdgr_otc * (1 + sdrn_otc * drn) * mrna_otc
    mrna_otc(0) <- b0_otc

    # Model E (Eq. 15): biosignal saturably stimulates production; DR(N)
    # stimulates degradation. ARG, GDH.
    ksyn_arg <- kdgr_arg * b0_arg
    d/dt(bs_arg) <- ke_arg * (drn - bs_arg)
    d/dt(mrna_arg) <- ksyn_arg * (1 + smax_arg * bs_arg / (sc50_arg + bs_arg)) -
      kdgr_arg * (1 + sdrn_arg * drn) * mrna_arg
    mrna_arg(0) <- b0_arg

    ksyn_gdh <- kdgr_gdh * b0_gdh
    d/dt(bs_gdh) <- ke_gdh * (drn - bs_gdh)
    d/dt(mrna_gdh) <- ksyn_gdh * (1 + smax_gdh * bs_gdh / (sc50_gdh + bs_gdh)) -
      kdgr_gdh * (1 + sdrn_gdh * drn) * mrna_gdh
    mrna_gdh(0) <- b0_gdh

    # ===================== Class 4 genes: Model F =====================
    # Down-regulation: DR(N) inhibits synthesis (Eq. 16).
    b0_grarr <- b0_grarr_bolus * (1 - reg) + b0_grarr_cinf * reg
    ksyn_grarr <- kdgr_grarr * b0_grarr
    d/dt(mrna_grarr) <- ksyn_grarr * (1 - drn / (ic50_grarr + drn)) - kdgr_grarr * mrna_grarr
    mrna_grarr(0) <- b0_grarr

    # CA and GA (Class 4B) were fit to the acute data only; no chronic
    # baseline and no scaling factor were estimated for them.
    ksyn_ca <- kdgr_ca * b0_ca
    d/dt(mrna_ca) <- ksyn_ca * (1 - drn / (ic50_ca + drn)) - kdgr_ca * mrna_ca
    mrna_ca(0) <- b0_ca

    ksyn_ga <- kdgr_ga * b0_ga
    d/dt(mrna_ga) <- ksyn_ga * (1 - drn / (ic50_ga + drn)) - kdgr_ga * mrna_ga
    mrna_ga(0) <- b0_ga

    # ---------------------------------------------------------------
    # Observed microarray outputs (Eq. 17). The acute signal is the raw
    # normalized mRNA; the chronic signal is mRNA^SF (chip-platform
    # scaling). exponent = 1 if acute (reg = 0), SF if chronic (reg = 1).
    # CA and GA are acute-only (no SF).
    # ---------------------------------------------------------------
    y_tat <- mrna_tat^(1 - reg + reg * sf_tat)
    y_aspat <- mrna_aspat^(1 - reg + reg * sf_aspat)
    y_ass <- mrna_ass^(1 - reg + reg * sf_ass)
    y_mdh <- mrna_mdh^(1 - reg + reg * sf_mdh)
    y_odc <- mrna_odc^(1 - reg + reg * sf_odc)
    y_asl <- mrna_asl^(1 - reg + reg * sf_asl)
    y_cebp <- mrna_cebp^(1 - reg + reg * sf_cebp)
    y_cps <- mrna_cps^(1 - reg + reg * sf_cps)
    y_alt <- mrna_alt^(1 - reg + reg * sf_alt)
    y_otc <- mrna_otc^(1 - reg + reg * sf_otc)
    y_arg <- mrna_arg^(1 - reg + reg * sf_arg)
    y_gdh <- mrna_gdh^(1 - reg + reg * sf_gdh)
    y_grarr <- mrna_grarr^(1 - reg + reg * sf_grarr)
    y_ca <- mrna_ca
    y_ga <- mrna_ga
  })
}
