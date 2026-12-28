Benson_2017_cholesterol_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic ODE model of the mevalonate branch of the mammalian",
    "cholesterol biosynthesis pathway with eight competitive small-molecule",
    "inhibitors (Benson 2017): 14 metabolite states from acetyl-CoA and",
    "acetoacetyl-CoA to trans-squalene (cholesterol synthesis branch) and",
    "geranylgeranyl diphosphate (protein prenylation branch), catalysed by",
    "10 enzymes across 12 reactions. Michaelis-Menten kinetics describe the",
    "upstream steps and presqualene-PP conversion; mass-action kinetics",
    "describe the reactions consuming isopentenyl-PP and producing",
    "geranylgeranyl-PP and presqualene-PP, with first-order/mass-action",
    "competing degradation sinks set at 1/100 of wild-type pathway activity",
    "(Watterson 2013). Deterministic: no IIV or residual error. Default",
    "ini() values represent the untreated wild-type steady state; setting",
    "the eight fixed inhibitor concentrations (inh_*, nM) simulates single-",
    "drug statin (rosuvastatin), pairwise combinations, or the optimized",
    "multi-drug intervention.",
    sep = " "
  )
  reference <- paste(
    "Benson HE, Watterson S, Sharman JL, Mpamhanga CP, Parton A, Southan C,",
    "Harmar AJ, Ghazal P (2017). Is systems pharmacology ready to impact",
    "upon therapy development? A study on the cholesterol biosynthesis",
    "pathway. Br J Pharmacol 174(23):4362-4382. doi:10.1111/bph.14037.",
    "PMCID: PMC5715582.",
    "Reaction topology and kinetic parameters from Tables 1-3, Supporting",
    "Information File S2 (SBML) and BioModels MODEL1506220000; competing-",
    "reaction formulation and enzyme-level basis from Watterson S et al.",
    "(2013) Biochimie 95(3):613-621. doi:10.1016/j.biochi.2012.05.024.",
    "PMCID: PMC3585962.",
    sep = " "
  )
  vignette <- "Benson_2017_cholesterol_qsp"

  # Every ODE state is a biochemical metabolite in the mevalonate pathway
  # (Figure 1, Table 1, and SBML deposit MODEL1506220000); none maps onto a
  # canonical PK compartment role.
  paper_specific_compartments <- c(
    "acoa",
    "aacoa",
    "hmgcoa",
    "mevaldyl_coa",
    "mevalonate",
    "mevalonate_p",
    "mevalonate_pp",
    "ipp",
    "dmapp",
    "gpp",
    "fpp",
    "pspp",
    "squalene",
    "ggpp"
  )

  paper_specific_parameters <- c(
    "bl_aacoa",
    "bl_acoa",
    "bl_dmapp",
    "bl_fpp",
    "bl_ggpp",
    "bl_gpp",
    "bl_hmgcoa",
    "bl_ipp",
    "bl_mevaldyl_coa",
    "bl_mevalonate",
    "bl_mevalonate_p",
    "bl_mevalonate_pp",
    "bl_pspp",
    "bl_squalene",
    "enz_fdft1",
    "enz_fdps",
    "enz_ggps1",
    "enz_hmgcr",
    "enz_hmgcs1",
    "enz_idi1",
    "enz_idi2",
    "enz_mvd",
    "enz_mvk",
    "enz_pmvk",
    "f_comp",
    "inh_bph628",
    "inh_cinnamic",
    "inh_fmvpp",
    "inh_ftdp",
    "inh_l659699",
    "inh_rosuvastatin",
    "inh_zaragozic",
    "inh_zoledronic",
    "j_in",
    "k_ggpp_out",
    "k_squal_out",
    "ki_bph628",
    "ki_cinnamic",
    "ki_fmvpp",
    "ki_ftdp",
    "ki_l659699",
    "ki_rosuvastatin",
    "ki_zaragozic",
    "ki_zoledronic"
  )
  units <- list(
    time = "s",
    dosing = "mmol",
    concentration = "mM"
  )

  covariateData <- list()

  compartmentData <- list(
    acoa = list(analyte = "acetyl-CoA", units = "mM", specimen = "tissue", verified = TRUE),
    aacoa = list(analyte = "acetoacetyl-CoA", units = "mM", specimen = "tissue", verified = TRUE),
    hmgcoa = list(
      analyte = "(S)-3-hydroxy-3-methylglutaryl-CoA",
      units = "mM",
      specimen = "tissue",
      verified = TRUE
    ),
    mevaldyl_coa = list(analyte = "mevaldyl-CoA", units = "mM", specimen = "tissue", verified = TRUE),
    mevalonate = list(analyte = "(R)-mevalonate", units = "mM", specimen = "tissue", verified = TRUE),
    mevalonate_p = list(analyte = "(R)-5-phosphomevalonate", units = "mM", specimen = "tissue", verified = TRUE),
    mevalonate_pp = list(analyte = "(R)-5-diphosphomevalonate", units = "mM", specimen = "tissue", verified = TRUE),
    ipp = list(analyte = "isopentenyl diphosphate", units = "mM", specimen = "tissue", verified = TRUE),
    dmapp = list(analyte = "dimethylallyl diphosphate", units = "mM", specimen = "tissue", verified = TRUE),
    gpp = list(analyte = "geranyl diphosphate", units = "mM", specimen = "tissue", verified = TRUE),
    fpp = list(analyte = "trans,trans-farnesyl diphosphate", units = "mM", specimen = "tissue", verified = TRUE),
    pspp = list(analyte = "presqualene diphosphate", units = "mM", specimen = "tissue", verified = TRUE),
    squalene = list(analyte = "trans-squalene", units = "mM", specimen = "tissue", verified = TRUE),
    ggpp = list(analyte = "geranylgeranyl diphosphate", units = "mM", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human + rat + mouse (curated mammalian enzyme kinetics; murine macrophage enzyme levels)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "Mechanistic cellular pathway model of mammalian cholesterol",
      "biosynthesis (mevalonate arm) for hypercholesterolaemia therapeutic",
      "hypothesis generation; no clinical cohort was fitted.",
      sep = " "
    ),
    dose_range = paste(
      "No drug PK; constant intracellular inhibitor concentrations (nM)",
      "applied via inh_* parameters: wild-type (all 0 nM), single-drug",
      "rosuvastatin (362 nM; IC10-IC90 4.2-442.7 nM), pairwise grids",
      "(Figure S1), and GA-optimized 8-drug combination (Table S3 Solution 1,",
      "total 19.3 nM: L-659,699 0.029447, rosuvastatin 2.600692, farnesyl",
      "thiodiphosphate 0.034037, cinnamic acid 0.001042, 6-fluoromevalonate",
      "5-diphosphate 0.021293, zoledronic acid 9.966505, BPH-628 5.861416,",
      "zaragozic acid A 0.755219 nM).",
      sep = " "
    ),
    notes = paste(
      "Deterministic QSP model assembled from BRENDA, ChEMBL, GtoPdb and",
      "primary enzymology literature across human, mouse and rat wild-type",
      "enzymes (Table 1 and Table 3). Missing Km (0.0351375 mM) and kcat",
      "(6.651575 1/s) values were substituted with the mean of known values.",
      "Normalized enzyme levels (Table 2) derive from murine bone-marrow",
      "macrophage microarray measurements in Watterson et al. (2013).",
      sep = " "
    )
  )

  ini({
    # =========================================================================
    # Every parameter is a curated literature constant (no statistical fit).
    # Time in seconds (s); metabolite Km in mM; inhibitor Ki and concentrations
    # in nM (ratios inh/Ki are dimensionless); normalized enzyme levels are
    # dimensionless Table 2 values matching Figure 2A/2B flux scale (1/s).
    # =========================================================================

    # --- Pathway input flux and terminal product efflux constants ------------
    j_in <- fixed(0.5); label("Constant input flux of acetyl-CoA and acetoacetyl-CoA; inferred from Figure 2A and Figure S1 (1/s)") # Benson 2017 Fig 2A cone 1 (~0.5 s^-1) and Fig S1 rosuvastatin IC10-IC90
    f_comp <- fixed(0.01); label("Competing-reaction rate fraction relative to wild-type pathway activity (fraction)") # Watterson 2013 Sec 2.2 (two orders of magnitude smaller: 1/100)
    k_squal_out <- fixed(1); label("First-order squalene efflux rate constant to cholesterol synthesis; assumed (1/s)") # Watterson 2013 Sec 2.2 (consumed at production rate at SS)
    k_ggpp_out <- fixed(1); label("First-order GGPP efflux rate constant to protein prenylation; assumed (1/s)") # Benson 2017 Fig 1 (consumed at production rate at SS)

    # --- Normalized enzyme levels (Benson 2017 Table 2; Watterson 2013) ------
    enz_hmgcs1 <- fixed(1441); label("Normalized HMGCS1 enzyme level (unitless)") # Benson 2017 Table 2 HMGCS1 = 1441
    enz_hmgcr <- fixed(258); label("Normalized HMGCR enzyme level (unitless)") # Benson 2017 Table 2 HMGCR = 258
    enz_mvk <- fixed(76); label("Normalized MVK enzyme level (unitless)") # Benson 2017 Table 2 MVK = 76
    enz_pmvk <- fixed(874); label("Normalized PMVK enzyme level (unitless)") # Benson 2017 Table 2 PMVK = 874
    enz_mvd <- fixed(111); label("Normalized MVD enzyme level (unitless)") # Benson 2017 Table 2 MVD = 111
    enz_idi1 <- fixed(2707); label("Normalized IDI1 enzyme level (unitless)") # Benson 2017 Table 2 IDI1 = 2707
    enz_idi2 <- fixed(2707); label("Normalized IDI2 enzyme level; assumed equal to paralogue IDI1 (unitless)") # Table 2 reports '-'; set to IDI1 = 2707 (present in SBML re10; matches Fig 2B WT off-target flux 1.09e-6 s^-1)
    enz_fdps <- fixed(7029); label("Normalized FDPS enzyme level (unitless)") # Benson 2017 Table 2 FDPS = 7029
    enz_ggps1 <- fixed(86); label("Normalized GGPS1 enzyme level (unitless)") # Benson 2017 Table 2 GGPS1 = 86
    enz_fdft1 <- fixed(3425); label("Normalized FDFT1 enzyme level (unitless)") # Benson 2017 Table 2 FDFT1 = 3425

    # --- Turnover numbers kcat (1/s; Benson 2017 Table 1 & MODEL1506220000) --
    # Substituted mean kcat = (21.9 + 4.5 + 0.204 + 0.0023) / 4 = 6.651575 1/s
    # (rounded to 6.65 in SBML File S2 / MODEL1506220000).
    kcat_hmgcs1 <- fixed(6.651575); label("HMGCS1 turnover number, substituted mean (1/s)") # Table 1 row HMGCS1 = 6.651575; SBML kc1 = 6.65
    kcat_hmgcr <- fixed(0.0023); label("HMGCR turnover number for both reduction steps (1/s)") # Table 1 row HMGCR substituted mean = 0.0023; SBML kc2 = kc3 = 0.0023
    kcat_mvk <- fixed(21.9); label("MVK turnover number (1/s)") # Table 1 row MVK = 21.9 (PMID 18302342); SBML kc4 = 21.9
    kcat_pmvk <- fixed(6.651575); label("PMVK turnover number, substituted mean (1/s)") # Table 1 row PMVK = 6.651575; SBML kc5 = 6.65
    kcat_mvd <- fixed(4.5); label("MVD turnover number (1/s)") # Table 1 row MVD = 4.5 (PMID 18823933); SBML kc6 = 4.5
    kcat_idi <- fixed(6.651575); label("IDI1 and IDI2 turnover number, substituted mean (1/s)") # Table 1 row IDI1/IDI2 = 6.651575; SBML kc7 = kc8 = 6.65
    kcat_fdps <- fixed(6.651575); label("FDPS turnover number for GPP and FPP synthesis, substituted mean (1/s)") # Table 1 row FDPS = 6.651575; SBML kc9 = kc11 = 6.65
    kcat_ggps1_fpp <- fixed(6.651575); label("GGPS1 turnover number for GPP and FPP synthesis, substituted mean (1/s)") # Table 1 rows GGPS1 EC 2.5.1.1/2.5.1.10 = 6.651575; SBML kc10 = kc12 = 6.65
    kcat_ggps1_ggpp <- fixed(0.204); label("GGPS1 turnover number for GGPP synthesis (1/s)") # Table 1 row GGPS1 EC 2.5.1.29 = 0.204 (PMID 16698791); SBML kc13 = 0.204
    kcat_fdft1 <- fixed(6.651575); label("FDFT1 turnover number for presqualene-PP and squalene synthesis, substituted mean (1/s)") # Table 1 row FDFT1 = 6.651575; SBML kc14 = kc15 = 6.65

    # --- Michaelis constants Km (mM; Benson 2017 Table 1 & MODEL1506220000) --
    # Substituted mean Km = 0.0351375 mM (rounded to 0.0351 in SBML).
    km_hmgcs1 <- fixed(0.0785); label("HMGCS1 Michaelis constant for acetyl-CoA and acetoacetyl-CoA (mM)") # Table 1 row HMGCS1 Mean Km = 0.0785; SBML km11 = km12 = 0.0785
    km_hmgcr <- fixed(0.0765); label("HMGCR Michaelis constant for HMG-CoA and mevaldyl-CoA (mM)") # Table 1 row HMGCR Mean Km = 0.0765; SBML km2 = km3 = 0.0765
    km_mvk <- fixed(0.0337); label("MVK Michaelis constant for mevalonate (mM)") # Table 1 row MVK Mean Km = 0.0337; SBML km4 = 0.0337
    km_pmvk <- fixed(0.034); label("PMVK Michaelis constant for mevalonate-P (mM)") # Table 1 row PMVK Mean Km = 0.034; SBML km5 = 0.034
    km_mvd <- fixed(0.0262); label("MVD Michaelis constant for mevalonate-PP (mM)") # Table 1 row MVD Mean Km = 0.0262; SBML km6 = 0.0262
    km_idi <- fixed(0.0279); label("IDI1 and IDI2 Michaelis constant for isopentenyl-PP (mM)") # Table 1 row IDI1/IDI2 Mean Km = 0.0279; SBML km7 = km8 = 0.0279
    km_fdps <- fixed(0.0351375); label("FDPS and GGPS1 Michaelis constant for GPP and FPP synthesis, substituted mean (mM)") # Table 1 rows FDPS/GGPS1 = 0.0351375; SBML km9 = km10 = km11 = km12 = 0.0351
    km_ggps1_ggpp <- fixed(0.0027); label("GGPS1 Michaelis constant for FPP and IPP in GGPP synthesis (mM)") # Table 1 row GGPS1 EC 2.5.1.29 Mean Km = 0.0027; SBML km13 = km14 = 0.0027
    km_fdft1 <- fixed(0.0016); label("FDFT1 Michaelis constant for FPP and presqualene-PP (mM)") # Table 1 row FDFT1 Mean Km = 0.0016; SBML km14 = km15 = 0.0016

    # --- Competitive inhibition constants Ki (nM; Table 3 & MODEL1506220000) -
    ki_l659699 <- fixed(53.7); label("L-659,699 inhibition constant on HMGCS1 (nM)") # Table 3 HMGCS1 L-659,699 Ki = 53.7 nM (PMID 7913309); MODEL1506220000 ki14 = 53.7
    ki_rosuvastatin <- fixed(2.3); label("Rosuvastatin inhibition constant on HMGCR (nM)") # Table 3 HMGCR Rosuvastatin Ki = 2.3 nM (PMID 16128575, pH 6.8, 37C); MODEL1506220000 ki15 = ki16 = 2.3
    ki_ftdp <- fixed(29); label("Farnesyl thiodiphosphate inhibition constant on MVK (nM)") # Table 3 MVK Ki = 29 nM (PMID 14679225); MODEL1506220000 ki7 = 29
    ki_cinnamic <- fixed(2480000); label("Cinnamic acid inhibition constant on PMVK (nM)") # Table 3 PMVK Ki = 2480000 nM (PMID 226078); MODEL1506220000 ki8 = 2480000
    ki_fmvpp <- fixed(62); label("6-Fluoromevalonate 5-diphosphate inhibition constant on MVD (nM)") # Table 3 MVD Ki = 62 nM (PMID 18823933); MODEL1506220000 ki9 = 62
    ki_zoledronic <- fixed(0.07); label("Zoledronic acid inhibition constant on FDPS (nM)") # Table 3 FDPS Ki = 0.07 nM (PMID 18327899); MODEL1506220000 ki11 = ki12 = 0.07
    ki_bph628 <- fixed(20); label("BPH-628 inhibition constant on GGPS1 (nM)") # Table 3 GGPS1 Ki = 20 nM (PMID 17535895); MODEL1506220000 ki11b = ki12b = ki13 = 20
    ki_zaragozic <- fixed(0.25); label("Zaragozic acid A inhibition constant on FDFT1 (nM)") # Table 3 FDFT1 Ki = 0.25 nM (PMID 7864626); MODEL1506220000 ki17 = ki18 = 0.25

    # --- Inhibitor concentrations (nM; default 0 = untreated wild-type) ------
    # Override to simulate single-drug rosuvastatin (362 nM), pairwise grids
    # (Figure S1), or the GA-optimized multi-drug regimen (Table S3 Solution 1).
    inh_l659699 <- fixed(0); label("L-659,699 concentration (nM)") # Wild-type default 0 nM; Table S3 Sol 1 = 0.029447 nM
    inh_rosuvastatin <- fixed(0); label("Rosuvastatin concentration (nM)") # Wild-type default 0 nM; single-drug = 362 nM; Table S3 Sol 1 = 2.600692 nM
    inh_ftdp <- fixed(0); label("Farnesyl thiodiphosphate concentration (nM)") # Wild-type default 0 nM; Table S3 Sol 1 = 0.034037 nM
    inh_cinnamic <- fixed(0); label("Cinnamic acid concentration (nM)") # Wild-type default 0 nM; Table S3 Sol 1 = 0.001042 nM
    inh_fmvpp <- fixed(0); label("6-Fluoromevalonate 5-diphosphate concentration (nM)") # Wild-type default 0 nM; Table S3 Sol 1 = 0.021293 nM
    inh_zoledronic <- fixed(0); label("Zoledronic acid concentration (nM)") # Wild-type default 0 nM; Table S3 Sol 1 = 9.966505 nM
    inh_bph628 <- fixed(0); label("BPH-628 concentration (nM)") # Wild-type default 0 nM; Table S3 Sol 1 = 5.861416 nM
    inh_zaragozic <- fixed(0); label("Zaragozic acid A concentration (nM)") # Wild-type default 0 nM; Table S3 Sol 1 = 0.755219 nM

    # --- Wild-type steady-state initial concentrations (mM) ------------------
    # Exact untreated equilibrium of the ODE system for default parameters.
    bl_acoa <- fixed(0.000568199297808); label("Wild-type steady-state acetyl-CoA concentration (mM)") # Derived from exact untreated SS of ODEs
    bl_aacoa <- fixed(0.000568199297808); label("Wild-type steady-state acetoacetyl-CoA concentration (mM)") # Derived from exact untreated SS of ODEs
    bl_hmgcoa <- fixed(0.297199053199); label("Wild-type steady-state HMG-CoA concentration (mM)") # Derived from exact untreated SS of ODEs
    bl_mevaldyl_coa <- fixed(0.246395516833); label("Wild-type steady-state mevaldyl-CoA concentration (mM)") # Derived from exact untreated SS of ODEs
    bl_mevalonate <- fixed(9.07998201769e-06); label("Wild-type steady-state mevalonate concentration (mM)") # Derived from exact untreated SS of ODEs
    bl_mevalonate_p <- fixed(2.59627234787e-06); label("Wild-type steady-state mevalonate-P concentration (mM)") # Derived from exact untreated SS of ODEs
    bl_mevalonate_pp <- fixed(2.30726255894e-05); label("Wild-type steady-state mevalonate-PP concentration (mM)") # Derived from exact untreated SS of ODEs
    bl_ipp <- fixed(1.13494215291e-07); label("Wild-type steady-state isopentenyl-PP concentration (mM)") # Derived from exact untreated SS of ODEs
    bl_dmapp <- fixed(0.0333395310799); label("Wild-type steady-state dimethylallyl-PP concentration (mM)") # Derived from exact untreated SS of ODEs
    bl_gpp <- fixed(0.0330094367128); label("Wild-type steady-state geranyl-PP concentration (mM)") # Derived from exact untreated SS of ODEs
    bl_fpp <- fixed(3.99714470129e-06); label("Wild-type steady-state farnesyl-PP concentration (mM)") # Derived from exact untreated SS of ODEs
    bl_pspp <- fixed(9.88692049114e-09); label("Wild-type steady-state presqualene-PP concentration (mM)") # Derived from exact untreated SS of ODEs
    bl_squalene <- fixed(0.14077432173); label("Wild-type steady-state squalene concentration (mM)") # Derived from exact untreated SS of ODEs (v_squal / k_squal_out)
    bl_ggpp <- fixed(1.0917537374e-06); label("Wild-type steady-state geranylgeranyl-PP concentration (mM)") # Derived from exact untreated SS of ODEs (v_ggpp / k_ggpp_out)
  })

  model({
    # =========================================================================
    # 1. Competitive inhibition factors (1 + [I]/Ki; MODEL1506220000)
    # =========================================================================
    alpha_hmgcs1 <- 1 + inh_l659699 / ki_l659699
    alpha_hmgcr <- 1 + inh_rosuvastatin / ki_rosuvastatin
    alpha_mvk <- 1 + inh_ftdp / ki_ftdp
    alpha_pmvk <- 1 + inh_cinnamic / ki_cinnamic
    alpha_mvd <- 1 + inh_fmvpp / ki_fmvpp
    alpha_fdps <- 1 + inh_zoledronic / ki_zoledronic
    alpha_ggps1 <- 1 + inh_bph628 / ki_bph628
    alpha_fdft1 <- 1 + inh_zaragozic / ki_zaragozic

    # =========================================================================
    # 2. Main pathway reaction fluxes (1/s; Benson 2017 Methods & MODEL1506220000)
    #    Michaelis-Menten for re14, re15, re16, re7, re8, re9, re18;
    #    mass-action (low-substrate MM limit) for reactions consuming IPP or
    #    producing GGPP or presqualene-PP (re10, re11, re12, re13, re17).
    # =========================================================================
    # re14: acetyl-CoA + acetoacetyl-CoA -> HMG-CoA (HMGCS1)
    v_hmgcs1 <- (kcat_hmgcs1 * enz_hmgcs1 * acoa * aacoa) /
      ((km_hmgcs1 * alpha_hmgcs1 + aacoa) * (km_hmgcs1 * alpha_hmgcs1 + acoa))

    # re15: HMG-CoA -> mevaldyl-CoA (HMGCR step 1)
    v_hmgcr1 <- (kcat_hmgcr * enz_hmgcr * hmgcoa) /
      (km_hmgcr * alpha_hmgcr + hmgcoa)

    # re16: mevaldyl-CoA -> mevalonate (HMGCR step 2)
    v_hmgcr2 <- (kcat_hmgcr * enz_hmgcr * mevaldyl_coa) /
      (km_hmgcr * alpha_hmgcr + mevaldyl_coa)

    # re7: mevalonate -> mevalonate-P (MVK)
    v_mvk <- (kcat_mvk * enz_mvk * mevalonate) /
      (km_mvk * alpha_mvk + mevalonate)

    # re8: mevalonate-P -> mevalonate-PP (PMVK)
    v_pmvk <- (kcat_pmvk * enz_pmvk * mevalonate_p) /
      (km_pmvk * alpha_pmvk + mevalonate_p)

    # re9: mevalonate-PP -> isopentenyl-PP (MVD)
    v_mvd <- (kcat_mvd * enz_mvd * mevalonate_pp) /
      (km_mvd * alpha_mvd + mevalonate_pp)

    # re10: isopentenyl-PP -> dimethylallyl-PP (IDI1 + IDI2, mass action)
    k_idi_wt <- kcat_idi * (enz_idi1 + enz_idi2) / km_idi
    v_idi <- k_idi_wt * ipp

    # re11: dimethylallyl-PP + isopentenyl-PP -> geranyl-PP (FDPS + GGPS1, mass action)
    k_fdps_gpp_wt <- (kcat_fdps * enz_fdps + kcat_ggps1_fpp * enz_ggps1) / (km_fdps * km_fdps)
    k_fdps_gpp <- (kcat_fdps * enz_fdps / (alpha_fdps * alpha_fdps) +
      kcat_ggps1_fpp * enz_ggps1 / (alpha_ggps1 * alpha_ggps1)) / (km_fdps * km_fdps)
    v_gpp <- k_fdps_gpp * ipp * dmapp

    # re12: geranyl-PP + isopentenyl-PP -> farnesyl-PP (FDPS + GGPS1, mass action)
    v_fpp <- k_fdps_gpp * ipp * gpp

    # re13: farnesyl-PP + isopentenyl-PP -> geranylgeranyl-PP (GGPS1, mass action)
    k_ggpp_wt <- kcat_ggps1_ggpp * enz_ggps1 / (km_ggps1_ggpp * km_ggps1_ggpp)
    k_ggpp <- k_ggpp_wt / (alpha_ggps1 * alpha_ggps1)
    v_ggpp <- k_ggpp * ipp * fpp

    # re17: farnesyl-PP -> presqualene-PP (FDFT1 step 1, mass action; 1:1 per SBML)
    k_pspp_wt <- kcat_fdft1 * enz_fdft1 / (km_fdft1 * km_fdft1)
    k_pspp <- k_pspp_wt / (alpha_fdft1 * alpha_fdft1)
    v_pspp <- k_pspp * fpp * fpp

    # re18: presqualene-PP -> squalene (FDFT1 step 2, Michaelis-Menten)
    v_squal <- (kcat_fdft1 * enz_fdft1 * pspp) /
      (km_fdft1 * alpha_fdft1 + pspp)

    # =========================================================================
    # 3. Competing degradation/side-pathway fluxes (Watterson 2013 Sec 2.2)
    #    Each competing rate constant equals f_comp (= 1/100) times the
    #    wild-type low-substrate mass-action rate constant of the main step.
    # =========================================================================
    vc_hmgcs1 <- f_comp * (kcat_hmgcs1 * enz_hmgcs1 / (km_hmgcs1 * km_hmgcs1)) * acoa * aacoa
    vc_hmgcr1 <- f_comp * (kcat_hmgcr * enz_hmgcr / km_hmgcr) * hmgcoa
    vc_hmgcr2 <- f_comp * (kcat_hmgcr * enz_hmgcr / km_hmgcr) * mevaldyl_coa
    vc_mvk <- f_comp * (kcat_mvk * enz_mvk / km_mvk) * mevalonate
    vc_pmvk <- f_comp * (kcat_pmvk * enz_pmvk / km_pmvk) * mevalonate_p
    vc_mvd <- f_comp * (kcat_mvd * enz_mvd / km_mvd) * mevalonate_pp
    vc_idi <- f_comp * k_idi_wt * ipp
    vc_gpp <- f_comp * k_fdps_gpp_wt * ipp * dmapp
    vc_fpp <- f_comp * k_fdps_gpp_wt * ipp * gpp
    vc_pspp <- f_comp * k_pspp_wt * fpp * fpp
    vc_squal <- f_comp * (kcat_fdft1 * enz_fdft1 / km_fdft1) * pspp

    # Terminal branch effluxes (equal to production at steady state)
    v_chol <- k_squal_out * squalene
    v_prenyl <- k_ggpp_out * ggpp

    # =========================================================================
    # 4. Mass-balance ODEs (14 metabolite states)
    # =========================================================================
    d/dt(acoa) <- j_in - v_hmgcs1 - vc_hmgcs1
    d/dt(aacoa) <- j_in - v_hmgcs1 - vc_hmgcs1
    d/dt(hmgcoa) <- v_hmgcs1 - v_hmgcr1 - vc_hmgcr1
    d/dt(mevaldyl_coa) <- v_hmgcr1 - v_hmgcr2 - vc_hmgcr2
    d/dt(mevalonate) <- v_hmgcr2 - v_mvk - vc_mvk
    d/dt(mevalonate_p) <- v_mvk - v_pmvk - vc_pmvk
    d/dt(mevalonate_pp) <- v_pmvk - v_mvd - vc_mvd
    d/dt(ipp) <- v_mvd - v_idi - vc_idi - v_gpp - vc_gpp - v_fpp - vc_fpp - v_ggpp
    d/dt(dmapp) <- v_idi - v_gpp - vc_gpp
    d/dt(gpp) <- v_gpp - v_fpp - vc_fpp
    d/dt(fpp) <- v_fpp - v_pspp - vc_pspp - v_ggpp
    d/dt(pspp) <- v_pspp - v_squal - vc_squal
    d/dt(squalene) <- v_squal - v_chol
    d/dt(ggpp) <- v_ggpp - v_prenyl

    # Initial conditions (wild-type steady state)
    acoa(0) <- bl_acoa
    aacoa(0) <- bl_aacoa
    hmgcoa(0) <- bl_hmgcoa
    mevaldyl_coa(0) <- bl_mevaldyl_coa
    mevalonate(0) <- bl_mevalonate
    mevalonate_p(0) <- bl_mevalonate_p
    mevalonate_pp(0) <- bl_mevalonate_pp
    ipp(0) <- bl_ipp
    dmapp(0) <- bl_dmapp
    gpp(0) <- bl_gpp
    fpp(0) <- bl_fpp
    pspp(0) <- bl_pspp
    squalene(0) <- bl_squalene
    ggpp(0) <- bl_ggpp

    # =========================================================================
    # 5. Primary flux outputs (Figure 2A and Figure 2B)
    # =========================================================================
    flux_cholesterol <- v_squal
    flux_prenylation <- v_ggpp
  })
}
