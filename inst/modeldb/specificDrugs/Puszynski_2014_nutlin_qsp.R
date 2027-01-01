Puszynski_2014_nutlin_qsp <- function() {
  description <- "In vitro (RKO and SJSA-1 human tumour cell lines). QSP. Single-cell p53-Mdm2-PTEN regulatory network under the Mdm2 antagonist Nutlin (Puszynski 2014, main Eqs 1-4 and 6, S1 Text Eqs 1-19): p53, Mdm2 and PTEN transcription and translation, Akt-dependent Mdm2 phosphorylation and nuclear import, Mdm2-p53 complex formation with explicit mono- and bi-ubiquitination of p53 and phospho-p53, the PTEN-PIP3-Akt positive feedback loop, reversible Nutlin binding to the three Mdm2 forms, and linear Nutlin uptake and efflux driven by the free Nutlin concentration in the culture medium (total medium concentration corrected for medium-protein binding by Eq 6). All intracellular states are numbers of molecules per cell. The paper simulates gene activation and deactivation as a stochastic Markov jump process (hybrid Gillespie/ODE algorithm, S2 Text); this deterministic implementation replaces the three discrete gene-copy states with their mean-field ODEs, dG/dt = r_on (n - G) - q_off G, so it reproduces the median time courses of Figs 3-4 but not the per-cell viability fractions of Figs 2 and 6 (500 stochastic cell trajectories with a p53 threshold). The two cell lines differ only in the number of Mdm2 gene copies (2 in RKO, 50 in SJSA-1), selected by CELLLINE_SJSA1. The mouse oral pharmacokinetic layer (Eqs 7-8, S3 Table 3) is not included. Deterministic: no between-cell variability or residual error."
  reference <- "Puszynski K, Gandolfi A, d'Onofrio A. The pharmacodynamics of the p53-Mdm2 targeting drug Nutlin: the role of gene-switching noise. PLoS Comput Biol. 2014;10(12):e1003991. doi:10.1371/journal.pcbi.1003991"
  vignette <- "Puszynski_2014_nutlin"

  units <- list(
    time = "h",
    dosing = "none (the drug enters as the CONC_NUTLIN_UM covariate, the total Nutlin concentration in the culture medium)",
    concentration = "molecules/cell"
  )

  # Every state is a species of the paper's own network (S1 Text variable list)
  # or one of the three mean-field gene-activity states; none is a registered
  # canonical compartment.
  paper_specific_compartments <- c(
    "nutlin_intracellular",
    "p53_mrna",
    "mdm2_mrna",
    "pten_mrna",
    "mdm2_cyto",
    "mdm2_phos_cyto",
    "mdm2_phos_nuc",
    "mdm2_nutlin_cyto",
    "mdm2_phos_nutlin_cyto",
    "mdm2_phos_nutlin_nuc",
    "p53_nuc",
    "p53_phos_nuc",
    "p53_mdm2_nuc",
    "p53_phos_mdm2_nuc",
    "p53_ub1_nuc",
    "p53_ub2_nuc",
    "p53_phos_ub1_nuc",
    "p53_phos_ub2_nuc",
    "p53_ub1_mdm2_nuc",
    "p53_phos_ub1_mdm2_nuc",
    "pten",
    "pip3",
    "akt_phos",
    "gene_p53",
    "gene_mdm2",
    "gene_pten"
  )

  paper_specific_parameters <- c(
    "kon_p53_mdm2",
    "kon_p53phos_mdm2",
    "koff_p53_mdm2",
    "kubiq",
    "kdeg_mdm2",
    "kdeg_pten",
    "kdeg_p53",
    "kdeg_p53phos",
    "kdeg_p53ub1",
    "kdeg_p53ub2",
    "kdeg_mdm2_mrna",
    "kdeg_pten_mrna",
    "kdeg_p53_mrna",
    "pip_total",
    "akt_total",
    "ktx_mdm2",
    "ktx_pten",
    "ktx_p53",
    "ktl_mdm2",
    "ktl_pten",
    "ktl_p53",
    "ngene_pten",
    "ngene_p53",
    "ngene_mdm2_rko",
    "ngene_mdm2_sjsa1",
    "kon_nutlin_mdm2",
    "koff_nutlin_mdm2",
    "kuptake_nutlin",
    "kefflux_nutlin",
    "kdeubiq",
    "kphos_p53",
    "kphos_mdm2",
    "kact_pip3",
    "kact_akt",
    "kdephos_p53",
    "kdephos_mdm2",
    "kdeact_pip3",
    "kdeact_akt",
    "kimport_mdm2",
    "kexport_mdm2",
    "kgene_on0_mdm2",
    "kgene_on0_pten",
    "kgene_on_p53",
    "kgene_on1_mdm2",
    "kgene_on1_pten",
    "kgene_off_mdm2",
    "kgene_off_pten",
    "kgene_off_p53",
    "bmax_medium",
    "kassoc_medium"
  )

  covariateData <- list(
    CONC_NUTLIN_UM = list(
      description = "Total (protein-bound + free) Nutlin concentration in the culture medium, held constant during an in vitro exposure",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Set to 0 before exposure and to the nominal medium concentration from the start of exposure (time-varying, locf). The free medium concentration that drives cell uptake is computed from it by Eq 6 with the medium binding parameters bmax_medium and kassoc_medium. The paper's Figs 3-4 use 1 and 3.5 uM; the dose-response of Fig 2 spans about 0.1-10 uM.",
      source_name = "N_tot (medium)"
    ),
    CELLLINE_SJSA1 = list(
      description = "Cell-line indicator: 1 = SJSA-1 osteosarcoma cells (Mdm2 gene amplified, 50 copies), 0 = RKO colon carcinoma cells (2 Mdm2 gene copies, the reference line)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (RKO)",
      notes = "Selects the number of Mdm2 gene copies n_MDM (S3 Table 1: 2 in RKO, 50 in SJSA-1). All other parameters are shared by the two lines.",
      source_name = "n_MDM"
    )
  )

  compartmentData <- list(
    nutlin_intracellular = list(
      analyte = "Nutlin (free, intracellular)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    p53_mrna = list(analyte = "p53 mRNA", units = "molecules/cell", specimen = "tumor", verified = TRUE),
    mdm2_mrna = list(analyte = "Mdm2 mRNA", units = "molecules/cell", specimen = "tumor", verified = TRUE),
    pten_mrna = list(analyte = "PTEN mRNA", units = "molecules/cell", specimen = "tumor", verified = TRUE),
    mdm2_cyto = list(
      analyte = "Mdm2 (cytoplasmic, unphosphorylated, Nutlin-free)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    mdm2_phos_cyto = list(
      analyte = "phospho-Mdm2 (cytoplasmic, Nutlin-free)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    mdm2_phos_nuc = list(
      analyte = "phospho-Mdm2 (nuclear, Nutlin-free)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    mdm2_nutlin_cyto = list(
      analyte = "Nutlin-Mdm2 complex (cytoplasmic, unphosphorylated)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    mdm2_phos_nutlin_cyto = list(
      analyte = "Nutlin-phospho-Mdm2 complex (cytoplasmic)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    mdm2_phos_nutlin_nuc = list(
      analyte = "Nutlin-phospho-Mdm2 complex (nuclear)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    p53_nuc = list(
      analyte = "p53 dimer (nuclear, unphosphorylated)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    p53_phos_nuc = list(
      analyte = "phospho-p53 dimer (nuclear)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    p53_mdm2_nuc = list(
      analyte = "p53-phospho-Mdm2 complex (nuclear)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    p53_phos_mdm2_nuc = list(
      analyte = "phospho-p53-phospho-Mdm2 complex (nuclear)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    p53_ub1_nuc = list(
      analyte = "mono-ubiquitinated p53 dimer (nuclear)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    p53_ub2_nuc = list(
      analyte = "bi-ubiquitinated p53 dimer (nuclear)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    p53_phos_ub1_nuc = list(
      analyte = "mono-ubiquitinated phospho-p53 dimer (nuclear)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    p53_phos_ub2_nuc = list(
      analyte = "bi-ubiquitinated phospho-p53 dimer (nuclear)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    p53_ub1_mdm2_nuc = list(
      analyte = "mono-ubiquitinated p53-phospho-Mdm2 complex (nuclear)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    p53_phos_ub1_mdm2_nuc = list(
      analyte = "mono-ubiquitinated phospho-p53-phospho-Mdm2 complex (nuclear)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    pten = list(analyte = "PTEN (cytoplasmic)", units = "molecules/cell", specimen = "tumor", verified = TRUE),
    pip3 = list(
      analyte = "PIP3 (active, phosphorylated PIP)",
      units = "molecules/cell",
      specimen = "tumor",
      verified = TRUE
    ),
    akt_phos = list(analyte = "phospho-Akt (active)", units = "molecules/cell", specimen = "tumor", verified = TRUE),
    gene_p53 = list(
      analyte = "active p53 gene copies (mean-field)",
      units = "gene copies/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    gene_mdm2 = list(
      analyte = "active Mdm2 gene copies (mean-field)",
      units = "gene copies/cell",
      specimen = "not applicable",
      verified = TRUE
    ),
    gene_pten = list(
      analyte = "active PTEN gene copies (mean-field)",
      units = "gene copies/cell",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (RKO and SJSA-1 human tumour cell lines)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "Wild-type p53 tumour cell lines: RKO colon carcinoma (Mdm2 not amplified) and SJSA-1 osteosarcoma (Mdm2 gene about 25-fold amplified). The network parameters were set from the literature (S3 Table 1) and by trial-and-error fitting of the stochastic model to the 5-day MTT cell-viability dose-response data of Vassilev et al. 2004 (S3 Table 2); the medium binding parameters were fitted to the unbound-fraction data of Zhang et al. 2011 (S3 Table 3, S3 Fig 1).",
    dose_range = "Constant total Nutlin concentrations in the culture medium of about 0.1-10 uM (Fig 2); time courses at 1 and 3.5 uM (Figs 3-4).",
    cell_line = "RKO, SJSA-1 (HCT116 data were not fitted).",
    notes = "Single-cell systems model; there is no subject-level dataset. A drug-free run-in is needed to reach the homeostatic steady state before exposure (the paper starts Nutlin at t = 48 h, Fig 3). PTEN-null cells (Fig 3 right column) are simulated by setting ktx_pten to 0."
  )

  ini({
    # S3 Table 1 -- literature values (all rates 1/s; second-order rates
    # 1/(molecule s)). Held at the published literature value, so fixed.
    kon_p53_mdm2 <- fixed(8.3e-6); label("p53-Mdm2 association rate ka1 (1/(molecule*s))") # S3 Table 1, ka1
    kon_p53phos_mdm2 <- fixed(8.3e-7); label("Phospho-p53-Mdm2 association rate ka2 (1/(molecule*s))") # S3 Table 1, ka2
    koff_p53_mdm2 <- fixed(2); label("Dissociation rate of p53-Mdm2 complexes kd1 (1/s)") # S3 Table 1, kd1
    kubiq <- fixed(0.08); label("p53 ubiquitination rate ku (1/s)") # S3 Table 1, ku
    kdeg_mdm2 <- fixed(3.85e-4); label("Mdm2 degradation rate d0 (1/s)") # S3 Table 1, d0
    kdeg_pten <- fixed(1.93e-5); label("PTEN degradation rate d1 (1/s)") # S3 Table 1, d1
    kdeg_p53 <- fixed(1.93e-5); label("p53 degradation rate d2 (1/s)") # S3 Table 1, d2
    kdeg_p53phos <- fixed(1.93e-5); label("Phosphorylated p53 degradation rate d3 (1/s)") # S3 Table 1, d3
    kdeg_p53ub1 <- fixed(1.93e-4); label("Single-ubiquitinated p53 degradation rate d4 (1/s)") # S3 Table 1, d4
    kdeg_p53ub2 <- fixed(1.93e-2); label("Double-ubiquitinated p53 effective degradation rate d5 (1/s)") # S3 Table 1, d5
    kdeg_mdm2_mrna <- fixed(6.15e-5); label("Mdm2 transcript degradation rate d6 (1/s)") # S3 Table 1, d6
    kdeg_pten_mrna <- fixed(4.81e-5); label("PTEN transcript degradation rate d7 (1/s)") # S3 Table 1, d7
    kdeg_p53_mrna <- fixed(2.13e-5); label("p53 transcript degradation rate d8 (1/s)") # S3 Table 1, d8
    pip_total <- fixed(8e5); label("Total amount of PIP molecules PIPtot (molecules/cell)") # S3 Table 1, PIPtot
    akt_total <- fixed(3.4e4); label("Total amount of Akt molecules AKTtot (molecules/cell)") # S3 Table 1, AKTtot
    ktx_mdm2 <- fixed(0.1); label("Mdm2 mRNA synthesis rate per active gene copy s0 (1/s)") # S3 Table 1, s0
    ktx_pten <- fixed(0.1); label("PTEN mRNA synthesis rate per active gene copy s1 (1/s)") # S3 Table 1, s1
    ktx_p53 <- fixed(0.1); label("p53 mRNA synthesis rate per active gene copy s2 (1/s)") # S3 Table 1, s2
    ktl_mdm2 <- fixed(0.15); label("Mdm2 translation rate t0 (1/s)") # S3 Table 1, t0
    ktl_pten <- fixed(0.005); label("PTEN translation rate t1 (1/s)") # S3 Table 1, t1
    ktl_p53 <- fixed(0.03); label("p53 translation rate t2 (1/s)") # S3 Table 1, t2
    ngene_pten <- fixed(2); label("Number of PTEN gene copies n_PTEN (count)") # S3 Table 1, n_PTEN (assumed)
    ngene_p53 <- fixed(2); label("Number of p53 gene copies n_p53 (count)") # S3 Table 1, n_p53 (assumed)
    ngene_mdm2_rko <- fixed(2); label("Number of Mdm2 gene copies n_MDM in RKO cells (count)") # S3 Table 1, n_MDM RKO
    ngene_mdm2_sjsa1 <- fixed(50); label("Number of Mdm2 gene copies n_MDM in SJSA-1 cells (count)") # S3 Table 1, n_MDM SJSA-1

    # S3 Table 2 -- values chosen by trial and error to fit the Vassilev 2004
    # dose-response data (all rates 1/s unless stated).
    kon_nutlin_mdm2 <- 6e-5; label("Nutlin-Mdm2 association rate ka3 (1/(molecule*s))") # S3 Table 2, ka3
    koff_nutlin_mdm2 <- 0.2; label("Nutlin-Mdm2 dissociation rate kd3 (1/s)") # S3 Table 2, kd3 = 20e-2
    kuptake_nutlin <- 1.27e8; label("Rate of Nutlin intracellular import i1 (molecules/(s*M))") # S3 Table 2, i1
    kefflux_nutlin <- 5e-3; label("Rate of Nutlin cell export e1 (1/s)") # S3 Table 2, e1
    kdeubiq <- 0.03; label("Deubiquitination rate of ubiquitinated p53 kdu (1/s)") # S3 Table 2, kdu
    kphos_p53 <- 1e-4; label("Nuclear p53 phosphorylation rate a0 (1/s)") # S3 Table 2, a0
    kphos_mdm2 <- 22.5e-8; label("Cytoplasmic Mdm2 phosphorylation rate per phospho-Akt a1 (1/(molecule*s))") # S3 Table 2, a1
    kact_pip3 <- 5e-5; label("Cytoplasmic PIP3 activation rate a2 (1/s)") # S3 Table 2, a2
    kact_akt <- 2e-9; label("Cytoplasmic Akt activation rate per PIP3 a3 (1/(molecule*s))") # S3 Table 2, a3
    kdephos_p53 <- 8e-5; label("Nuclear p53 dephosphorylation rate c0 (1/s)") # S3 Table 2, c0
    kdephos_mdm2 <- 1e-4; label("Cytoplasmic Mdm2 dephosphorylation rate c1 (1/s)") # S3 Table 2, c1
    kdeact_pip3 <- 2e-9; label("Cytoplasmic PIP3 deactivation rate by PTEN c2 (1/(molecule*s))") # S3 Table 2, c2
    kdeact_akt <- 1e-2; label("Cytoplasmic Akt deactivation rate c3 (1/s)") # S3 Table 2, c3
    kimport_mdm2 <- 5e-4; label("Phospho-Mdm2 nuclear import rate i0 (1/s)") # S3 Table 2, i0
    kexport_mdm2 <- 0; label("Phospho-Mdm2 nuclear export rate e0 (1/s)") # S3 Table 2, e0 = 0
    kgene_on0_mdm2 <- 2e-5; label("Spontaneous Mdm2 gene activation rate qa_MDM,0 (1/s)") # S3 Table 2, qa_MDM0
    kgene_on0_pten <- 2e-5; label("Spontaneous PTEN gene activation rate qa_PTEN,0 (1/s)") # S3 Table 2, qa_PTEN0
    kgene_on_p53 <- 3e-5; label("p53 gene activation rate qa_p53,0 (1/s)") # S3 Table 2, qa_p53_0; qa_p53,1 = 0 (main text, Gene-switching stochasticity)
    kgene_on1_mdm2 <- 10e-13; label("p53-driven activation rate of the Mdm2 gene qa_MDM,1 (1/(molecule^2*s))") # S3 Table 2, qa_MDM1
    kgene_on1_pten <- 10e-13; label("p53-driven activation rate of the PTEN gene qa_PTEN,1 (1/(molecule^2*s))") # S3 Table 2, qa_PTEN1
    kgene_off_mdm2 <- 4e-3; label("Mdm2 gene deactivation rate qd_MDM (1/s)") # S3 Table 2, qd_MDM
    kgene_off_pten <- 4e-3; label("PTEN gene deactivation rate qd_PTEN (1/s)") # S3 Table 2, qd_PTEN
    kgene_off_p53 <- 8e-4; label("p53 gene deactivation rate qd_p53 (1/s)") # S3 Table 2, qd_p53

    # S3 Table 3 -- Nutlin binding to culture-medium proteins, fitted to the
    # unbound-fraction data of Zhang 2011 (S3 Fig 1).
    bmax_medium <- 18e-6; label("Concentration of protein binding sites in the culture medium Bmax (M)") # S3 Table 3, Bmax in medium
    kassoc_medium <- 0.3e6; label("Equilibrium association constant of Nutlin for medium proteins Ka (1/M)") # S3 Table 3, Ka in medium
  })

  model({
    # Rate constants are in 1/s (S3 Tables 1-2) and model time is in hours,
    # so every right-hand side below is a per-second rate multiplied by
    # s_per_h.
    s_per_h <- 3600

    # Number of Mdm2 gene copies for the cell line (S3 Table 1)
    ngene_mdm2 <- ngene_mdm2_rko * (1 - CELLLINE_SJSA1) + ngene_mdm2_sjsa1 * CELLLINE_SJSA1

    # Free Nutlin in the medium (main Eq 6), in M, from the total medium
    # concentration (uM -> M).
    nutlin_medium_total <- CONC_NUTLIN_UM * 1e-6
    bterm <- 1 + kassoc_medium * bmax_medium - kassoc_medium * nutlin_medium_total
    nutlin_medium_free <- (-bterm + sqrt(bterm^2 + 4 * kassoc_medium * nutlin_medium_total)) / (2 * kassoc_medium)

    # Mean-field gene activity. The paper's activation propensity per inactive
    # copy is qa_0 + qa_1 * P53pn^2 and deactivation is qd per active copy
    # (main text, Gene-switching stochasticity; S2 Text Eqs 1-6); the ODE
    # below is the expectation of that jump process with the propensity
    # evaluated at the deterministic P53pn.
    ron_mdm2 <- kgene_on0_mdm2 + kgene_on1_mdm2 * p53_phos_nuc^2
    ron_pten <- kgene_on0_pten + kgene_on1_pten * p53_phos_nuc^2
    d/dt(gene_p53) <- s_per_h * (kgene_on_p53 * (ngene_p53 - gene_p53) - kgene_off_p53 * gene_p53)
    d/dt(gene_mdm2) <- s_per_h * (ron_mdm2 * (ngene_mdm2 - gene_mdm2) - kgene_off_mdm2 * gene_mdm2)
    d/dt(gene_pten) <- s_per_h * (ron_pten * (ngene_pten - gene_pten) - kgene_off_pten * gene_pten)

    # Transcripts (S1 Eqs 1, 2, 16)
    d/dt(p53_mrna) <- s_per_h * (ktx_p53 * gene_p53 - kdeg_p53_mrna * p53_mrna)
    d/dt(mdm2_mrna) <- s_per_h * (ktx_mdm2 * gene_mdm2 - kdeg_mdm2_mrna * mdm2_mrna)
    d/dt(pten_mrna) <- s_per_h * (ktx_pten * gene_pten - kdeg_pten_mrna * pten_mrna)

    # Intracellular free Nutlin (main Eq 4)
    d/dt(nutlin_intracellular) <- s_per_h * (kuptake_nutlin * nutlin_medium_free +
      koff_nutlin_mdm2 * (mdm2_nutlin_cyto + mdm2_phos_nutlin_cyto + mdm2_phos_nutlin_nuc) -
      kon_nutlin_mdm2 * nutlin_intracellular * (mdm2_cyto + mdm2_phos_cyto + mdm2_phos_nuc) -
      kefflux_nutlin * nutlin_intracellular)

    # Nutlin-bound (inactive) Mdm2 (main Eqs 1-3)
    d/dt(mdm2_nutlin_cyto) <- s_per_h * (kon_nutlin_mdm2 * mdm2_cyto * nutlin_intracellular +
      kdephos_mdm2 * mdm2_phos_nutlin_cyto - koff_nutlin_mdm2 * mdm2_nutlin_cyto -
      kphos_mdm2 * mdm2_nutlin_cyto * akt_phos - kdeg_mdm2 * mdm2_nutlin_cyto)
    d/dt(mdm2_phos_nutlin_cyto) <- s_per_h * (kon_nutlin_mdm2 * mdm2_phos_cyto * nutlin_intracellular +
      kphos_mdm2 * mdm2_nutlin_cyto * akt_phos + kexport_mdm2 * mdm2_phos_nutlin_nuc -
      koff_nutlin_mdm2 * mdm2_phos_nutlin_cyto - kdephos_mdm2 * mdm2_phos_nutlin_cyto -
      kimport_mdm2 * mdm2_phos_nutlin_cyto - kdeg_mdm2 * mdm2_phos_nutlin_cyto)
    d/dt(mdm2_phos_nutlin_nuc) <- s_per_h * (kon_nutlin_mdm2 * nutlin_intracellular * mdm2_phos_nuc +
      kimport_mdm2 * mdm2_phos_nutlin_cyto - koff_nutlin_mdm2 * mdm2_phos_nutlin_nuc -
      kexport_mdm2 * mdm2_phos_nutlin_nuc - kdeg_mdm2 * mdm2_phos_nutlin_nuc)

    # Nuclear p53 and phospho-p53 (S1 Eqs 3-4)
    d/dt(p53_nuc) <- s_per_h * (ktl_p53 * p53_mrna + kdephos_p53 * p53_phos_nuc -
      kphos_p53 * p53_nuc + koff_p53_mdm2 * p53_mdm2_nuc -
      kon_p53_mdm2 * mdm2_phos_nuc * p53_nuc - kdeg_p53 * p53_nuc + kdeubiq * p53_ub1_nuc)
    d/dt(p53_phos_nuc) <- s_per_h * (kphos_p53 * p53_nuc - kdephos_p53 * p53_phos_nuc -
      kdeg_p53phos * p53_phos_nuc - kon_p53phos_mdm2 * mdm2_phos_nuc * p53_phos_nuc +
      koff_p53_mdm2 * p53_phos_mdm2_nuc + kdeubiq * p53_phos_ub1_nuc)

    # p53-Mdm2 complexes (S1 Eqs 5-8)
    d/dt(p53_mdm2_nuc) <- s_per_h * (kon_p53_mdm2 * mdm2_phos_nuc * p53_nuc -
      (kubiq + koff_p53_mdm2) * p53_mdm2_nuc)
    d/dt(p53_phos_mdm2_nuc) <- s_per_h * (kon_p53phos_mdm2 * mdm2_phos_nuc * p53_phos_nuc -
      (kubiq + koff_p53_mdm2) * p53_phos_mdm2_nuc)
    d/dt(p53_ub1_mdm2_nuc) <- s_per_h * (kon_p53_mdm2 * mdm2_phos_nuc * p53_ub1_nuc -
      (kubiq + koff_p53_mdm2) * p53_ub1_mdm2_nuc)
    d/dt(p53_phos_ub1_mdm2_nuc) <- s_per_h * (kon_p53phos_mdm2 * mdm2_phos_nuc * p53_phos_ub1_nuc -
      (kubiq + koff_p53_mdm2) * p53_phos_ub1_mdm2_nuc)

    # Mono- and bi-ubiquitinated p53 and phospho-p53 (S1 Eqs 9-12)
    d/dt(p53_ub1_nuc) <- s_per_h * (kubiq * p53_mdm2_nuc + koff_p53_mdm2 * p53_ub1_mdm2_nuc +
      kdeubiq * p53_ub2_nuc + kdephos_p53 * p53_phos_ub1_nuc - kphos_p53 * p53_ub1_nuc -
      kon_p53_mdm2 * mdm2_phos_nuc * p53_ub1_nuc - kdeg_p53ub1 * p53_ub1_nuc - kdeubiq * p53_ub1_nuc)
    d/dt(p53_phos_ub1_nuc) <- s_per_h * (kubiq * p53_phos_mdm2_nuc + koff_p53_mdm2 * p53_phos_ub1_mdm2_nuc +
      kdeubiq * p53_phos_ub2_nuc + kphos_p53 * p53_ub1_nuc - kdephos_p53 * p53_phos_ub1_nuc -
      kon_p53phos_mdm2 * mdm2_phos_nuc * p53_phos_ub1_nuc - kdeg_p53ub1 * p53_phos_ub1_nuc -
      kdeubiq * p53_phos_ub1_nuc)
    d/dt(p53_ub2_nuc) <- s_per_h * (kubiq * p53_ub1_mdm2_nuc + kdephos_p53 * p53_phos_ub2_nuc -
      kphos_p53 * p53_ub2_nuc - kdeg_p53ub2 * p53_ub2_nuc - kdeubiq * p53_ub2_nuc)
    d/dt(p53_phos_ub2_nuc) <- s_per_h * (kubiq * p53_phos_ub1_mdm2_nuc + kphos_p53 * p53_ub2_nuc -
      kdephos_p53 * p53_phos_ub2_nuc - kdeg_p53ub2 * p53_phos_ub2_nuc - kdeubiq * p53_phos_ub2_nuc)

    # Nutlin-free Mdm2 (S1 Eqs 13-15)
    d/dt(mdm2_cyto) <- s_per_h * (ktl_mdm2 * mdm2_mrna + kdephos_mdm2 * mdm2_phos_cyto +
      koff_nutlin_mdm2 * mdm2_nutlin_cyto - kphos_mdm2 * mdm2_cyto * akt_phos -
      kdeg_mdm2 * mdm2_cyto - kon_nutlin_mdm2 * mdm2_cyto * nutlin_intracellular)
    d/dt(mdm2_phos_cyto) <- s_per_h * (kphos_mdm2 * mdm2_cyto * akt_phos + kexport_mdm2 * mdm2_phos_nuc +
      koff_nutlin_mdm2 * mdm2_phos_nutlin_cyto - kdephos_mdm2 * mdm2_phos_cyto -
      kimport_mdm2 * mdm2_phos_cyto - kdeg_mdm2 * mdm2_phos_cyto -
      kon_nutlin_mdm2 * mdm2_phos_cyto * nutlin_intracellular)
    d/dt(mdm2_phos_nuc) <- s_per_h * (kimport_mdm2 * mdm2_phos_cyto + koff_nutlin_mdm2 * mdm2_phos_nutlin_nuc -
      kdeg_mdm2 * mdm2_phos_nuc - kexport_mdm2 * mdm2_phos_nuc -
      kon_nutlin_mdm2 * nutlin_intracellular * mdm2_phos_nuc -
      kon_p53_mdm2 * mdm2_phos_nuc * p53_nuc - kon_p53phos_mdm2 * mdm2_phos_nuc * p53_phos_nuc -
      kon_p53_mdm2 * mdm2_phos_nuc * p53_ub1_nuc - kon_p53phos_mdm2 * mdm2_phos_nuc * p53_phos_ub1_nuc +
      (kubiq + koff_p53_mdm2) * (p53_mdm2_nuc + p53_phos_mdm2_nuc + p53_ub1_mdm2_nuc + p53_phos_ub1_mdm2_nuc))

    # PTEN-PIP3-Akt module (S1 Eqs 17-19)
    d/dt(pten) <- s_per_h * (ktl_pten * pten_mrna - kdeg_pten * pten)
    d/dt(pip3) <- s_per_h * (kact_pip3 * (pip_total - pip3) - kdeact_pip3 * pten * pip3)
    d/dt(akt_phos) <- s_per_h * (kact_akt * (akt_total - akt_phos) * pip3 - kdeact_akt * akt_phos)

    # Outputs plotted in the paper (molecules per cell): nuclear phospho-p53
    # P53pn and Nutlin-free nuclear phospho-Mdm2 MDMpn (Fig 3), and total
    # intracellular Nutlin, free plus Mdm2-bound with 1:1 stoichiometry (Fig 4).
    nutlin_intracellular_total <- nutlin_intracellular + mdm2_nutlin_cyto +
      mdm2_phos_nutlin_cyto + mdm2_phos_nutlin_nuc
  })
}
