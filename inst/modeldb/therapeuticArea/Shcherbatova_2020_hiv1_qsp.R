Shcherbatova_2020_hiv1_qsp <- function() {
  description <- "QSP (intracellular virology). Shcherbatova 2020 deterministic high-resolution model of the HIV-1 replication cycle in a single productively infected activated CD4+ T cell: entry, reverse transcription, integration, Tat/Rev-regulated transcription with nucleocytoplasmic mRNA export, translation, assembly, budding and maturation across 24 ODE states, calibrated from literature kinetics. No IIV or residual error (deterministic simulation); seeded by an initial free-virion count (Vfree(0)=4), not a dose."
  reference <- paste(
    "Shcherbatova O, Grebennikov D, Sazonov I, Meyerhans A, Bocharov G.",
    "Modeling of the HIV-1 Life Cycle in Productively Infected Cells to",
    "Predict Novel Therapeutic Targets. Pathogens. 2020;9(4):255.",
    "doi:10.3390/pathogens9040255. PMID:32244421; PMCID:PMC7238236.",
    "Equations 1-26 from Results section 2.1; parameter values from Table 1.",
    sep = " "
  )
  vignette <- "Shcherbatova_2020_hiv1_qsp"

  # The 24 ODE states are paper-mechanistic intracellular / virion species
  # named after Shcherbatova 2020 equations 1-26; cumVmat is a bookkeeping
  # state integrating Vmat to reproduce the paper's functional J = int_0^T Vmat dt.
  paper_specific_compartments <- c(
    "V_unbound",
    "V_bound",
    "RNAcor",
    "DNAcor",
    "DNAnuc",
    "DNAint",
    "mRNAg",
    "mRNAss",
    "mRNAds",
    "mRNAcg",
    "mRNAcss",
    "mRNAcds",
    "PTat",
    "PRev",
    "PGagPol",
    "PGag",
    "Pgp160",
    "PmemGagPol",
    "PmemGag",
    "Pmemgp160",
    "RNAmem",
    "Vprevirion",
    "Vbud",
    "Vmat",
    "cumVmat"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. These are molecule / virion counts for a single cell;
  # none is a sampled clinical specimen, so specimen = "not applicable"
  # (the controlled-vocabulary category for mechanistic / bookkeeping states).
  compartmentData <- list(
    V_unbound = list(
      analyte = "HIV-1 free virion (extracellular)",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    V_bound = list(
      analyte = "HIV-1 virion bound to CD4 and co-receptor",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    RNAcor = list(
      analyte = "HIV-1 genomic RNA in cytoplasm",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    DNAcor = list(
      analyte = "HIV-1 proviral DNA in cytoplasm",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    DNAnuc = list(
      analyte = "HIV-1 proviral DNA in nucleus",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    DNAint = list(
      analyte = "HIV-1 integrated proviral DNA",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    mRNAg = list(
      analyte = "HIV-1 full-length (genomic) mRNA in nucleus",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    mRNAss = list(
      analyte = "HIV-1 singly spliced mRNA in nucleus",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    mRNAds = list(
      analyte = "HIV-1 doubly spliced mRNA in nucleus",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    mRNAcg = list(
      analyte = "HIV-1 full-length mRNA in cytoplasm",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    mRNAcss = list(
      analyte = "HIV-1 singly spliced mRNA in cytoplasm",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    mRNAcds = list(
      analyte = "HIV-1 doubly spliced mRNA in cytoplasm",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    PTat = list(analyte = "HIV-1 Tat protein", units = "molecules", specimen = "not applicable", verified = TRUE),
    PRev = list(analyte = "HIV-1 Rev protein", units = "molecules", specimen = "not applicable", verified = TRUE),
    PGagPol = list(
      analyte = "HIV-1 Gag-Pol protein",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    PGag = list(analyte = "HIV-1 Gag protein", units = "molecules", specimen = "not applicable", verified = TRUE),
    Pgp160 = list(
      analyte = "HIV-1 gp160 (Env) protein",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    PmemGagPol = list(
      analyte = "HIV-1 membrane-anchored Gag-Pol protein",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    PmemGag = list(
      analyte = "HIV-1 membrane-anchored Gag protein",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    Pmemgp160 = list(
      analyte = "HIV-1 membrane-anchored gp160 protein",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    RNAmem = list(
      analyte = "HIV-1 genomic RNA at the plasma membrane",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    Vprevirion = list(
      analyte = "HIV-1 pre-virion complex at the membrane",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    Vbud = list(
      analyte = "HIV-1 budded immature virion",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    Vmat = list(
      analyte = "HIV-1 mature (infectious) virion",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    cumVmat = list(
      analyte = "Cumulative time-integral of mature virions (functional J)",
      units = "virions*h",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro / intracellular (activated CD4+ T cell)",
    n_subjects = 0,
    n_studies = 0,
    disease_state = "HIV-1 infection, single productively infected activated CD4+ T cell",
    dose_range = "No dose; seeded by Vfree(0) = 4 infectious virions (Results 2.2). Replication cycle followed over ~36 h cell life span.",
    regions = "n/a (no clinical trial)",
    notes = "Deterministic mechanistic QSP; no IIV, no residual error. Parameters calibrated from the kinetics literature (Results 2.2, Table 1 refs). Over T = 36 h the calibrated model releases J = int_0^T Vmat dt = 1811 virions for Vfree(0) = 4 (Results, Sensitivity Analysis)."
  )

  paper_specific_parameters <- c(
    "k_v_unbound_v_bound",
    "d_bound",
    "kfuse",
    "k_RNAcor_DNAcor",
    "dRNAcor",
    "dDNAcor",
    "k_DNAcor_DNAnuc",
    "dDNAnuc",
    "dDNAint",
    "TRcell",
    "TRTat",
    "thetaTat",
    "thetaRev",
    "ktpRNA",
    "keRNAg",
    "keRNAss",
    "keRNAds",
    "kssRNAg",
    "kdsRNAss",
    "dRNAg",
    "dRNAss",
    "dRNAds",
    "fgGagPol",
    "fgGag",
    "fssgp160",
    "fdsTat",
    "fdsRev",
    "dpTat",
    "dpRev",
    "dpGagPol",
    "dpGag",
    "dpgp160",
    "ktpGagPol",
    "ktpGag",
    "ktpgp160",
    "dmemGagPol",
    "dmemGag",
    "dmemgp160",
    "kcomb",
    "n_rna_per_virion",
    "n_gag_per_virion",
    "NGagPol",
    "Ngp160",
    "dcomb",
    "k_Vprevirion_Vbud",
    "V0_unbound",
    "kmat_virion",
    "k_DNAnuc_DNAint"
  )

  ini({
    # === All parameters fixed (deterministic QSP, literature-calibrated; Table 1) ===

    # Entry (Eqs 1-2)
    k_v_unbound_v_bound <- fixed(3.1); label("Rate of virion binding to CD4+ T cell membrane (1/h)") # Table 1 (range 2.1-6.0)
    kel_virus <- fixed(0.38); label("Clearance rate of free and mature virions (1/h)") # Table 1 'd' (range 0.38-1.5)
    d_bound <- fixed(0.0008); label("Degradation rate of bound virions (1/h)") # Table 1 (range 4.8e-4-1.9e-3)
    kfuse <- fixed(0.7); label("Rate of virion fusion with the cell (1/h)") # Table 1 (range 0.42-2.2)

    # Reverse transcription (Eqs 3-4)
    k_RNAcor_DNAcor <- fixed(0.43); label("Reverse transcription rate (1/h)") # Table 1 (range 0.43-1.02)
    dRNAcor <- fixed(0.21); label("Degradation rate of genomic RNA in cytoplasm (1/h)") # Table 1
    dDNAcor <- fixed(0.03); label("Degradation rate of proviral DNA in cytoplasm (1/h)") # Table 1 (range 0.016-0.2)

    # Integration (Eqs 5-6)
    k_DNAcor_DNAnuc <- fixed(0.12); label("Transport rate of DNA from cytoplasm to nucleus (1/h)") # Table 1
    dDNAnuc <- fixed(0.001); label("Degradation rate of DNA in nucleus (1/h)") # Table 1
    k_DNAnuc_DNAint <- fixed(0.14); label("Integration rate of proviral DNA into chromosome (1/h)") # Table 1 (range 0.07-10)
    dDNAint <- fixed(0.00002); label("Degradation rate of integrated DNA (1/h)") # Table 1

    # Transcription and Tat/Rev regulation (Eqs 7-14)
    TRcell <- fixed(15); label("Cell-intrinsic basal transcription rate (1/h)") # Table 1
    TRTat <- fixed(1500); label("Maximal transcription induced by Tat transactivation (1/h)") # Table 1 (range 1000-1500)
    thetaTat <- fixed(1000); label("Threshold for half-maximal transcription boost by Tat (molecules)") # Table 1 (calibrated); theta_Tat = 1/K_Tat
    thetaRev <- fixed(77000); label("Threshold for half-maximal Rev boost on mRNAg/mRNAss export (molecules)") # Table 1 (range 12-6e5, calibrated); theta_Rev = 1/K_Rev
    imax_rev_splicing <- fixed(0.9); label("Inhibitory effect of Rev on splicing; 1/(1-beta)-fold reduction at Rev saturation (fraction)") # Table 1 (range 0.82-0.95)
    ktpRNA <- fixed(2.8); label("Transport rate of genomic RNA to the cell membrane (1/h)") # Table 1 (range 1.44-43.2)
    keRNAg <- fixed(2.3); label("Export rate of full-length mRNA from nucleus; keRNAi i in {g,ss} (1/h)") # Table 1 (range 2.1-4.6)
    keRNAss <- fixed(2.3); label("Export rate of singly spliced mRNA from nucleus; keRNAi i in {g,ss} (1/h)") # Table 1 (range 2.1-4.6)
    keRNAds <- fixed(4.6); label("Export rate of doubly spliced mRNA from nucleus (1/h)") # Table 1
    kssRNAg <- fixed(2.4); label("Splicing rate of full-length virus RNA (1/h)") # Table 1 (range 2-3)
    kdsRNAss <- fixed(2.4); label("Splicing rate of singly spliced virus RNA (1/h)") # Table 1 (range 2-3)
    dRNAg <- fixed(0.12); label("Degradation rate of mRNAg; dRNAi i in {g,ss,ds} (1/h)") # Table 1 (range 0.077-0.25)
    dRNAss <- fixed(0.12); label("Degradation rate of mRNAss; dRNAi i in {g,ss,ds} (1/h)") # Table 1 (range 0.077-0.25)
    dRNAds <- fixed(0.12); label("Degradation rate of mRNAds; dRNAi i in {g,ss,ds} (1/h)") # Table 1 (range 0.077-0.25)

    # Translation and protein turnover (Eqs 15-19)
    ktranslation <- fixed(524); label("Translation rate of mRNA to protein, paper units proteins/mRNA/h (1/h)") # Table 1 (range 50-1000)
    fgGagPol <- fixed(0.05); label("Fraction of mRNAg coding Gag-Pol (fraction)") # Table 1
    fgGag <- fixed(0.95); label("Fraction of mRNAg coding Gag (fraction)") # Table 1
    fssgp160 <- fixed(0.64); label("Fraction of mRNAss coding gp160 (fraction)") # Table 1
    fdsTat <- fixed(0.025); label("Fraction of mRNAds coding Tat (fraction)") # Table 1
    fdsRev <- fixed(0.2); label("Fraction of mRNAds coding Rev (fraction)") # Table 1 (range 0.095-0.238)
    dpTat <- fixed(0.04); label("Degradation rate of Tat protein (1/h)") # Table 1 (range 0.04-0.173)
    dpRev <- fixed(0.07); label("Degradation rate of Rev protein (1/h)") # Table 1 (range 0.04-0.173)
    dpGagPol <- fixed(0.09); label("Degradation rate of Gag-Pol protein; dp,j j in {Gag,Gag-Pol} (1/h)") # Table 1 (range 0.05-0.39)
    dpGag <- fixed(0.09); label("Degradation rate of Gag protein; dp,j j in {Gag,Gag-Pol} (1/h)") # Table 1 (range 0.05-0.39)
    dpgp160 <- fixed(0.02); label("Degradation rate of gp160 protein (1/h)") # Table 1

    # Transport to membrane, assembly, budding, maturation (Eqs 20-26)
    ktpGagPol <- fixed(2.8); label("Transport rate of Gag-Pol to membrane; ktp,j j in Delta (1/h)") # Table 1 (range 1.386-432)
    ktpGag <- fixed(2.8); label("Transport rate of Gag to membrane; ktp,j j in Delta (1/h)") # Table 1 (range 1.386-432)
    ktpgp160 <- fixed(2.8); label("Transport rate of gp160 to membrane; ktp,j j in Delta (1/h)") # Table 1 (range 1.386-432)
    dmemGagPol <- fixed(0.004); label("Degradation rate of membrane-anchored Gag-Pol (1/h)") # Table 1
    dmemGag <- fixed(0.004); label("Degradation rate of membrane-anchored Gag (1/h)") # Table 1
    dmemgp160 <- fixed(0.014); label("Degradation rate of membrane-associated gp160 (1/h)") # Table 1
    kcomb <- fixed(8); label("Incorporation rate of molecules into pre-virion complexes (1/h)") # Table 1 (range 6-12)
    n_rna_per_virion <- fixed(2); label("Number of viral RNA transcripts in a new virion (molecules)") # Table 1
    n_gag_per_virion <- fixed(5000); label("Number of Gag molecules in a new virion (molecules)") # Table 1 (range 2500-5000)
    NGagPol <- fixed(250); label("Number of Gag-Pol molecules in a new virion (molecules)") # Table 1 (range 125-250)
    Ngp160 <- fixed(24); label("Number of gp160 molecules in a new virion (molecules)") # Table 1 (range 12-105)
    dcomb <- fixed(0.52); label("Degradation rate of assembled pre-virion complex (1/h)") # Table 1 (range 0.33-1.25)
    k_Vprevirion_Vbud <- fixed(2.0); label("Budding rate of new virions (1/h)") # Table 1 (range 1.3-4.5)
    kdeg_virion_budded <- fixed(0.38); label("Degradation rate of budded immature particles; dbud = d (1/h)") # Table 1 'dbud = d' (clearance rate of mature virions); kept distinct from dvir so Table 2 sensitivities reproduce
    kmat_virion <- fixed(2.4); label("Maturation rate of budded virions (1/h)") # Table 1

    # Initial free-virion count (Results 2.2)
    V0_unbound <- fixed(4); label("Initial number of infectious virions (virions)") # Results 2.2 (Vfree(0) = 4)
  })

  model({
    # --- Tat/Rev regulation (Eqs 13-14): Michaelis-Menten feedback ---
    fTat <- PTat / (thetaTat + PTat)
    fRev <- PRev / (thetaRev + PRev)
    TR <- TRcell + fTat * TRTat

    # --- Membrane triple product (Delta = {Gag-Pol, Gag, gp160}) shared by Eqs 20-24 ---
    prodMem <- PmemGagPol * PmemGag * Pmemgp160

    # --- Entry (Eqs 1-2) ---
    d/dt(V_unbound) <- -k_v_unbound_v_bound * V_unbound - kel_virus * V_unbound
    d/dt(V_bound) <- k_v_unbound_v_bound * V_unbound - (kfuse + d_bound) * V_bound

    # --- Reverse transcription (Eqs 3-4) ---
    d/dt(RNAcor) <- kfuse * V_bound - (k_RNAcor_DNAcor + dRNAcor) * RNAcor
    d/dt(DNAcor) <- k_RNAcor_DNAcor * RNAcor - (k_DNAcor_DNAnuc + dDNAcor) * DNAcor

    # --- Integration (Eqs 5-6) ---
    d/dt(DNAnuc) <- k_DNAcor_DNAnuc * DNAcor - (k_DNAnuc_DNAint + dDNAnuc) * DNAnuc
    d/dt(DNAint) <- k_DNAnuc_DNAint * DNAnuc - dDNAint * DNAint

    # --- Transcription, splicing, export (Eqs 7-12) ---
    d/dt(mRNAg) <- TR * DNAint -
      (keRNAg * fRev + kssRNAg * (1 - imax_rev_splicing * fRev) + dRNAg) * mRNAg
    d/dt(mRNAss) <- (1 - imax_rev_splicing * fRev) * kssRNAg * mRNAg -
      (keRNAss * fRev + dRNAss + kdsRNAss * (1 - imax_rev_splicing * fRev)) * mRNAss
    d/dt(mRNAds) <- (1 - imax_rev_splicing * fRev) * kdsRNAss * mRNAss -
      (dRNAds + keRNAds) * mRNAds
    d/dt(mRNAcg) <- fRev * keRNAg * mRNAg - (ktpRNA + dRNAg) * mRNAcg
    d/dt(mRNAcss) <- fRev * keRNAss * mRNAss - dRNAss * mRNAcss
    d/dt(mRNAcds) <- keRNAds * mRNAds - dRNAds * mRNAcds

    # --- Translation (Eqs 15-19) ---
    d/dt(PTat) <- ktranslation * fdsTat * mRNAcds - dpTat * PTat
    d/dt(PRev) <- ktranslation * fdsRev * mRNAcds - dpRev * PRev
    d/dt(PGagPol) <- ktranslation * fgGagPol * mRNAcg - (ktpGagPol + dpGagPol) * PGagPol
    d/dt(PGag) <- ktranslation * fgGag * mRNAcg - (ktpGag + dpGag) * PGag
    d/dt(Pgp160) <- ktranslation * fssgp160 * mRNAcss - (ktpgp160 + dpgp160) * Pgp160

    # --- Transport to membrane and assembly (Eqs 20-23) ---
    d/dt(PmemGagPol) <- ktpGagPol * PGagPol -
      kcomb * NGagPol * RNAmem * prodMem - dmemGagPol * PmemGagPol
    d/dt(PmemGag) <- ktpGag * PGag -
      kcomb * n_gag_per_virion * RNAmem * prodMem - dmemGag * PmemGag
    d/dt(Pmemgp160) <- ktpgp160 * Pgp160 -
      kcomb * Ngp160 * RNAmem * prodMem - dmemgp160 * Pmemgp160
    d/dt(RNAmem) <- ktpRNA * mRNAcg -
      kcomb * n_rna_per_virion * RNAmem * prodMem - dRNAg * RNAmem

    # --- Budding and maturation (Eqs 24-26); dbud = d numerically (Table 1) ---
    d/dt(Vprevirion) <- kcomb * RNAmem * prodMem - (k_Vprevirion_Vbud + dcomb) * Vprevirion
    d/dt(Vbud) <- k_Vprevirion_Vbud * Vprevirion - (kmat_virion + kdeg_virion_budded) * Vbud
    d/dt(Vmat) <- kmat_virion * Vbud - kel_virus * Vmat

    # --- Functional J = int_0^T Vmat dt (Sensitivity Analysis) ---
    d/dt(cumVmat) <- Vmat

    # Initial condition: infectious virions at the cell surface (Results 2.2)
    V_unbound(0) <- V0_unbound
  })
}
