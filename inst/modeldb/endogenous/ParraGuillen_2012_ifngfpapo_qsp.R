ParraGuillen_2012_ifngfpapo_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Parra-Guillen 2012 semi-mechanistic kinetic/dynamic",
    "model of the IFNGFPApo fusion protein (interferon-alpha linked to apolipoprotein",
    "A-I, with green fluorescent protein) after hydrodynamic injection of 20 ug naked",
    "plasmid into BALB/c mice. Fourteen ODEs trace one in-situ transgene-expression",
    "cascade: a hepatic transcription sub-model (active DNA, a second converted/degrading",
    "DNA' pool and mRNA, from Berraondo 2009), a three-compartment transit chain that",
    "delays liver protein synthesis, reversible liver<->serum transfer, a peripheral",
    "serum-distribution compartment required only for this ApoA-I-bearing compound, a",
    "first-order serum->brain input, and first-order turnover of two interferon-stimulated",
    "genes (ISG15 and 2'-5' OAS) in liver (saturable synthesis) and brain (linear",
    "synthesis). The ApoA-I-free control compound is ParraGuillen_2012_ifngfp_qsp, which",
    "has no peripheral compartment. Deterministic: the source reports a proportional",
    "residual-error model but tabulates no residual-error or IIV magnitude, so none is",
    "encoded. Equation 9 as printed returns peripheral drug to serum at ksp; mass balance",
    "with equation 10 and the Figure 4 definitions give kps, which is used here - see the",
    "vignette Errata.",
    sep = " "
  )
  reference <- paste(
    "Parra-Guillen ZP, Fioravanti J, Medina-Echeverz J, Gomar C, Ardaiz N,",
    "Troconiz IF, Berraondo P (2012). Kinetic and dynamic computational",
    "model-based characterization of new proteins in mice: application to",
    "interferon alpha linked to apolipoprotein A-I. PLoS One 7(7):e42100.",
    "doi:10.1371/journal.pone.0042100. PMID: 22848716. PMCID: PMC3407104.",
    "Kinetic parameters from Table 1 (IFNGFPApo column); dynamic (ISG)",
    "parameters from Table 2; equations 1-12 from the Model Building methods.",
    "The hepatic transcription sub-model is adapted from Berraondo et al. 2009",
    "(reference 28).",
    sep = " "
  )
  vignette <- "ParraGuillen_2012_interferon_apolipoprotein"

  # Every state is a paper-mechanistic transgene-expression species; transit1-3
  # (the protein-synthesis delay chain), liver, central (serum) and peripheral1
  # (the serum peripheral compartment) are canonical; the rest are
  # paper-specific. DNA2 is the authors' DNA' pool.
  paper_specific_compartments <- c(
    "DNA",
    "DNA2",
    "mRNA",
    "brain",
    "isg15_liver",
    "oas_liver",
    "isg15_brain",
    "oas_brain"
  )

  paper_specific_parameters <- c("lifn50_isg15", "lifn50_oas", "lk_DNA_DNA2")
  units <- list(
    time = "h",
    dosing = "none (plasmid is not an estimable dose; the active-DNA state starts at the arbitrary value 1 fixed in model())",
    concentration = "GFP pg/mL in serum, GFP pg/mg protein in liver and brain, gene-expression units for mRNA and ISGs"
  )

  covariateData <- list()

  # What each ODE state holds. Verified against equations 1-12 and the Figure 4
  # schematic. Liver and brain protein densities were set to 1 mg/mL and the
  # distribution volume to 1 mL (Methods, sub-model ii), so an amount in pg and
  # a concentration in pg/mL (or pg/mg) are numerically identical here.
  compartmentData <- list(
    DNA = list(analyte = "active plasmid DNA", units = "arbitrary", specimen = "tissue", verified = TRUE),
    DNA2 = list(
      analyte = "converted/degrading plasmid DNA (DNA')",
      units = "arbitrary",
      specimen = "tissue",
      verified = TRUE
    ),
    mRNA = list(
      analyte = "IFNGFPApo transgene mRNA",
      units = "gene expression units",
      specimen = "tissue",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "IFNGFPApo protein-synthesis signal",
      units = "arbitrary",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "IFNGFPApo protein-synthesis signal",
      units = "arbitrary",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "IFNGFPApo protein-synthesis signal",
      units = "arbitrary",
      specimen = "not applicable",
      verified = TRUE
    ),
    liver = list(analyte = "IFNGFPApo protein", units = "pg", specimen = "tissue", verified = TRUE),
    central = list(analyte = "IFNGFPApo protein", units = "pg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "IFNGFPApo protein", units = "pg", specimen = "serum", verified = TRUE),
    brain = list(analyte = "IFNGFPApo protein", units = "pg", specimen = "tissue", verified = TRUE),
    isg15_liver = list(
      analyte = "ISG15 mRNA",
      units = "gene expression units",
      specimen = "tissue",
      verified = TRUE
    ),
    oas_liver = list(
      analyte = "2'-5' OAS mRNA",
      units = "gene expression units",
      specimen = "tissue",
      verified = TRUE
    ),
    isg15_brain = list(
      analyte = "ISG15 mRNA",
      units = "gene expression units",
      specimen = "tissue",
      verified = TRUE
    ),
    oas_brain = list(
      analyte = "2'-5' OAS mRNA",
      units = "gene expression units",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (BALB/c)",
    n_subjects = NA_integer_,
    n_studies = 3L,
    sex_female_pct = 100,
    age_range = "8 weeks",
    disease_state = paste(
      "Healthy, immunocompetent 8-week-old female BALB/c mice. The model",
      "describes the in-situ expression kinetics of a transgene delivered by",
      "hydrodynamic injection of naked plasmid, not an administered protein.",
      sep = " "
    ),
    dose_range = "20 ug IFNGFPApo plasmid, single hydrodynamic tail-vein injection",
    notes = paste(
      "Mean concentration-time data pooled across mice sacrificed at each time",
      "point (n = 6-8 per point from two studies for 6/9/13/24/48 h, plus n = 3",
      "from a third study at 1/3/7 h); fitted as naive-pooled mean profiles in",
      "NONMEM VI. Liver/brain levels are GFP pg/mg total protein, serum is GFP",
      "pg/mL, and mRNA/ISG levels are 2^deltaCt gene-expression units (Methods,",
      "Sampling Collection and Determination).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Parra-Guillen 2012 Table 1 (IFNGFPApo column) and Table 2 (liver = common,
    # brain = IFNGFPApo column). Time is in HOURS. Every value was estimated in
    # NONMEM VI (Tables 1-2 give each with its CV%), so all are log-transformed
    # and none is wrapped in fixed(). The hepatic-transcription parameters
    # (kNUNC, kINT, kS1, kDEG, kS2) were estimated jointly for both molecules
    # in step (i); they take the same values as the sibling IFNGFP model.
    # =====================================================================

    # --- Hepatic transcription from pDNA to mRNA (eqs 1-3; Berraondo 2009). ---
    lkdeg_DNA <- log(1.60) ; label("First-order degradation rate of active DNA, kNUNC (1/h)")           # Table 1 kNUNC = 1.60 (CV 0.0049)
    lk_DNA_DNA2 <- log(0.112) ; label("First-order conversion/degradation rate of DNA', kINT (1/h)")       # Table 1 kINT = 0.112 (CV 13.21)
    lksyn_mrna_dna <- log(1080) ; label("mRNA transcription rate constant from DNA, kS1 (1/h)") # Table 1 kS1 = 1080 (CV 15.93)
    lkdeg <- log(2.12) ; label("First-order degradation rate of mRNA, kDEG (1/h)")                   # Table 1 kDEG = 2.12 (CV 1.24)
    lksyn_mrna_dna2 <- log(2.96) ; label("mRNA transcription rate constant from DNA', kS2 (1/h)") # Table 1 kS2 = 2.96 (CV 16.32)

    # --- Liver protein synthesis, transit delay and liver<->serum transfer
    #     (eqs 4-5, 8-9). ---
    lksyn_liver <- log(53600) ; label("Hepatic protein synthesis rate constant, kS (pg/h)")        # Table 1 kS = 53600 (CV 1.57)
    lkdeg_liver <- log(0.0773) ; label("Hepatic protein degradation rate constant, kD (1/h)")                # Table 1 kD = 0.0773 (CV 8.02)
    lktr <- log(0.266) ; label("Transit rate constant delaying liver synthesis, kTRAN (1/h)")       # Table 1 kTRAN = 0.266 (CV 2.75)
    lk_liver_central <- log(1720) ; label("Distribution rate constant liver to serum, kls (1/h)")                # Table 1 kls = 1720 (CV 17.03)
    lk_central_liver <- log(0.420) ; label("Distribution rate constant serum to liver, ksl (1/h)")               # Table 1 ksl = 0.420 (CV 9.81)

    # --- Peripheral serum distribution (eqs 9-10), required only for the
    #     ApoA-I-bearing compound. ksp is serum->peripheral, kps is
    #     peripheral->serum. ---
    lk12 <- log(1.54) ; label("Distribution rate constant serum to peripheral, ksp (1/h)")           # Table 1 ksp = 1.54 (CV 6.95)
    lk_peripheral1_central <- log(0.00994) ; label("Distribution rate constant peripheral to serum, kps (1/h)")        # Table 1 kps = 0.00994 (CV 0.5)

    # --- Brain distribution (eq 11). ksb (= ksbr in eq 11) is serum->brain
    #     input; kb0 (= kE in eq 11) is brain elimination. ---
    lk_central_brain <- log(3.75e-5) ; label("First-order serum-to-brain input rate constant, ksb (1/h)")         # Table 1 ksb = 3.75e-5 (CV 19.47)
    lkel_brain <- log(0.509) ; label("First-order brain protein elimination rate constant, kb0 (1/h)")      # Table 1 kb0 = 0.509 (CV 39.10)

    # --- Liver ISG dynamics (eq 12, saturable synthesis). Same for both
    #     molecules (Table 2, liver common column). ---
    lksyn_isg15_liver <- log(491) ; label("Liver ISG15 synthesis rate constant, kS_ISG (1/h)")  # Table 2 ISG15 liver kS_ISG = 491 (CV 7.31)
    lkdeg_isg15_liver <- log(491) ; label("Liver ISG15 degradation rate constant, kD_ISG (1/h)")        # Table 2 ISG15 liver kD_ISG = 491 (CV 7.31)
    lifn50_isg15 <- log(151) ; label("Liver IFN concentration for half-maximal ISG15 synthesis (pg/mL)") # Table 2 IFN50_ISG15 = 151 (CV 0.47)
    lksyn_oas_liver <- log(0.0366) ; label("Liver OAS synthesis rate constant, kS_OAS (1/h)")   # Table 2 OAS liver kS_OAS = 0.0366 (CV 81.69)
    lkdeg_oas_liver <- log(1.18) ; label("Liver OAS degradation rate constant, kD_OAS (1/h)")           # Table 2 OAS liver kD_OAS = 1.18 (CV 87.29)
    lifn50_oas <- log(255) ; label("Liver IFN concentration for half-maximal OAS synthesis (pg/mL)")  # Table 2 IFN50_OAS = 255 (CV 43.14)

    # --- Brain ISG dynamics (eq 12, linear synthesis). IFNGFPApo column of
    #     Table 2; the degradation constants are shared with IFNGFP. ---
    lksyn_isg15_brain <- log(6.08e-4) ; label("Brain ISG15 synthesis rate constant, kS_ISG (mL/pg/h)") # Table 2 ISG15 brain IFNGFPApo kS_ISG = 6.08e-4 (CV 17.11)
    lkdeg_isg15_brain <- log(0.127) ; label("Brain ISG15 degradation rate constant, kD_ISG (1/h)")      # Table 2 ISG15 brain kD_ISG = 0.127 (CV 24.33)
    lksyn_oas_brain <- log(2.45e-5) ; label("Brain OAS synthesis rate constant, kS_OAS (mL/pg/h)") # Table 2 OAS brain IFNGFPApo kS_OAS = 2.45e-5 (CV 23.47)
    lkdeg_oas_brain <- log(0.101) ; label("Brain OAS degradation rate constant, kD_OAS (1/h)")          # Table 2 OAS brain kD_OAS = 0.101 (CV 23.76)
  })

  model({
    # --- Back-transform the log-scale typical values. ---
    kdeg_DNA <- exp(lkdeg_DNA)
    k_DNA_DNA2 <- exp(lk_DNA_DNA2)
    ksyn_mrna_dna <- exp(lksyn_mrna_dna)
    kdeg <- exp(lkdeg)
    ksyn_mrna_dna2 <- exp(lksyn_mrna_dna2)
    ksyn_liver <- exp(lksyn_liver)
    kdeg_liver <- exp(lkdeg_liver)
    ktr <- exp(lktr)
    k_liver_central <- exp(lk_liver_central)
    k_central_liver <- exp(lk_central_liver)
    k12 <- exp(lk12)
    k_peripheral1_central <- exp(lk_peripheral1_central)
    k_central_brain <- exp(lk_central_brain)
    kel_brain <- exp(lkel_brain)
    ksyn_isg15_liver <- exp(lksyn_isg15_liver)
    kdeg_isg15_liver <- exp(lkdeg_isg15_liver)
    ifn50_isg15 <- exp(lifn50_isg15)
    ksyn_oas_liver <- exp(lksyn_oas_liver)
    kdeg_oas_liver <- exp(lkdeg_oas_liver)
    ifn50_oas <- exp(lifn50_oas)
    ksyn_isg15_brain <- exp(lksyn_isg15_brain)
    kdeg_isg15_brain <- exp(lkdeg_isg15_brain)
    ksyn_oas_brain <- exp(lksyn_oas_brain)
    kdeg_oas_brain <- exp(lkdeg_oas_brain)

    # --- (i) Hepatic transcription from pDNA to mRNA (eqs 1-3). DNA' (DNA2) is
    #     formed from DNA and degrades, both at kINT (eq 2 uses kINT twice). ---
    d/dt(DNA) <- -(kdeg_DNA + k_DNA_DNA2) * DNA
    d/dt(DNA2) <- k_DNA_DNA2 * DNA - k_DNA_DNA2 * DNA2
    d/dt(mRNA) <- ksyn_mrna_dna * DNA + ksyn_mrna_dna2 * DNA2 - kdeg * mRNA

    # --- (ii) Transit chain delaying liver synthesis (eqs 4-5), then liver,
    #     serum and the peripheral serum compartment (eqs 8-10). Three transit
    #     compartments: the reported mean transit time (n+1)/kTRAN = 4/0.266 =
    #     15.0 h matches the paper's 15 h. Eq 9's return term is kps (not the
    #     printed ksp) so that mass balances with eq 10. ---
    d/dt(transit1) <- ktr * mRNA - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(liver) <- ksyn_liver * transit3 - (kdeg_liver + k_liver_central) * liver + k_central_liver * central
    d/dt(central) <- k_liver_central * liver - (k_central_liver + k12 + k_central_brain) * central + k_peripheral1_central * peripheral1
    d/dt(peripheral1) <- k12 * central - k_peripheral1_central * peripheral1

    # --- (iii) Brain protein distribution (eq 11). ---
    d/dt(brain) <- k_central_brain * central - kel_brain * brain

    # --- (iv) ISG dynamics (eq 12). Liver: saturable synthesis driven by liver
    #     protein. Brain: linear synthesis driven by brain protein. ---
    d/dt(isg15_liver) <- ksyn_isg15_liver * liver / (liver + ifn50_isg15) - kdeg_isg15_liver * isg15_liver
    d/dt(oas_liver) <- ksyn_oas_liver * liver / (liver + ifn50_oas) - kdeg_oas_liver * oas_liver
    d/dt(isg15_brain) <- ksyn_isg15_brain * brain - kdeg_isg15_brain * isg15_brain
    d/dt(oas_brain) <- ksyn_oas_brain * brain - kdeg_oas_brain * oas_brain

    # Effective amount of plasmid DNA reaching the liver is not identifiable and
    # was set to the arbitrary value 1 (Methods, sub-model i; initial conditions
    # DNA = 1, DNA' = 0, mRNA = 0). All other states start at zero.
    DNA(0) <- 1

    # No residual-error or IIV model. The analysis used a proportional error
    # Yobs = Ypred*(1 + eps) with eps ~ (0, omega^2), but omega^2 is not
    # tabulated for any output and no between-subject variability is reported
    # (naive-pooled mean profiles).
  })
}
