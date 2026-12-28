deWitte_2018_dopamineD2_qsp <- function() {
  description <- paste(
    "QSP. In vitro (CHO cells expressing the human dopamine D2 receptor).",
    "de Witte 2018 minimal mechanistic model of dopamine D2-receptor signal",
    "transduction into cAMP. Dopamine (DA) and a D2-receptor antagonist (L)",
    "compete for the receptor (R) with mass-action binding kinetics; the",
    "dopamine-receptor complex (RDA) is recycled (RR) and inhibits cAMP",
    "synthesis in a Hill fashion, while the antagonist-receptor complex (RL)",
    "acts as an inverse agonist that stimulates cAMP synthesis. cAMP drives",
    "the synthesis of active phosphodiesterase (PDE), which provides negative",
    "feedback by degrading cAMP. Six ODEs, time in minutes, concentrations in",
    "nM, cAMP and PDE in arbitrary units (AU). The antagonist-specific binding",
    "parameters (kd_antag, koff_antag, lfr50) default to risperidone; swap in",
    "any of the 17 antagonists of Table S3 to reproduce that compound.",
    sep = " "
  )
  reference <- paste(
    "de Witte WEA, Vauquelin G, van der Graaf PH, de Lange ECM (2018). In",
    "vitro and in silico analysis of the effects of D2 receptor antagonist",
    "target binding kinetics on the cellular response to fluctuating dopamine",
    "concentrations. Br J Pharmacol 175(21):4121-4136. doi:10.1111/bph.14456.",
    "PMCID: PMC6177617. Model 1 structure and equations from Supporting",
    "Information Data S3; system-specific parameter estimates from Table 3 and",
    "Supporting Information Table S3; antagonist-specific binding parameters",
    "from Supporting Information Table S3.",
    sep = " "
  )
  vignette <- "deWitte_2018_dopamineD2_qsp"
  dosing <- c("antag", "da")

  # Every state is a species of the published reaction network (free ligand,
  # ligand-receptor complex, second messenger or feedback enzyme); none maps
  # onto a canonical PK compartment role. Names are lower-case forms of the
  # Supporting Information Data S3 species (L -> antag, DA -> da, RL -> rl,
  # RDA -> rda, cAMP -> camp, active PDE -> pde). The free receptor R is an
  # algebraic conservation term (Rtot - RL - RDA), not a state.
  paper_specific_compartments <- c(
    "antag",
    "da",
    "rl",
    "rda",
    "camp",
    "pde"
  )

  units <- list(
    time = "min",
    dosing = "nM (free antagonist and free dopamine concentrations are set as boluses into the antag and da compartments)",
    concentration = "nM for the binding species; arbitrary units (AU) for cAMP and active PDE"
  )

  covariateData <- list()

  compartmentData <- list(
    antag = list(
      analyte = "free D2-receptor antagonist concentration (L)",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    da = list(
      analyte = "free dopamine concentration (DA)",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    rl = list(
      analyte = "antagonist-receptor complex (RL)",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    rda = list(
      analyte = "dopamine-receptor complex (RDA)",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    camp = list(
      analyte = "cyclic AMP (second messenger)",
      units = "AU",
      specimen = "not applicable",
      verified = TRUE
    ),
    pde = list(
      analyte = "active phosphodiesterase (negative-feedback enzyme)",
      units = "AU",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (CHO/hD2 cell line)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "No subjects. CHO cells stably transfected with the long isoform of the",
      "human dopamine D2 receptor (CHO/hD2), cAMP measured with a pGloSensor-22F",
      "biosensor after forskolin pre-activation of adenylyl cyclase.",
      sep = " "
    ),
    dose_range = paste(
      "cAMP response fitted for 17 D2-receptor antagonists, each at 10",
      "concentrations (1:4 dilutions from a 10 uM top concentration), after a",
      "15 nM dopamine 20-min pre-incubation. Frequency-response simulations",
      "used a 14 nM antagonist and sine-wave dopamine (mean 20 nM, amplitude",
      "10 nM).",
      sep = " "
    ),
    notes = paste(
      "A minimal mechanistic (QSP) model fitted simultaneously to the cAMP",
      "response of all 17 antagonists in NONMEM 7.3 (ADVAN9). All koff values",
      "(antagonist and dopamine) were fixed to the in vitro kPCA measurements;",
      "the KD values, DAFR50/LFR50 ratios, receptor recycling, the cAMP/PDE",
      "turnover constants and the Hill factor were estimated. k4 was set equal",
      "to k3 and k5 was fixed to 0.0005/min. Measurements were at room",
      "temperature; binding is faster at 37 C (see vignette Errata).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # System-specific parameters shared by all antagonists (Table 3 and
    # Supporting Information Table S3). Time in MINUTES, binding
    # concentrations in nM, cAMP/PDE in arbitrary units (AU). Parameters
    # marked 'input' in the source were fixed during fitting and are wrapped
    # in fixed(); the remainder were estimated (RSE in Table 3 / Table S3)
    # and are left estimable. The free receptor R = Rtot - RL - RDA is a
    # conservation relation (Supporting Information Data S3, Eq. 5).
    # =====================================================================

    # --- Dopamine-receptor binding (Eq. 2, 4). kon_da is derived in model()
    #     as koff_da / kd_da.
    kd_da <- 10.3 ; label("Dopamine-receptor equilibrium dissociation constant KD (nM)")  # Table 3 / Table S3 'KD Dopamine' = 10.3 nM, RSE 4.0% (estimated)
    koff_da <- fixed(1.69) ; label("Dopamine-receptor dissociation rate koff (1/min)")  # Table 3 'koff dopamine' = 1.69 min-1 (input parameter; Table 1 2.82e-2 s-1 = 1.69 min-1)

    # --- Antagonist-receptor binding (Eq. 1, 3). kon_antag is derived in
    #     model() as koff_antag / kd_antag. Defaults are risperidone
    #     (Table S3); replace with another row of Table S3 for a different
    #     antagonist.
    kd_antag <- 10.5 ; label("Antagonist-receptor equilibrium dissociation constant KD (nM)")  # Table S3 'KD Risperidone' = 10.5 nM, RSE 4.60% (estimated)
    koff_antag <- fixed(0.199) ; label("Antagonist-receptor dissociation rate koff (1/min)")  # Table S3 'koff Risperidone' = 0.199 min-1 (input; Table 1 3.31e-3 s-1 = 0.199 min-1)

    # --- Receptor recycling / turnover of the dopamine-receptor complex
    #     (Eq. 2, 4, the RR*RDA term).
    rr <- 0.238 ; label("Receptor recycling rate constant RR (1/min)")  # Table 3 'RR' / Table S3 'Receptor Turnover' = 0.238 min-1, RSE 2.2% (estimated)

    # --- Total receptor concentration and the half-saturation ratios.
    #     ec50 = rtot/lfr50 and ic50 = rtot/dafr50 are derived in model().
    rtot <- 1.74 ; label("Total D2-receptor concentration Rtot (nM)")  # Table 3 'Rtot' = 1.74 nM, RSE 1.3% (estimated)
    lfr50 <- 5.37 ; label("Antagonist half-maximal cAMP-synthesis ratio Rtot/[RL]50, LFR50 (unitless)")  # Table S3 'LFR50 Risperidone' = 5.37, RSE 3.60% (estimated)
    dafr50 <- 2.25 ; label("Dopamine half-inhibition ratio Rtot/[RDA]50, DAFR50 (unitless)")  # Table 3 / Table S3 'DAFR50 Dopamine' = 2.25, RSE 2.4% (estimated)

    # --- cAMP synthesis, degradation and PDE feedback (Eq. 6, 7). cAMP and
    #     active PDE are in arbitrary units (AU); treating the AU signal as
    #     dimensionless, every cAMP rate constant reduces to 1/min.
    k0max <- 20.5 ; label("Maximal inverse-agonism cAMP synthesis rate k0max, AU/min (1/min)")  # Table 3 / Table S3 'k0max' = 20.5 AU min-1, RSE 0.50% (estimated)
    k1 <- 4.12 ; label("Baseline (forskolin) cAMP synthesis rate k1, AU/min (1/min)")  # Table 3 / Table S3 'k1' = 4.12 AU min-1, RSE 0.80% (estimated)
    k2 <- 0.0334 ; label("Active-PDE-independent cAMP degradation k2 (1/min)")  # Table 3 / Table S3 'k2' = 0.0334 min-1, RSE 11% (estimated)
    k3 <- 0.00882 ; label("Active-PDE-dependent cAMP degradation k3, 1/(AU*min) (1/min)")  # Table 3 / Table S3 'k3' = 0.00882 (nM*min)-1 approx, RSE 0.20% (estimated); k4 is defined identical to k3
    k5 <- fixed(0.0005) ; label("Active-PDE degradation k5 (1/min)")  # Table 3 / Table S3 'k5' = 0.0005 min-1 (input parameter)
    h <- 1.77 ; label("Hill coefficient of the receptor-occupancy / cAMP-synthesis relationships (unitless)")  # Table 3 'h' / Table S3 'Hill coefficient' = 1.77, RSE 0.40% (estimated)

    # --- Residual error on the normalized cAMP response.
    propSd <- 0.01 ; label("Proportional residual error on cAMP (fraction)")  # Table S3 'Proportional error' = 0.01, RSE 0.30%
  })

  model({
    # ===================================================================
    # Derived constants (Supporting Information Data S3).
    #   kon = koff / KD for each ligand (mass-action binding).
    #   ec50 / ic50 are the half-saturation complex concentrations implied
    #   by the reported ratios LFR50 = Rtot/[RL]50 and DAFR50 = Rtot/[RDA]50
    #   (Table S3 definitions). k4 is set identical to k3.
    # ===================================================================
    kon_da <- koff_da / kd_da
    kon_antag <- koff_antag / kd_antag
    ec50 <- rtot / lfr50
    ic50 <- rtot / dafr50
    k4 <- k3

    # Free receptor from the conservation relation (Eq. 5).
    r_free <- rtot - rl - rda

    # Baseline (ligand-free, forskolin-activated) cAMP and active PDE. With
    # no antagonist or dopamine bound the cAMP synthesis equals k1, and the
    # steady state of (Eq. 6, 7) solves the quadratic
    #   (k3*k4/k5)*camp^2 + k2*camp - k1 = 0,  pde = (k4/k5)*camp.
    # Used as the initial condition so a solve with no ligands holds at
    # baseline (the normalization point of the experiment).
    camp_ss <- (-k2 + sqrt(k2 * k2 + 4 * (k3 * k4 / k5) * k1)) / (2 * (k3 * k4 / k5))

    # ===================================================================
    # ODEs (Supporting Information Data S3, Eq. 1-7).
    # ===================================================================
    d/dt(antag) <- -kon_antag * r_free * antag + koff_antag * rl
    d/dt(da) <- -kon_da * r_free * da + koff_da * rda + rr * rda
    d/dt(rl) <- kon_antag * r_free * antag - koff_antag * rl
    d/dt(rda) <- kon_da * r_free * da - koff_da * rda - rr * rda
    d/dt(camp) <-
      (k1 + k0max * rl^h / (ec50^h + rl^h)) *
        (1 - rda^h / (ic50^h + rda^h)) -
      k2 * camp - k3 * camp * pde
    d/dt(pde) <- k4 * camp - k5 * pde

    # Initial conditions: receptors start free (rl = rda = 0, so r_free =
    # rtot by conservation), ligands at 0 (added as doses), cAMP and PDE at
    # the ligand-free forskolin baseline.
    camp(0) <- camp_ss
    pde(0) <- (k4 / k5) * camp_ss

    # Observed cAMP response (the mechanistic second-messenger state).
    camp ~ prop(propSd)
  })
}
