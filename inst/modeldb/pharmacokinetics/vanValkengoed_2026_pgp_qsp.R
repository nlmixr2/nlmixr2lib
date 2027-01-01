vanValkengoed_2026_pgp_qsp <- function() {
  description <- paste(
    "QSP (in vitro, MDCKII-MDR1 transwell permeability assay).",
    "P-glycoprotein (P-gp) membrane kinetic binding model of Tran et al.,",
    "used by van Valkengoed 2026 to explore the P-gp expression-activity",
    "relationship (EAR). A drug is dosed into the apical chamber of a",
    "transwell monolayer and distributes by passive permeability between the",
    "apical chamber, the cytoplasm and the basolateral chamber; the drug in",
    "the apical inner leaflet binds free P-gp (association k1, dissociation",
    "k2) and is effluxed back to the apical chamber (efflux rate ke). Six",
    "deterministic ODE states carry concentrations (mol/L) in the apical",
    "chamber, cytoplasm, basolateral chamber, free P-gp and drug-bound P-gp,",
    "plus a cumulative-amount state (efflux, mol) giving the P-gp-mediated",
    "efflux that is the measure of P-gp activity. Default drug-specific",
    "parameters are amprenavir's; the vignette overrides them to reproduce the",
    "seven substrates of Table 2 (amprenavir, digoxin, ketoconazole,",
    "loperamide, quinidine, verapamil, vinblastine). Typical-value simulation",
    "model: the source estimates nothing, so there are no random effects and",
    "no residual error.",
    sep = " "
  )
  reference <- paste(
    "van Valkengoed DW, Rottschafer V, de Lange ECM. Simulation-based",
    "assessment of the P-glycoprotein expression-activity relationship shows a",
    "drug and system dependency. J Pharmacokinet Pharmacodyn.",
    "2026;53(1):8. doi:10.1007/s10928-025-10015-6. PMID: 41629699. PMCID:",
    "PMC12864343. Model structure (ODEs, Eqs 1-18) and the fixed system",
    "constants (Table 1) are from Tran TT, Mittal A, Aldinger T, et al.",
    "Biophys J. 2005;88(1):715-738 (reference [36] of the paper). Drug-specific",
    "kinetic and partition parameters (Table 2) are from Lumen AA, Acharya P,",
    "Polli JW, et al. Mol Pharm. 2010 (reference [38] of the paper).",
    sep = " "
  )
  vignette <- "vanValkengoed_2026_pgp"
  units <- list(
    time = "s",
    dosing = "mol/L",
    concentration = "mol/L"
  )

  covariateData <- list()

  # Issue #482: what each ODE state holds. The three chamber / cytoplasm states
  # and the two P-gp states carry concentrations (mol/L); `efflux` is the
  # cumulative amount (mol) of drug effluxed by P-gp (Eqs 19-20), the measure of
  # P-gp activity. The apical and basolateral chambers hold the transport buffer
  # of the transwell assay (nearest registered specimen: culture medium); the
  # cytoplasm and the two P-gp states are intracellular / protein species with
  # no sampled matrix, and `efflux` is a bookkeeping accumulator. Verified
  # against Table 1 and Eqs 6-10, 19-20 of van Valkengoed 2026.
  compartmentData <- list(
    apical = list(analyte = "P-gp substrate", units = "mol/L", specimen = "culture medium", verified = TRUE),
    cytoplasm = list(analyte = "P-gp substrate", units = "mol/L", specimen = "not applicable", verified = TRUE),
    basolateral = list(analyte = "P-gp substrate", units = "mol/L", specimen = "culture medium", verified = TRUE),
    pgp_unbound = list(
      analyte = "P-glycoprotein (free)",
      units = "mol/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    pgp_bound = list(
      analyte = "P-glycoprotein (drug-bound)",
      units = "mol/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    efflux = list(
      analyte = "P-gp substrate (cumulative effluxed)",
      units = "mol",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  # Paper-mechanistic in-vitro transwell states, none of which maps to a
  # canonical PK compartment: the apical / basolateral aqueous chambers, the
  # cytoplasm, the free and drug-bound P-gp pools, and the cumulative-efflux
  # accumulator.
  paper_specific_compartments <- c(
    "apical",
    "cytoplasm",
    "basolateral",
    "pgp_unbound",
    "pgp_bound",
    "efflux"
  )
  paper_specific_parameters <- c(
    "cpgp_total",
    "apical0",
    "k_efflux_pgp",
    "kloss_unexplained",
    "perm_apical_cytoplasm",
    "perm_basolateral_cytoplasm",
    "sa_apical",
    "sa_basolateral"
  )

  population <- list(
    species = "in vitro (MDCKII-MDR1 transwell permeability assay)",
    n_subjects = NA,
    disease_state = "in vitro P-glycoprotein efflux assay",
    dose_range = "1 umol/L apical drug (0.1-100 umol/L explored); reference P-gp expression 1000 umol/L (10-100000 umol/L explored)",
    notes = paste(
      "Theoretical simulation study; no subjects. The kinetic binding model of",
      "Tran et al. [36] represents a transwell monolayer of P-gp-expressing",
      "MDCKII-MDR1 cells. Default drug parameters are amprenavir's (Lumen et al.",
      "[38], Table 2); the 1000 umol/L reference P-gp expression is Lumen et",
      "al.'s MDCKII-MDR1 estimate. End time for the efflux measure tend = 21600",
      "s (6 h). Simulated in rxode2 with the LSODA solver."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Drug-specific parameters -- defaults are amprenavir (Lumen et al. [38],
    # Table 2 of van Valkengoed 2026). All held constant: this paper estimates
    # nothing, it simulates. The vignette overrides k1/k2/ke/PAC/PBC/KAO/KBO/KIL
    # to reproduce the other six substrates. kon -> canonical k1 (association),
    # koff -> canonical k2 (dissociation).
    # ------------------------------------------------------------------
    kon_pgp <- fixed(1e8); label("Drug-P-gp association rate constant, kon (1/M/s)") # Table 2 amprenavir kon = 1*10^8
    koff_pgp <- fixed(7e4); label("Drug-P-gp dissociation rate constant, koff (1/s)") # Table 2 amprenavir koff = 7*10^4
    k_efflux_pgp <- fixed(30); label("P-gp efflux rate constant (1/s)") # Table 2 amprenavir ke = 30
    perm_apical_cytoplasm <- fixed(350); label("Passive permeability, apical<->cytoplasm (nm/s)") # Table 2 amprenavir PAC = 350
    perm_basolateral_cytoplasm <- fixed(420); label("Passive permeability, basolateral<->cytoplasm (nm/s)") # Table 2 amprenavir PBC = 420
    kp_apical_outer_leaflet <- fixed(150); label("Partition coefficient, apical chamber to apical outer leaflet (unitless)") # Table 2 amprenavir KAO = 150
    kp_basolateral_outer_leaflet <- fixed(200); label("Partition coefficient, basolateral chamber to basolateral outer leaflet (unitless)") # Table 2 amprenavir KBO = 200
    kp_inner_leaflet <- fixed(100); label("Partition coefficient, cytoplasm to plasma-membrane inner leaflet (unitless)") # Table 2 amprenavir KIL = 100

    # ------------------------------------------------------------------
    # System-specific constants, fixed from Tran et al. [36] (Table 1).
    # ------------------------------------------------------------------
    sa_apical <- fixed(2.26e-2); label("Surface area of apical membrane (dm^2)") # Table 1 SAA
    sa_basolateral <- fixed(2.26e-2); label("Surface area of basolateral membrane (dm^2)") # Table 1 SAB
    v_apical <- fixed(5e-4); label("Volume of apical chamber (dm^3)") # Table 1 VA
    v_apical_outer_leaflet <- fixed(5e-10); label("Volume of apical membrane outer leaflet (dm^3)") # Table 1 VAO
    v_basolateral <- fixed(1.5e-3); label("Volume of basolateral chamber (dm^3)") # Table 1 VB
    v_basolateral_outer_leaflet <- fixed(5e-10); label("Volume of basolateral membrane outer leaflet (dm^3)") # Table 1 VBO
    v_cytoplasm <- fixed(1e-6); label("Volume of the cytoplasm (dm^3)") # Table 1 VC
    v_inner_leaflet <- fixed(1e-9); label("Total volume of the two inner leaflets facing cytoplasm (dm^3)") # Table 1 VIL
    kloss_unexplained <- fixed(1e-6); label("Rate constant for unexplained loss from the system (1/s)") # Table 1 kv, amprenavir value

    # ------------------------------------------------------------------
    # System conditions (initial apical drug concentration and reference P-gp
    # expression). Defaults are the paper's substrate simulations: 1 umol/L
    # apical drug and 1000 umol/L P-gp. The vignette varies Cpgptot to derive
    # the expression-activity relationship and Dose for concentration effects.
    # ------------------------------------------------------------------
    apical0 <- fixed(1e-6); label("Initial apical drug concentration, CAC(0) (mol/L)") # Determining the EAR: 1 umol/L
    cpgp_total <- fixed(1e-3); label("Total (reference, 100%) P-gp concentration, CPgp,free(0) (mol/L)") # 1000 umol/L reference P-gp
  })

  model({
    # Passive permeability coefficients: Table 2 reports them in nm/s, the model
    # uses dm/s (Table 1). 1 nm = 1e-8 dm.
    PACdm <- perm_apical_cytoplasm * 1e-8
    PBCdm <- perm_basolateral_cytoplasm * 1e-8

    # Total volumes accessible to drug (instantaneous lipid-aqueous
    # equilibrium; Eqs 11-13).
    VAtot <- v_apical + kp_apical_outer_leaflet * v_apical_outer_leaflet
    VBtot <- v_basolateral + kp_basolateral_outer_leaflet * v_basolateral_outer_leaflet
    VCtot <- v_cytoplasm + kp_inner_leaflet * v_inner_leaflet

    # Kinetic binding model (Tran et al. [36]; Eqs 6-10). The ODEs are written
    # in amount form in the paper and divided here by the total volume to give
    # the concentration rate. Only the apical inner leaflet (0.5 * VIL) binds
    # P-gp.
    d/dt(apical) <- (PACdm * sa_apical * (cytoplasm - apical) -
      kloss_unexplained * VAtot * apical + 0.5 * v_inner_leaflet * k_efflux_pgp * pgp_bound) / VAtot
    d/dt(cytoplasm) <- (PACdm * sa_apical * (apical - cytoplasm) +
      PBCdm * sa_basolateral * (basolateral - cytoplasm) - kloss_unexplained * VCtot * cytoplasm -
      0.5 * v_inner_leaflet * kon_pgp * kp_inner_leaflet * cytoplasm * pgp_unbound +
      0.5 * v_inner_leaflet * koff_pgp * pgp_bound) / VCtot
    d/dt(basolateral) <- (PBCdm * sa_basolateral * (cytoplasm - basolateral) -
      kloss_unexplained * VBtot * basolateral) / VBtot
    d/dt(pgp_unbound) <- -kon_pgp * kp_inner_leaflet * cytoplasm * pgp_unbound + (koff_pgp + k_efflux_pgp) * pgp_bound
    d/dt(pgp_bound) <- kon_pgp * kp_inner_leaflet * cytoplasm * pgp_unbound - (koff_pgp + k_efflux_pgp) * pgp_bound

    # Cumulative amount of drug effluxed by P-gp (Eqs 19-20): the measure of
    # P-gp activity. 0.5 * VIL is the apical inner-leaflet volume.
    d/dt(efflux) <- k_efflux_pgp * pgp_bound * 0.5 * v_inner_leaflet

    # Initial conditions (Eqs 14-18): all drug starts in the apical chamber,
    # all P-gp starts free.
    apical(0) <- apical0
    pgp_unbound(0) <- cpgp_total
  })
}
