Konnyu_2013_hiv_maturation_qsp <- function() {
  description <- paste(
    "QSP. In silico HIV-1 virion. First full reaction-kinetics model of HIV-1",
    "protease (PR)-catalysed proteolytic processing of the Gag and Gag-Pol",
    "polyproteins during virion maturation (Konnyu 2013). Mass-action /",
    "Michaelis-Menten competitive heteropolymer cleavage with a",
    "quasi-steady-state approximation for the enzyme-substrate complexes:",
    "94 ODE species (all canonical Gag and Gag-Pol fragments and processing",
    "intermediates, the 12 PR-containing dimer enzyme forms, the p66/p51",
    "reverse-transcriptase heterodimer, darunavir and its inhibited-enzyme",
    "complexes), 192 algebraic QSS enzyme-substrate complexes, and 40 fixed",
    "rate and Michaelis constants. Processing is initiated by auto-cleavage of",
    "the full-length Gag-Pol dimer; intermediate (C-terminally extended) PR",
    "dimers are catalytically active. Darunavir is encoded as the reversible",
    "inhibitor of active PR dimers (Table 1 binding constants); three further",
    "hypothetical inhibitor classes (PR-monomer, Gag-Pol-dimer and",
    "Gag-Pol-monomer binders) are present but switched off by default.",
    "Deterministic: no IIV and no residual error. Time in seconds;",
    "concentrations in mM. The default (drug-free) parameterisation reproduces",
    "a virion maturation time of ~30 min (Figure 2).",
    sep = " "
  )
  reference <- paste(
    "Konnyu B, Sadiq SK, Turanyi T, Hirmondo R, Muller B, Krausslich HG,",
    "Coveney PV, Muller V (2013). Gag-Pol Processing during HIV-1 Virion",
    "Maturation: A Systems Biology Approach. PLoS Comput Biol 9(6):e1003103.",
    "doi:10.1371/journal.pcbi.1003103. PMCID: PMC3675044.",
    "Model equations transcribed from the authors' deposited C source",
    "(Supplement Text S2: PRcleavage_konnyu_msb.c, released under GPLv3);",
    "parameter values from Table 1 and the accompanying parameters.dat.",
    sep = " "
  )
  vignette <- "Konnyu_2013_hiv_maturation_qsp"

  # Every state is a paper-mechanistic HIV-1 polyprotein fragment, PR-dimer
  # enzyme form, the RT heterodimer, darunavir or a drug/enzyme complex; none
  # maps onto a canonical PK compartment role. Names are the C source's
  # molecular-species names (fragments concatenate their start..end monomers,
  # e.g. CA_p2_NC spans CA-SP1-NC; dimers are M1dM2; dar_* are darunavir-bound
  # enzyme dimers; darunavir is the source's inhibitor "I").
  paper_specific_compartments <- c(
    "MA",
    "CA",
    "p2",
    "NC",
    "p1",
    "p6gag",
    "TPF",
    "p6pol",
    "PR",
    "p51",
    "p15",
    "INT",
    "p2_NC_TPF_p6pol_PR_p51_p15_INT",
    "CA_p2_NC",
    "PR_p51_p15",
    "PR_p51_p15_INT",
    "NC_TPF_p6pol_PR_p51_p15_INT",
    "p6pol_PR",
    "NC_TPF",
    "p2_NC_p1",
    "CA_p2_NC_p1",
    "p51_p15",
    "MA_CA_p2_NC_TPF_p6pol",
    "p1_p6gag",
    "TPF_p6pol_PR_p51",
    "NC_TPF_p6pol",
    "NC_TPF_p6pol_PR_p51_p15",
    "CA_p2_NC_TPF_p6pol_PR",
    "NC_TPF_p6pol_PR",
    "p2_NC_TPF_p6pol_PR_p51",
    "PR_p51",
    "p2_NC_TPF_p6pol_PR",
    "CA_p2_NC_TPF_p6pol_PR_p51_p15",
    "NC_p1",
    "CA_p2",
    "MA_CA_p2_NC",
    "CA_p2_NC_TPF",
    "p2_NC_TPF_p6pol_PR_p51_p15",
    "TPF_p6pol",
    "MA_CA_p2_NC_TPF",
    "p6pol_PR_p51_p15_INT",
    "p51_p15_INT",
    "TPF_p6pol_PR",
    "MA_CA_p2_NC_p1_p6gag",
    "CA_p2_NC_TPF_p6pol",
    "CA_p2_NC_TPF_p6pol_PR_p51",
    "p6pol_PR_p51_p15",
    "TPF_p6pol_PR_p51_p15_INT",
    "MA_CA_p2_NC_TPF_p6pol_PR",
    "p15_INT",
    "CA_p2_NC_p1_p6gag",
    "p2_NC_TPF_p6pol",
    "NC_TPF_p6pol_PR_p51",
    "MA_CA_p2",
    "TPF_p6pol_PR_p51_p15",
    "NC_p1_p6gag",
    "MA_CA_p2_NC_TPF_p6pol_PR_p51_p15",
    "CA_p2_NC_TPF_p6pol_PR_p51_p15_INT",
    "MA_CA",
    "p2_NC_p1_p6gag",
    "MA_CA_p2_NC_p1",
    "p6pol_PR_p51",
    "p2_NC_TPF",
    "MA_CA_p2_NC_TPF_p6pol_PR_p51",
    "MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT",
    "p2_NC",
    "PRdPR",
    "PRdPR_p51",
    "PRdPR_p51_p15",
    "PRdPR_p51_p15_INT",
    "PR_p51dPR_p51",
    "PR_p51dPR_p51_p15",
    "PR_p51dPR_p51_p15_INT",
    "PR_p51_p15dPR_p51_p15",
    "PR_p51_p15dPR_p51_p15_INT",
    "PR_p51_p15_INTdPR_p51_p15_INT",
    "MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdMA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT",
    "MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdPR_p51_p15_INT",
    "RT",
    "darunavir",
    "dar_PRdPR",
    "dar_PRdPR_p51",
    "dar_PRdPR_p51_p15",
    "dar_PRdPR_p51_p15_INT",
    "dar_PR_p51dPR_p51",
    "dar_PR_p51dPR_p51_p15",
    "dar_PR_p51dPR_p51_p15_INT",
    "dar_PR_p51_p15dPR_p51_p15",
    "dar_PR_p51_p15dPR_p51_p15_INT",
    "dar_PR_p51_p15_INTdPR_p51_p15_INT",
    "inhib_mono",
    "inhib_auto",
    "inhib_automono",
    "dummy"
  )

  paper_specific_parameters <- c(
    "GagPol0",
    "dimIka",
    "inhib_auto0",
    "inhib_automono0",
    "inhib_mono0",
    "onIka",
    "ondimIka"
  )
  units <- list(
    time = "s",
    dosing = "none (no drug is administered; the virion starts pre-loaded with Gag and Gag-Pol, and darunavir enters as an initial concentration dar0)",
    concentration = "mM"
  )

  covariateData <- list()

  population <- list(
    species = "in silico (single HIV-1 virion)",
    n_subjects = NA_integer_,
    disease_state = "HIV-1 infection; intra-virion Gag/Gag-Pol proteolytic maturation",
    notes = paste(
      "Not a patient population. Initial conditions reflect the molecular",
      "content of a single immature HIV-1 particle (radius 63 nm): 2280 Gag",
      "(3.619 mM) and 120 Gag-Pol (0.1905 mM) molecules, a 20:1 Gag:Gag-Pol",
      "ratio (ref 22). Cleavage-rate constants were measured in vitro on",
      "synthetic oligopeptides at pH ~5.5 (Table 1).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Konnyu 2013 Table 1 and the deposited C source (Text S2: parameters.dat
    # + PRcleavage_konnyu_msb.c). Time is in SECONDS; cleavage kcat in s^-1;
    # Michaelis constants KM in mM; association rate constants in mM^-1*s^-1;
    # dissociation rate constants in s^-1; concentrations in mM.
    #
    # Every value is FIXED: this is a forward simulation parameterised from
    # in vitro kinetic measurements, not a fitted population model. There is
    # no IIV and no residual error (the source reports none).
    #
    # The 13 cleavage sites are indexed h = 1..13 exactly as the C source's
    # rate/MM enums: 1 = NC/SP2, 2 = SP2/p6gag, 3 = MA/CA, 4 = CA/SP1,
    # 5 = SP1/NC, 6 = NC/TFP, 7 = TFP/p6pol, 8 = p6pol/PR, 9 = PR/p51,
    # 10 = p51/p15, 11 = p15/IN, 12 = internal (non-canonical) PR,
    # 13 = internal (non-canonical) CA. SP1 is the C source's p2, SP2 its p1.
    # =====================================================================

    # --- Catalytic rate constants kcat (s^-1); Table 1 "kcat" column ---
    kcat_nc_sp2  <- fixed(0.15)    ; label("kcat NC/SP2 cleavage (s^-1)")       # Table 1 kcat NC/SP2 = 0.15 (ref 16); parameters.dat k1
    kcat_sp2_p6gag  <- fixed(0.98)    ; label("kcat SP2/p6gag cleavage (s^-1)")    # Table 1 kcat SP2/p6gag = 0.98 (ref 16); parameters.dat k2
    kcat_ma_ca  <- fixed(6.8)     ; label("kcat MA/CA cleavage (s^-1)")        # Table 1 kcat MA/CA = 6.8 (ref 17); parameters.dat k3
    kcat_ca_sp1  <- fixed(0.09)    ; label("kcat CA/SP1 cleavage (s^-1)")       # Table 1 kcat CA/SP1 = 0.09 (ref 13); parameters.dat k4
    kcat_sp1_nc  <- fixed(3.7)     ; label("kcat SP1/NC cleavage (s^-1)")       # Table 1 kcat SP1/NC = 3.7 (ref 13); parameters.dat k5
    kcat_nc_tfp  <- fixed(1.9e-5)  ; label("kcat NC/TFP cleavage (s^-1)")       # Table 1 kcat NC/TFP = 1.9e-5 (ref 18, Text S1); parameters.dat k6
    kcat_tfp_p6pol  <- fixed(2.0e-4)  ; label("kcat TFP/p6pol cleavage (s^-1)")    # Table 1 kcat TFP/p6pol = 2.0e-4 (ref 18, Text S1); parameters.dat k7
    kcat_p6pol_pr  <- fixed(0.06)    ; label("kcat p6pol/PR cleavage (s^-1)")     # Table 1 kcat p6pol/PR = 0.06 (ref 13); parameters.dat k8
    kcat_pr_p51  <- fixed(1.5)     ; label("kcat PR/p51 cleavage (s^-1)")       # Table 1 kcat PR/p51 = 1.5 (ref 13); parameters.dat k9
    kcat_p51_p15 <- fixed(0.4)     ; label("kcat p51/p15 cleavage (s^-1)")      # Table 1 kcat p51/p15 = 0.4 (ref 13); parameters.dat k10
    kcat_p15_integrase <- fixed(1.2)     ; label("kcat p15/IN cleavage (s^-1)")       # Table 1 kcat p15/IN = 1.2 (ref 13); parameters.dat k11
    kcat_internal_pr <- fixed(2.85)    ; label("kcat internal PR self-cleavage (s^-1)") # Table 1 kcat in PR = 2.85 (ref 15); parameters.dat k12
    kcat_internal_ca <- fixed(0.0)     ; label("kcat internal CA non-canonical cleavage (s^-1)") # parameters.dat k13 = 0 (non-canonical CA cleavage switched off)
    kcat_autocleavage_gag_pol  <- fixed(1.0e-3)  ; label("kcat Gag-Pol dimer auto-cleavage (s^-1)") # Table 1 kcat auto-cleavage = 1e-3 (refs 7,8; mean of 1.3 and 0.7e-3); parameters.dat ko

    # --- Michaelis constants KM (mM); Table 1 "KM" column ---
    km_nc_sp2  <- fixed(0.17)   ; label("KM NC/SP2 (mM)")        # Table 1 KM NC/SP2 = 0.17 (ref 16)
    km_sp2_p6gag  <- fixed(1.2)    ; label("KM SP2/p6gag (mM)")     # Table 1 KM SP2/p6gag = 1.2 (ref 16)
    km_ma_ca  <- fixed(0.15)   ; label("KM MA/CA (mM)")         # Table 1 KM MA/CA = 0.15 (ref 17)
    km_ca_sp1  <- fixed(0.01)   ; label("KM CA/SP1 (mM)")        # Table 1 KM CA/SP1 = 0.01 (ref 13)
    km_sp1_nc  <- fixed(0.05)   ; label("KM SP1/NC (mM)")        # Table 1 KM SP1/NC = 0.05 (ref 13)
    km_nc_tfp  <- fixed(0.05)   ; label("KM NC/TFP (mM)")        # Table 1 KM NC/TFP = 0.05 (median of empirical KM; Text S1)
    km_tfp_p6pol  <- fixed(0.05)   ; label("KM TFP/p6pol (mM)")     # Table 1 KM TFP/p6pol = 0.05 (median of empirical KM; Text S1)
    km_p6pol_pr  <- fixed(0.0087) ; label("KM p6pol/PR (mM)")      # Table 1 KM p6pol/PR = 8.7e-3 (ref 13)
    km_pr_p51  <- fixed(0.07)   ; label("KM PR/p51 (mM)")        # Table 1 KM PR/p51 = 0.07 (ref 13)
    km_p51_p15 <- fixed(0.04)   ; label("KM p51/p15 (mM)")       # Table 1 KM p51/p15 = 0.04 (ref 13)
    km_p15_integrase <- fixed(0.006)  ; label("KM p15/IN (mM)")        # Table 1 KM p15/IN = 6.0e-3 (ref 13)
    km_internal_pr <- fixed(0.215)  ; label("KM internal PR self-cleavage (mM)") # Table 1 KM in PR = 0.215 (ref 15)
    km_internal_ca <- fixed(1000)   ; label("KM internal CA non-canonical cleavage (mM)") # parameters.dat KM13 = 1e3 (effectively inert; k13 = 0)

    # --- Enzyme dimerization association/dissociation (mM^-1*s^-1 / s^-1) ---
    kon_pr_homodimer <- fixed(1020)    ; label("Association rate, mature PR homodimer (mM^-1*s^-1)")        # Table 1 kass PRdPR = 1.02e3 (ref 19)
    koff_pr_homodimer <- fixed(2.15e-3) ; label("Dissociation rate, mature PR homodimer (s^-1)")            # Table 1 kdiss PRdPR = 2.15e-3 (ref 19)
    kon_intermediate_enzyme <- fixed(102)     ; label("Association rate, N-terminally free intermediate enzyme forms (mM^-1*s^-1)") # Table 1 kass IEF = 1.02e2 (assumed 10x weaker than PRdPR)
    koff_intermediate_enzyme <- fixed(2.15e-3) ; label("Dissociation rate, intermediate enzyme forms (s^-1)")      # Table 1 kdiss IEF = 2.15e-3
    kon_gag_pol <- fixed(10.2)    ; label("Association rate, full-length Gag-Pol / N-flanked dimers (mM^-1*s^-1)") # Table 1 kass Gag-Pol = 1.02e1 (assumed 100x weaker than PRdPR)
    koff_gag_pol <- fixed(2.15e-3) ; label("Dissociation rate, Gag-Pol / N-flanked dimers (s^-1)")     # Table 1 kdiss Gag-Pol = 2.15e-3
    kon_rt_heterodimer <- fixed(14)     ; label("Association rate, p66/p51 RT heterodimer (mM^-1*s^-1)")     # Table 1 kass RT = 14 (ref 87)
    koff_rt_heterodimer <- fixed(4.5e-3) ; label("Dissociation rate, p66/p51 RT heterodimer (s^-1)")         # Table 1 kdiss RT = 4.5e-3 (ref 87)

    # --- Darunavir (PR inhibitor binding active enzyme dimers) ---
    kon_darunavir_pr_dimer <- fixed(2200)    ; label("Darunavir association rate to active PR dimers (mM^-1*s^-1)") # Table 1 kass Darunavir = 2.2e3 (ref 43)
    koff_darunavir_pr_dimer <- fixed(7.8e-7)  ; label("Darunavir dissociation rate from active PR dimers (s^-1)")    # Table 1 kdiss Darunavir = 7.8e-7 (ref 43)

    # --- Hypothetical inhibitor classes, OFF by default (parameters.dat = 0) ---
    dimIka    <- fixed(0.0) ; label("Association rate, hypothetical PR-monomer inhibitor (mM^-1*s^-1)")        # parameters.dat dimIka = 0 (hypothetical; off)
    onIka     <- fixed(0.0) ; label("Association rate, hypothetical Gag-Pol-dimer (auto-cleavage) inhibitor (mM^-1*s^-1)") # parameters.dat onIka = 0 (hypothetical; off)
    ondimIka  <- fixed(0.0) ; label("Association rate, hypothetical Gag-Pol-monomer inhibitor (mM^-1*s^-1)")   # parameters.dat ondimIka = 0 (hypothetical; off)

    # --- Initial conditions (mM); Table 1 + Results "Time course" ---
    rbase_Gag    <- fixed(3.619)  ; label("Initial Gag concentration per virion (mM)")      # Table 1 / Results: 2280 Gag molecules in r=63 nm virion = 3.619 mM (ref 22)
    GagPol0 <- fixed(0.1905) ; label("Initial Gag-Pol concentration per virion (mM)")  # Table 1 / Results: 120 Gag-Pol molecules = 0.1905 mM (ref 22)
    rbase_darunavir    <- fixed(0.0)    ; label("Initial darunavir concentration (mM)")           # Default drug-free run (Figure 2); set > 0 to reproduce the Figure 7A dose-response
    inhib_auto0     <- fixed(0.0) ; label("Initial concentration of the hypothetical Gag-Pol-dimer (auto-cleavage) inhibitor (mM)")  # Off by default; set with onIka > 0 to reproduce the Figure 7A/7C auto-cleavage-inhibitor curves
    inhib_mono0     <- fixed(0.0) ; label("Initial concentration of the hypothetical PR-monomer inhibitor (mM)")                     # Off by default (parameters.dat dimI = 0)
    inhib_automono0 <- fixed(0.0) ; label("Initial concentration of the hypothetical Gag-Pol-monomer inhibitor (mM)")               # Off by default (parameters.dat ondimI = 0)
  })

  model({
    # --- R: competitive-cleavage denominator (sum over all uncleaved sites) ---
    Rdenom <- (MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_ma_ca)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_ca_sp1)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_sp1_nc)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_nc_tfp)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_tfp_p6pol)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_p6pol_pr)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_pr_p51)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_p51_p15)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_p15_integrase)+(MA_CA_p2_NC_p1_p6gag/km_ma_ca)+(MA_CA_p2_NC_p1_p6gag/km_ca_sp1)+(MA_CA_p2_NC_p1_p6gag/km_sp1_nc)+(MA_CA_p2_NC_p1_p6gag/km_nc_sp2)+(MA_CA_p2_NC_p1_p6gag/km_sp2_p6gag)+(CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_ca_sp1)+(CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_sp1_nc)+(CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_nc_tfp)+(CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_tfp_p6pol)+(CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_p6pol_pr)+(CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_pr_p51)+(CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_p51_p15)+(CA_p2_NC_TPF_p6pol_PR_p51_p15_INT/km_p15_integrase)+(MA_CA/km_ma_ca)+(p2_NC_TPF_p6pol_PR_p51_p15_INT/km_sp1_nc)+(p2_NC_TPF_p6pol_PR_p51_p15_INT/km_nc_tfp)+(p2_NC_TPF_p6pol_PR_p51_p15_INT/km_tfp_p6pol)+(p2_NC_TPF_p6pol_PR_p51_p15_INT/km_p6pol_pr)+(p2_NC_TPF_p6pol_PR_p51_p15_INT/km_pr_p51)+(p2_NC_TPF_p6pol_PR_p51_p15_INT/km_p51_p15)+(p2_NC_TPF_p6pol_PR_p51_p15_INT/km_p15_integrase)+(MA_CA_p2/km_ma_ca)+(MA_CA_p2/km_ca_sp1)+(NC_TPF_p6pol_PR_p51_p15_INT/km_nc_tfp)+(NC_TPF_p6pol_PR_p51_p15_INT/km_tfp_p6pol)+(NC_TPF_p6pol_PR_p51_p15_INT/km_p6pol_pr)+(NC_TPF_p6pol_PR_p51_p15_INT/km_pr_p51)+(NC_TPF_p6pol_PR_p51_p15_INT/km_p51_p15)+(NC_TPF_p6pol_PR_p51_p15_INT/km_p15_integrase)+(MA_CA_p2_NC/km_ma_ca)+(MA_CA_p2_NC/km_ca_sp1)+(MA_CA_p2_NC/km_sp1_nc)+(TPF_p6pol_PR_p51_p15_INT/km_tfp_p6pol)+(TPF_p6pol_PR_p51_p15_INT/km_p6pol_pr)+(TPF_p6pol_PR_p51_p15_INT/km_pr_p51)+(TPF_p6pol_PR_p51_p15_INT/km_p51_p15)+(TPF_p6pol_PR_p51_p15_INT/km_p15_integrase)+(MA_CA_p2_NC_TPF/km_ma_ca)+(MA_CA_p2_NC_TPF/km_ca_sp1)+(MA_CA_p2_NC_TPF/km_sp1_nc)+(MA_CA_p2_NC_TPF/km_nc_tfp)+(p6pol_PR_p51_p15_INT/km_p6pol_pr)+(p6pol_PR_p51_p15_INT/km_pr_p51)+(p6pol_PR_p51_p15_INT/km_p51_p15)+(p6pol_PR_p51_p15_INT/km_p15_integrase)+(MA_CA_p2_NC_TPF_p6pol/km_ma_ca)+(MA_CA_p2_NC_TPF_p6pol/km_ca_sp1)+(MA_CA_p2_NC_TPF_p6pol/km_sp1_nc)+(MA_CA_p2_NC_TPF_p6pol/km_nc_tfp)+(MA_CA_p2_NC_TPF_p6pol/km_tfp_p6pol)+(PR_p51_p15_INT/km_pr_p51)+(PR_p51_p15_INT/km_p51_p15)+(PR_p51_p15_INT/km_p15_integrase)+(MA_CA_p2_NC_TPF_p6pol_PR/km_ma_ca)+(MA_CA_p2_NC_TPF_p6pol_PR/km_ca_sp1)+(MA_CA_p2_NC_TPF_p6pol_PR/km_sp1_nc)+(MA_CA_p2_NC_TPF_p6pol_PR/km_nc_tfp)+(MA_CA_p2_NC_TPF_p6pol_PR/km_tfp_p6pol)+(MA_CA_p2_NC_TPF_p6pol_PR/km_p6pol_pr)+(p51_p15_INT/km_p51_p15)+(p51_p15_INT/km_p15_integrase)+(MA_CA_p2_NC_TPF_p6pol_PR_p51/km_ma_ca)+(MA_CA_p2_NC_TPF_p6pol_PR_p51/km_ca_sp1)+(MA_CA_p2_NC_TPF_p6pol_PR_p51/km_sp1_nc)+(MA_CA_p2_NC_TPF_p6pol_PR_p51/km_nc_tfp)+(MA_CA_p2_NC_TPF_p6pol_PR_p51/km_tfp_p6pol)+(MA_CA_p2_NC_TPF_p6pol_PR_p51/km_p6pol_pr)+(MA_CA_p2_NC_TPF_p6pol_PR_p51/km_pr_p51)+(p15_INT/km_p15_integrase)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15/km_ma_ca)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15/km_ca_sp1)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15/km_sp1_nc)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15/km_nc_tfp)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15/km_tfp_p6pol)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15/km_p6pol_pr)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15/km_pr_p51)+(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15/km_p51_p15)+(CA_p2_NC_p1_p6gag/km_ca_sp1)+(CA_p2_NC_p1_p6gag/km_sp1_nc)+(CA_p2_NC_p1_p6gag/km_nc_sp2)+(CA_p2_NC_p1_p6gag/km_sp2_p6gag)+(p2_NC_p1_p6gag/km_sp1_nc)+(p2_NC_p1_p6gag/km_nc_sp2)+(p2_NC_p1_p6gag/km_sp2_p6gag)+(NC_p1_p6gag/km_nc_sp2)+(NC_p1_p6gag/km_sp2_p6gag)+(p1_p6gag/km_sp2_p6gag)+(MA_CA_p2_NC_p1/km_ma_ca)+(MA_CA_p2_NC_p1/km_ca_sp1)+(MA_CA_p2_NC_p1/km_sp1_nc)+(MA_CA_p2_NC_p1/km_nc_sp2)+(CA_p2/km_ca_sp1)+(CA_p2_NC/km_ca_sp1)+(CA_p2_NC/km_sp1_nc)+(CA_p2_NC_TPF/km_ca_sp1)+(CA_p2_NC_TPF/km_sp1_nc)+(CA_p2_NC_TPF/km_nc_tfp)+(CA_p2_NC_TPF_p6pol/km_ca_sp1)+(CA_p2_NC_TPF_p6pol/km_sp1_nc)+(CA_p2_NC_TPF_p6pol/km_nc_tfp)+(CA_p2_NC_TPF_p6pol/km_tfp_p6pol)+(CA_p2_NC_TPF_p6pol_PR/km_ca_sp1)+(CA_p2_NC_TPF_p6pol_PR/km_sp1_nc)+(CA_p2_NC_TPF_p6pol_PR/km_nc_tfp)+(CA_p2_NC_TPF_p6pol_PR/km_tfp_p6pol)+(CA_p2_NC_TPF_p6pol_PR/km_p6pol_pr)+(CA_p2_NC_TPF_p6pol_PR_p51/km_ca_sp1)+(CA_p2_NC_TPF_p6pol_PR_p51/km_sp1_nc)+(CA_p2_NC_TPF_p6pol_PR_p51/km_nc_tfp)+(CA_p2_NC_TPF_p6pol_PR_p51/km_tfp_p6pol)+(CA_p2_NC_TPF_p6pol_PR_p51/km_p6pol_pr)+(CA_p2_NC_TPF_p6pol_PR_p51/km_pr_p51)+(CA_p2_NC_TPF_p6pol_PR_p51_p15/km_ca_sp1)+(CA_p2_NC_TPF_p6pol_PR_p51_p15/km_sp1_nc)+(CA_p2_NC_TPF_p6pol_PR_p51_p15/km_nc_tfp)+(CA_p2_NC_TPF_p6pol_PR_p51_p15/km_tfp_p6pol)+(CA_p2_NC_TPF_p6pol_PR_p51_p15/km_p6pol_pr)+(CA_p2_NC_TPF_p6pol_PR_p51_p15/km_pr_p51)+(CA_p2_NC_TPF_p6pol_PR_p51_p15/km_p51_p15)+(p2_NC/km_sp1_nc)+(p2_NC_TPF/km_sp1_nc)+(p2_NC_TPF/km_nc_tfp)+(p2_NC_TPF_p6pol/km_sp1_nc)+(p2_NC_TPF_p6pol/km_nc_tfp)+(p2_NC_TPF_p6pol/km_tfp_p6pol)+(p2_NC_TPF_p6pol_PR/km_sp1_nc)+(p2_NC_TPF_p6pol_PR/km_nc_tfp)+(p2_NC_TPF_p6pol_PR/km_tfp_p6pol)+(p2_NC_TPF_p6pol_PR/km_p6pol_pr)+(p2_NC_TPF_p6pol_PR_p51/km_sp1_nc)+(p2_NC_TPF_p6pol_PR_p51/km_nc_tfp)+(p2_NC_TPF_p6pol_PR_p51/km_tfp_p6pol)+(p2_NC_TPF_p6pol_PR_p51/km_p6pol_pr)+(p2_NC_TPF_p6pol_PR_p51/km_pr_p51)+(p2_NC_TPF_p6pol_PR_p51_p15/km_sp1_nc)+(p2_NC_TPF_p6pol_PR_p51_p15/km_nc_tfp)+(p2_NC_TPF_p6pol_PR_p51_p15/km_tfp_p6pol)+(p2_NC_TPF_p6pol_PR_p51_p15/km_p6pol_pr)+(p2_NC_TPF_p6pol_PR_p51_p15/km_pr_p51)+(p2_NC_TPF_p6pol_PR_p51_p15/km_p51_p15)+(NC_TPF/km_nc_tfp)+(NC_TPF_p6pol/km_nc_tfp)+(NC_TPF_p6pol/km_tfp_p6pol)+(NC_TPF_p6pol_PR/km_nc_tfp)+(NC_TPF_p6pol_PR/km_tfp_p6pol)+(NC_TPF_p6pol_PR/km_p6pol_pr)+(NC_TPF_p6pol_PR_p51/km_nc_tfp)+(NC_TPF_p6pol_PR_p51/km_tfp_p6pol)+(NC_TPF_p6pol_PR_p51/km_p6pol_pr)+(NC_TPF_p6pol_PR_p51/km_pr_p51)+(NC_TPF_p6pol_PR_p51_p15/km_nc_tfp)+(NC_TPF_p6pol_PR_p51_p15/km_tfp_p6pol)+(NC_TPF_p6pol_PR_p51_p15/km_p6pol_pr)+(NC_TPF_p6pol_PR_p51_p15/km_pr_p51)+(NC_TPF_p6pol_PR_p51_p15/km_p51_p15)+(TPF_p6pol/km_tfp_p6pol)+(TPF_p6pol_PR/km_tfp_p6pol)+(TPF_p6pol_PR/km_p6pol_pr)+(TPF_p6pol_PR_p51/km_tfp_p6pol)+(TPF_p6pol_PR_p51/km_p6pol_pr)+(TPF_p6pol_PR_p51/km_pr_p51)+(TPF_p6pol_PR_p51_p15/km_tfp_p6pol)+(TPF_p6pol_PR_p51_p15/km_p6pol_pr)+(TPF_p6pol_PR_p51_p15/km_pr_p51)+(TPF_p6pol_PR_p51_p15/km_p51_p15)+(p6pol_PR/km_p6pol_pr)+(p6pol_PR_p51/km_p6pol_pr)+(p6pol_PR_p51/km_pr_p51)+(p6pol_PR_p51_p15/km_p6pol_pr)+(p6pol_PR_p51_p15/km_pr_p51)+(p6pol_PR_p51_p15/km_p51_p15)+(PR_p51/km_pr_p51)+(PR_p51_p15/km_pr_p51)+(PR_p51_p15/km_p51_p15)+(p51_p15/km_p51_p15)+(CA_p2_NC_p1/km_ca_sp1)+(CA_p2_NC_p1/km_sp1_nc)+(CA_p2_NC_p1/km_nc_sp2)+(p2_NC_p1/km_sp1_nc)+(p2_NC_p1/km_nc_sp2)+(NC_p1/km_nc_sp2)+(PR/km_internal_pr)+(CA/km_internal_ca)

    # --- tPRd: total active (N-terminally free) PR-containing dimer enzyme ---
    tPRd <- PRdPR + PRdPR_p51 + PRdPR_p51_p15 + PRdPR_p51_p15_INT + PR_p51dPR_p51 + PR_p51dPR_p51_p15 + PR_p51dPR_p51_p15_INT + PR_p51_p15dPR_p51_p15 + PR_p51_p15dPR_p51_p15_INT + PR_p51_p15_INTdPR_p51_p15_INT

    # --- QSS enzyme-substrate complexes (algebraic) ---
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_3 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_ma_ca*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_4 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_5 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_6 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_7 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_8 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_9 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_pr_p51*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_10 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_p51_p15*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_11 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_p15_integrase*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_p1_p6gag_3 <- (tPRd*MA_CA_p2_NC_p1_p6gag)/(km_ma_ca*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_p1_p6gag_4 <- (tPRd*MA_CA_p2_NC_p1_p6gag)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_p1_p6gag_5 <- (tPRd*MA_CA_p2_NC_p1_p6gag)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_p1_p6gag_1 <- (tPRd*MA_CA_p2_NC_p1_p6gag)/(km_nc_sp2*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_p1_p6gag_2 <- (tPRd*MA_CA_p2_NC_p1_p6gag)/(km_sp2_p6gag*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_4 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_5 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_6 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_7 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_8 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_9 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_pr_p51*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_10 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_p51_p15*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_11 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_p15_integrase*(1.0+Rdenom))
    tPRd_MA_CA_3 <- (tPRd*MA_CA)/(km_ma_ca*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_5 <- (tPRd*p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_6 <- (tPRd*p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_7 <- (tPRd*p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_8 <- (tPRd*p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_9 <- (tPRd*p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_pr_p51*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_10 <- (tPRd*p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_p51_p15*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_11 <- (tPRd*p2_NC_TPF_p6pol_PR_p51_p15_INT)/(km_p15_integrase*(1.0+Rdenom))
    tPRd_MA_CA_p2_3 <- (tPRd*MA_CA_p2)/(km_ma_ca*(1.0+Rdenom))
    tPRd_MA_CA_p2_4 <- (tPRd*MA_CA_p2)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_p51_p15_INT_6 <- (tPRd*NC_TPF_p6pol_PR_p51_p15_INT)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_p51_p15_INT_7 <- (tPRd*NC_TPF_p6pol_PR_p51_p15_INT)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_p51_p15_INT_8 <- (tPRd*NC_TPF_p6pol_PR_p51_p15_INT)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_p51_p15_INT_9 <- (tPRd*NC_TPF_p6pol_PR_p51_p15_INT)/(km_pr_p51*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_p51_p15_INT_10 <- (tPRd*NC_TPF_p6pol_PR_p51_p15_INT)/(km_p51_p15*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_p51_p15_INT_11 <- (tPRd*NC_TPF_p6pol_PR_p51_p15_INT)/(km_p15_integrase*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_3 <- (tPRd*MA_CA_p2_NC)/(km_ma_ca*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_4 <- (tPRd*MA_CA_p2_NC)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_5 <- (tPRd*MA_CA_p2_NC)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_TPF_p6pol_PR_p51_p15_INT_7 <- (tPRd*TPF_p6pol_PR_p51_p15_INT)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_TPF_p6pol_PR_p51_p15_INT_8 <- (tPRd*TPF_p6pol_PR_p51_p15_INT)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_TPF_p6pol_PR_p51_p15_INT_9 <- (tPRd*TPF_p6pol_PR_p51_p15_INT)/(km_pr_p51*(1.0+Rdenom))
    tPRd_TPF_p6pol_PR_p51_p15_INT_10 <- (tPRd*TPF_p6pol_PR_p51_p15_INT)/(km_p51_p15*(1.0+Rdenom))
    tPRd_TPF_p6pol_PR_p51_p15_INT_11 <- (tPRd*TPF_p6pol_PR_p51_p15_INT)/(km_p15_integrase*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_3 <- (tPRd*MA_CA_p2_NC_TPF)/(km_ma_ca*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_4 <- (tPRd*MA_CA_p2_NC_TPF)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_5 <- (tPRd*MA_CA_p2_NC_TPF)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_6 <- (tPRd*MA_CA_p2_NC_TPF)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_p6pol_PR_p51_p15_INT_8 <- (tPRd*p6pol_PR_p51_p15_INT)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_p6pol_PR_p51_p15_INT_9 <- (tPRd*p6pol_PR_p51_p15_INT)/(km_pr_p51*(1.0+Rdenom))
    tPRd_p6pol_PR_p51_p15_INT_10 <- (tPRd*p6pol_PR_p51_p15_INT)/(km_p51_p15*(1.0+Rdenom))
    tPRd_p6pol_PR_p51_p15_INT_11 <- (tPRd*p6pol_PR_p51_p15_INT)/(km_p15_integrase*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_3 <- (tPRd*MA_CA_p2_NC_TPF_p6pol)/(km_ma_ca*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_4 <- (tPRd*MA_CA_p2_NC_TPF_p6pol)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_5 <- (tPRd*MA_CA_p2_NC_TPF_p6pol)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_6 <- (tPRd*MA_CA_p2_NC_TPF_p6pol)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_7 <- (tPRd*MA_CA_p2_NC_TPF_p6pol)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_PR_p51_p15_INT_9 <- (tPRd*PR_p51_p15_INT)/(km_pr_p51*(1.0+Rdenom))
    tPRd_PR_p51_p15_INT_10 <- (tPRd*PR_p51_p15_INT)/(km_p51_p15*(1.0+Rdenom))
    tPRd_PR_p51_p15_INT_11 <- (tPRd*PR_p51_p15_INT)/(km_p15_integrase*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_3 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR)/(km_ma_ca*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_4 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_5 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_6 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_7 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_8 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_p51_p15_INT_10 <- (tPRd*p51_p15_INT)/(km_p51_p15*(1.0+Rdenom))
    tPRd_p51_p15_INT_11 <- (tPRd*p51_p15_INT)/(km_p15_integrase*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_3 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51)/(km_ma_ca*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_4 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_5 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_6 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_7 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_8 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_9 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51)/(km_pr_p51*(1.0+Rdenom))
    tPRd_p15_INT_11 <- (tPRd*p15_INT)/(km_p15_integrase*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_3 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15)/(km_ma_ca*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_4 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_5 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_6 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_7 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_8 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_9 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15)/(km_pr_p51*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_10 <- (tPRd*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15)/(km_p51_p15*(1.0+Rdenom))
    tPRd_CA_p2_NC_p1_p6gag_4 <- (tPRd*CA_p2_NC_p1_p6gag)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_CA_p2_NC_p1_p6gag_5 <- (tPRd*CA_p2_NC_p1_p6gag)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_CA_p2_NC_p1_p6gag_1 <- (tPRd*CA_p2_NC_p1_p6gag)/(km_nc_sp2*(1.0+Rdenom))
    tPRd_CA_p2_NC_p1_p6gag_2 <- (tPRd*CA_p2_NC_p1_p6gag)/(km_sp2_p6gag*(1.0+Rdenom))
    tPRd_p2_NC_p1_p6gag_5 <- (tPRd*p2_NC_p1_p6gag)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_p2_NC_p1_p6gag_1 <- (tPRd*p2_NC_p1_p6gag)/(km_nc_sp2*(1.0+Rdenom))
    tPRd_p2_NC_p1_p6gag_2 <- (tPRd*p2_NC_p1_p6gag)/(km_sp2_p6gag*(1.0+Rdenom))
    tPRd_NC_p1_p6gag_1 <- (tPRd*NC_p1_p6gag)/(km_nc_sp2*(1.0+Rdenom))
    tPRd_NC_p1_p6gag_2 <- (tPRd*NC_p1_p6gag)/(km_sp2_p6gag*(1.0+Rdenom))
    tPRd_p1_p6gag_2 <- (tPRd*p1_p6gag)/(km_sp2_p6gag*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_p1_3 <- (tPRd*MA_CA_p2_NC_p1)/(km_ma_ca*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_p1_4 <- (tPRd*MA_CA_p2_NC_p1)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_p1_5 <- (tPRd*MA_CA_p2_NC_p1)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_MA_CA_p2_NC_p1_1 <- (tPRd*MA_CA_p2_NC_p1)/(km_nc_sp2*(1.0+Rdenom))
    tPRd_CA_p2_4 <- (tPRd*CA_p2)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_CA_p2_NC_4 <- (tPRd*CA_p2_NC)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_CA_p2_NC_5 <- (tPRd*CA_p2_NC)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_4 <- (tPRd*CA_p2_NC_TPF)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_5 <- (tPRd*CA_p2_NC_TPF)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_6 <- (tPRd*CA_p2_NC_TPF)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_4 <- (tPRd*CA_p2_NC_TPF_p6pol)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_5 <- (tPRd*CA_p2_NC_TPF_p6pol)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_6 <- (tPRd*CA_p2_NC_TPF_p6pol)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_7 <- (tPRd*CA_p2_NC_TPF_p6pol)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_4 <- (tPRd*CA_p2_NC_TPF_p6pol_PR)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_5 <- (tPRd*CA_p2_NC_TPF_p6pol_PR)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_6 <- (tPRd*CA_p2_NC_TPF_p6pol_PR)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_7 <- (tPRd*CA_p2_NC_TPF_p6pol_PR)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_8 <- (tPRd*CA_p2_NC_TPF_p6pol_PR)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_4 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_5 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_6 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_7 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_8 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_9 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51)/(km_pr_p51*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_4 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51_p15)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_5 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51_p15)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_6 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51_p15)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_7 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51_p15)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_8 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51_p15)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_9 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51_p15)/(km_pr_p51*(1.0+Rdenom))
    tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_10 <- (tPRd*CA_p2_NC_TPF_p6pol_PR_p51_p15)/(km_p51_p15*(1.0+Rdenom))
    tPRd_p2_NC_5 <- (tPRd*p2_NC)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_p2_NC_TPF_5 <- (tPRd*p2_NC_TPF)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_p2_NC_TPF_6 <- (tPRd*p2_NC_TPF)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_5 <- (tPRd*p2_NC_TPF_p6pol)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_6 <- (tPRd*p2_NC_TPF_p6pol)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_7 <- (tPRd*p2_NC_TPF_p6pol)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_5 <- (tPRd*p2_NC_TPF_p6pol_PR)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_6 <- (tPRd*p2_NC_TPF_p6pol_PR)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_7 <- (tPRd*p2_NC_TPF_p6pol_PR)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_8 <- (tPRd*p2_NC_TPF_p6pol_PR)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_5 <- (tPRd*p2_NC_TPF_p6pol_PR_p51)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_6 <- (tPRd*p2_NC_TPF_p6pol_PR_p51)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_7 <- (tPRd*p2_NC_TPF_p6pol_PR_p51)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_8 <- (tPRd*p2_NC_TPF_p6pol_PR_p51)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_9 <- (tPRd*p2_NC_TPF_p6pol_PR_p51)/(km_pr_p51*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_p15_5 <- (tPRd*p2_NC_TPF_p6pol_PR_p51_p15)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_p15_6 <- (tPRd*p2_NC_TPF_p6pol_PR_p51_p15)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_p15_7 <- (tPRd*p2_NC_TPF_p6pol_PR_p51_p15)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_p15_8 <- (tPRd*p2_NC_TPF_p6pol_PR_p51_p15)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_p15_9 <- (tPRd*p2_NC_TPF_p6pol_PR_p51_p15)/(km_pr_p51*(1.0+Rdenom))
    tPRd_p2_NC_TPF_p6pol_PR_p51_p15_10 <- (tPRd*p2_NC_TPF_p6pol_PR_p51_p15)/(km_p51_p15*(1.0+Rdenom))
    tPRd_NC_TPF_6 <- (tPRd*NC_TPF)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_6 <- (tPRd*NC_TPF_p6pol)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_7 <- (tPRd*NC_TPF_p6pol)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_6 <- (tPRd*NC_TPF_p6pol_PR)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_7 <- (tPRd*NC_TPF_p6pol_PR)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_8 <- (tPRd*NC_TPF_p6pol_PR)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_p51_6 <- (tPRd*NC_TPF_p6pol_PR_p51)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_p51_7 <- (tPRd*NC_TPF_p6pol_PR_p51)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_p51_8 <- (tPRd*NC_TPF_p6pol_PR_p51)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_p51_9 <- (tPRd*NC_TPF_p6pol_PR_p51)/(km_pr_p51*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_p51_p15_6 <- (tPRd*NC_TPF_p6pol_PR_p51_p15)/(km_nc_tfp*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_p51_p15_7 <- (tPRd*NC_TPF_p6pol_PR_p51_p15)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_p51_p15_8 <- (tPRd*NC_TPF_p6pol_PR_p51_p15)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_p51_p15_9 <- (tPRd*NC_TPF_p6pol_PR_p51_p15)/(km_pr_p51*(1.0+Rdenom))
    tPRd_NC_TPF_p6pol_PR_p51_p15_10 <- (tPRd*NC_TPF_p6pol_PR_p51_p15)/(km_p51_p15*(1.0+Rdenom))
    tPRd_TPF_p6pol_7 <- (tPRd*TPF_p6pol)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_TPF_p6pol_PR_7 <- (tPRd*TPF_p6pol_PR)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_TPF_p6pol_PR_8 <- (tPRd*TPF_p6pol_PR)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_TPF_p6pol_PR_p51_7 <- (tPRd*TPF_p6pol_PR_p51)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_TPF_p6pol_PR_p51_8 <- (tPRd*TPF_p6pol_PR_p51)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_TPF_p6pol_PR_p51_9 <- (tPRd*TPF_p6pol_PR_p51)/(km_pr_p51*(1.0+Rdenom))
    tPRd_TPF_p6pol_PR_p51_p15_7 <- (tPRd*TPF_p6pol_PR_p51_p15)/(km_tfp_p6pol*(1.0+Rdenom))
    tPRd_TPF_p6pol_PR_p51_p15_8 <- (tPRd*TPF_p6pol_PR_p51_p15)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_TPF_p6pol_PR_p51_p15_9 <- (tPRd*TPF_p6pol_PR_p51_p15)/(km_pr_p51*(1.0+Rdenom))
    tPRd_TPF_p6pol_PR_p51_p15_10 <- (tPRd*TPF_p6pol_PR_p51_p15)/(km_p51_p15*(1.0+Rdenom))
    tPRd_p6pol_PR_8 <- (tPRd*p6pol_PR)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_p6pol_PR_p51_8 <- (tPRd*p6pol_PR_p51)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_p6pol_PR_p51_9 <- (tPRd*p6pol_PR_p51)/(km_pr_p51*(1.0+Rdenom))
    tPRd_p6pol_PR_p51_p15_8 <- (tPRd*p6pol_PR_p51_p15)/(km_p6pol_pr*(1.0+Rdenom))
    tPRd_p6pol_PR_p51_p15_9 <- (tPRd*p6pol_PR_p51_p15)/(km_pr_p51*(1.0+Rdenom))
    tPRd_p6pol_PR_p51_p15_10 <- (tPRd*p6pol_PR_p51_p15)/(km_p51_p15*(1.0+Rdenom))
    tPRd_PR_p51_9 <- (tPRd*PR_p51)/(km_pr_p51*(1.0+Rdenom))
    tPRd_PR_p51_p15_9 <- (tPRd*PR_p51_p15)/(km_pr_p51*(1.0+Rdenom))
    tPRd_PR_p51_p15_10 <- (tPRd*PR_p51_p15)/(km_p51_p15*(1.0+Rdenom))
    tPRd_p51_p15_10 <- (tPRd*p51_p15)/(km_p51_p15*(1.0+Rdenom))
    tPRd_CA_p2_NC_p1_4 <- (tPRd*CA_p2_NC_p1)/(km_ca_sp1*(1.0+Rdenom))
    tPRd_CA_p2_NC_p1_5 <- (tPRd*CA_p2_NC_p1)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_CA_p2_NC_p1_1 <- (tPRd*CA_p2_NC_p1)/(km_nc_sp2*(1.0+Rdenom))
    tPRd_p2_NC_p1_5 <- (tPRd*p2_NC_p1)/(km_sp1_nc*(1.0+Rdenom))
    tPRd_p2_NC_p1_1 <- (tPRd*p2_NC_p1)/(km_nc_sp2*(1.0+Rdenom))
    tPRd_NC_p1_1 <- (tPRd*NC_p1)/(km_nc_sp2*(1.0+Rdenom))
    tPRd_PR_12 <- (tPRd*PR)/(km_internal_pr*(1.0+Rdenom))
    tPRd_CA_13 <- (tPRd*CA)/(km_internal_ca*(1.0+Rdenom))

    # --- species ODEs ---
    d/dt(MA) <- (kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_3)+(kcat_ma_ca*tPRd_MA_CA_p2_NC_p1_p6gag_3)+(kcat_ma_ca*tPRd_MA_CA_3)+(kcat_ma_ca*tPRd_MA_CA_p2_3)+(kcat_ma_ca*tPRd_MA_CA_p2_NC_3)+(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_3)+(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_p6pol_3)+(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_3)+(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_3)+(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_3)+(kcat_ma_ca*tPRd_MA_CA_p2_NC_p1_3)
    d/dt(CA) <- (kcat_ca_sp1*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_4)+(kcat_ma_ca*tPRd_MA_CA_3)+(kcat_ca_sp1*tPRd_CA_p2_NC_p1_p6gag_4)+(kcat_ca_sp1*tPRd_CA_p2_4)+(kcat_ca_sp1*tPRd_CA_p2_NC_4)+(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_4)+(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_p6pol_4)+(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_p6pol_PR_4)+(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_4)+(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_4)+(kcat_ca_sp1*tPRd_CA_p2_NC_p1_4)-(kcat_internal_ca*tPRd_CA_13)
    d/dt(p2) <- (kcat_sp1_nc*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_5)+(kcat_ca_sp1*tPRd_MA_CA_p2_4)+(kcat_sp1_nc*tPRd_p2_NC_p1_p6gag_5)+(kcat_ca_sp1*tPRd_CA_p2_4)+(kcat_sp1_nc*tPRd_p2_NC_5)+(kcat_sp1_nc*tPRd_p2_NC_TPF_5)+(kcat_sp1_nc*tPRd_p2_NC_TPF_p6pol_5)+(kcat_sp1_nc*tPRd_p2_NC_TPF_p6pol_PR_5)+(kcat_sp1_nc*tPRd_p2_NC_TPF_p6pol_PR_p51_5)+(kcat_sp1_nc*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_5)+(kcat_sp1_nc*tPRd_p2_NC_p1_5)
    d/dt(NC) <- (kcat_nc_tfp*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_6)+(kcat_sp1_nc*tPRd_MA_CA_p2_NC_5)+(kcat_nc_sp2*tPRd_NC_p1_p6gag_1)+(kcat_sp1_nc*tPRd_CA_p2_NC_5)+(kcat_sp1_nc*tPRd_p2_NC_5)+(kcat_nc_tfp*tPRd_NC_TPF_6)+(kcat_nc_tfp*tPRd_NC_TPF_p6pol_6)+(kcat_nc_tfp*tPRd_NC_TPF_p6pol_PR_6)+(kcat_nc_tfp*tPRd_NC_TPF_p6pol_PR_p51_6)+(kcat_nc_tfp*tPRd_NC_TPF_p6pol_PR_p51_p15_6)+(kcat_nc_sp2*tPRd_NC_p1_1)
    d/dt(p1) <- (kcat_sp2_p6gag*tPRd_p1_p6gag_2)+(kcat_nc_sp2*tPRd_MA_CA_p2_NC_p1_1)+(kcat_nc_sp2*tPRd_CA_p2_NC_p1_1)+(kcat_nc_sp2*tPRd_p2_NC_p1_1)+(kcat_nc_sp2*tPRd_NC_p1_1)
    d/dt(p6gag) <- (kcat_sp2_p6gag*tPRd_MA_CA_p2_NC_p1_p6gag_2)+(kcat_sp2_p6gag*tPRd_CA_p2_NC_p1_p6gag_2)+(kcat_sp2_p6gag*tPRd_p2_NC_p1_p6gag_2)+(kcat_sp2_p6gag*tPRd_NC_p1_p6gag_2)+(kcat_sp2_p6gag*tPRd_p1_p6gag_2)
    d/dt(TPF) <- (kcat_tfp_p6pol*tPRd_TPF_p6pol_PR_p51_p15_INT_7)+(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_6)+(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_6)+(kcat_nc_tfp*tPRd_p2_NC_TPF_6)+(kcat_nc_tfp*tPRd_NC_TPF_6)+(kcat_tfp_p6pol*tPRd_TPF_p6pol_7)+(kcat_tfp_p6pol*tPRd_TPF_p6pol_PR_7)+(kcat_tfp_p6pol*tPRd_TPF_p6pol_PR_p51_7)+(kcat_tfp_p6pol*tPRd_TPF_p6pol_PR_p51_p15_7)
    d/dt(p6pol) <- (kcat_p6pol_pr*tPRd_p6pol_PR_p51_p15_INT_8)+(kcat_tfp_p6pol*tPRd_MA_CA_p2_NC_TPF_p6pol_7)+(kcat_tfp_p6pol*tPRd_CA_p2_NC_TPF_p6pol_7)+(kcat_tfp_p6pol*tPRd_p2_NC_TPF_p6pol_7)+(kcat_tfp_p6pol*tPRd_NC_TPF_p6pol_7)+(kcat_tfp_p6pol*tPRd_TPF_p6pol_7)+(kcat_p6pol_pr*tPRd_p6pol_PR_8)+(kcat_p6pol_pr*tPRd_p6pol_PR_p51_8)+(kcat_p6pol_pr*tPRd_p6pol_PR_p51_p15_8)
    d/dt(PR) <- (kcat_pr_p51*tPRd_PR_p51_p15_INT_9)+(kcat_p6pol_pr*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_8)+(kcat_p6pol_pr*tPRd_CA_p2_NC_TPF_p6pol_PR_8)+(kcat_p6pol_pr*tPRd_p2_NC_TPF_p6pol_PR_8)+(kcat_p6pol_pr*tPRd_NC_TPF_p6pol_PR_8)+(kcat_p6pol_pr*tPRd_TPF_p6pol_PR_8)+(kcat_p6pol_pr*tPRd_p6pol_PR_8)+(kcat_pr_p51*tPRd_PR_p51_9)+(kcat_pr_p51*tPRd_PR_p51_p15_9)-(kcat_internal_pr*tPRd_PR_12)-2.0*(kon_pr_homodimer*PR*PR)+2.0*(koff_pr_homodimer*PRdPR)-(kon_intermediate_enzyme*PR*PR_p51)+(koff_intermediate_enzyme*PRdPR_p51)-(kon_intermediate_enzyme*PR*PR_p51_p15)+(koff_intermediate_enzyme*PRdPR_p51_p15)-(kon_intermediate_enzyme*PR*PR_p51_p15_INT)+(koff_intermediate_enzyme*PRdPR_p51_p15_INT)-(dimIka*inhib_mono*PR)
    d/dt(p51) <- (kcat_p51_p15*tPRd_p51_p15_INT_10)+(kcat_pr_p51*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_9)+(kcat_pr_p51*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_9)+(kcat_pr_p51*tPRd_p2_NC_TPF_p6pol_PR_p51_9)+(kcat_pr_p51*tPRd_NC_TPF_p6pol_PR_p51_9)+(kcat_pr_p51*tPRd_TPF_p6pol_PR_p51_9)+(kcat_pr_p51*tPRd_p6pol_PR_p51_9)+(kcat_pr_p51*tPRd_PR_p51_9)+(kcat_p51_p15*tPRd_p51_p15_10)+(koff_rt_heterodimer*RT)-(kon_rt_heterodimer*p51_p15*p51)
    d/dt(p15) <- (kcat_p15_integrase*tPRd_p15_INT_11)+(kcat_p51_p15*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_10)+(kcat_p51_p15*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_10)+(kcat_p51_p15*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_10)+(kcat_p51_p15*tPRd_NC_TPF_p6pol_PR_p51_p15_10)+(kcat_p51_p15*tPRd_TPF_p6pol_PR_p51_p15_10)+(kcat_p51_p15*tPRd_p6pol_PR_p51_p15_10)+(kcat_p51_p15*tPRd_PR_p51_p15_10)+(kcat_p51_p15*tPRd_p51_p15_10)
    d/dt(INT) <- (kcat_p15_integrase*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_11)+(kcat_p15_integrase*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_11)+(kcat_p15_integrase*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_11)+(kcat_p15_integrase*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_11)+(kcat_p15_integrase*tPRd_TPF_p6pol_PR_p51_p15_INT_11)+(kcat_p15_integrase*tPRd_p6pol_PR_p51_p15_INT_11)+(kcat_p15_integrase*tPRd_PR_p51_p15_INT_11)+(kcat_p15_integrase*tPRd_p51_p15_INT_11)+(kcat_p15_integrase*tPRd_p15_INT_11)
    d/dt(p2_NC_TPF_p6pol_PR_p51_p15_INT) <- (kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_4)+(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_4)-(kcat_sp1_nc*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_5)-(kcat_nc_tfp*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_6)-(kcat_tfp_p6pol*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_7)-(kcat_p6pol_pr*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_8)-(kcat_pr_p51*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_9)-(kcat_p51_p15*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_10)-(kcat_p15_integrase*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_11)
    d/dt(CA_p2_NC) <- (kcat_nc_tfp*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_6)+(kcat_ma_ca*tPRd_MA_CA_p2_NC_3)+(kcat_nc_sp2*tPRd_CA_p2_NC_p1_p6gag_1)+(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_6)+(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_p6pol_6)+(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_p6pol_PR_6)+(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_6)+(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_6)+(kcat_nc_sp2*tPRd_CA_p2_NC_p1_1)-(kcat_ca_sp1*tPRd_CA_p2_NC_4)-(kcat_sp1_nc*tPRd_CA_p2_NC_5)
    d/dt(PR_p51_p15) <- (kcat_p15_integrase*tPRd_PR_p51_p15_INT_11)+(kcat_p6pol_pr*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_8)+(kcat_p6pol_pr*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_8)+(kcat_p6pol_pr*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_8)+(kcat_p6pol_pr*tPRd_NC_TPF_p6pol_PR_p51_p15_8)+(kcat_p6pol_pr*tPRd_TPF_p6pol_PR_p51_p15_8)+(kcat_p6pol_pr*tPRd_p6pol_PR_p51_p15_8)-(kcat_pr_p51*tPRd_PR_p51_p15_9)-(kcat_p51_p15*tPRd_PR_p51_p15_10)-(kon_intermediate_enzyme*PR*PR_p51_p15)+(koff_intermediate_enzyme*PRdPR_p51_p15)-(kon_intermediate_enzyme*PR_p51*PR_p51_p15)+(koff_intermediate_enzyme*PR_p51dPR_p51_p15)-2.0*(kon_intermediate_enzyme*PR_p51_p15*PR_p51_p15)+2.0*(koff_intermediate_enzyme*PR_p51_p15dPR_p51_p15)-(kon_intermediate_enzyme*PR_p51_p15*PR_p51_p15_INT)+(koff_intermediate_enzyme*PR_p51_p15dPR_p51_p15_INT)-(dimIka*inhib_mono*PR_p51_p15)
    d/dt(PR_p51_p15_INT) <- (kcat_p6pol_pr*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_8)+(kcat_p6pol_pr*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_8)+(kcat_p6pol_pr*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_8)+(kcat_p6pol_pr*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_8)+(kcat_p6pol_pr*tPRd_TPF_p6pol_PR_p51_p15_INT_8)+(kcat_p6pol_pr*tPRd_p6pol_PR_p51_p15_INT_8)-(kcat_pr_p51*tPRd_PR_p51_p15_INT_9)-(kcat_p51_p15*tPRd_PR_p51_p15_INT_10)-(kcat_p15_integrase*tPRd_PR_p51_p15_INT_11)-(kon_intermediate_enzyme*PR*PR_p51_p15_INT)+(koff_intermediate_enzyme*PRdPR_p51_p15_INT)-(kon_intermediate_enzyme*PR_p51*PR_p51_p15_INT)+(koff_intermediate_enzyme*PR_p51dPR_p51_p15_INT)-(kon_intermediate_enzyme*PR_p51_p15*PR_p51_p15_INT)+(koff_intermediate_enzyme*PR_p51_p15dPR_p51_p15_INT)-2.0*(kon_intermediate_enzyme*PR_p51_p15_INT*PR_p51_p15_INT)+2.0*(koff_intermediate_enzyme*PR_p51_p15_INTdPR_p51_p15_INT)-(kon_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT*PR_p51_p15_INT)+(koff_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdPR_p51_p15_INT)-(dimIka*inhib_mono*PR_p51_p15_INT)-(ondimIka*inhib_automono*PR_p51_p15_INT)
    d/dt(NC_TPF_p6pol_PR_p51_p15_INT) <- (kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_5)+(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_5)+(kcat_sp1_nc*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_5)-(kcat_nc_tfp*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_6)-(kcat_tfp_p6pol*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_7)-(kcat_p6pol_pr*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_8)-(kcat_pr_p51*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_9)-(kcat_p51_p15*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_10)-(kcat_p15_integrase*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_11)
    d/dt(p6pol_PR) <- (kcat_pr_p51*tPRd_p6pol_PR_p51_p15_INT_9)+(kcat_tfp_p6pol*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_7)+(kcat_tfp_p6pol*tPRd_CA_p2_NC_TPF_p6pol_PR_7)+(kcat_tfp_p6pol*tPRd_p2_NC_TPF_p6pol_PR_7)+(kcat_tfp_p6pol*tPRd_NC_TPF_p6pol_PR_7)+(kcat_tfp_p6pol*tPRd_TPF_p6pol_PR_7)+(kcat_pr_p51*tPRd_p6pol_PR_p51_9)+(kcat_pr_p51*tPRd_p6pol_PR_p51_p15_9)-(kcat_p6pol_pr*tPRd_p6pol_PR_8)
    d/dt(NC_TPF) <- (kcat_tfp_p6pol*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_7)+(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_5)+(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_5)+(kcat_sp1_nc*tPRd_p2_NC_TPF_5)+(kcat_tfp_p6pol*tPRd_NC_TPF_p6pol_7)+(kcat_tfp_p6pol*tPRd_NC_TPF_p6pol_PR_7)+(kcat_tfp_p6pol*tPRd_NC_TPF_p6pol_PR_p51_7)+(kcat_tfp_p6pol*tPRd_NC_TPF_p6pol_PR_p51_p15_7)-(kcat_nc_tfp*tPRd_NC_TPF_6)
    d/dt(p2_NC_p1) <- (kcat_sp2_p6gag*tPRd_p2_NC_p1_p6gag_2)+(kcat_ca_sp1*tPRd_MA_CA_p2_NC_p1_4)+(kcat_ca_sp1*tPRd_CA_p2_NC_p1_4)-(kcat_sp1_nc*tPRd_p2_NC_p1_5)-(kcat_nc_sp2*tPRd_p2_NC_p1_1)
    d/dt(CA_p2_NC_p1) <- (kcat_sp2_p6gag*tPRd_CA_p2_NC_p1_p6gag_2)+(kcat_ma_ca*tPRd_MA_CA_p2_NC_p1_3)-(kcat_ca_sp1*tPRd_CA_p2_NC_p1_4)-(kcat_sp1_nc*tPRd_CA_p2_NC_p1_5)-(kcat_nc_sp2*tPRd_CA_p2_NC_p1_1)
    d/dt(p51_p15) <- (kcat_p15_integrase*tPRd_p51_p15_INT_11)+(kcat_pr_p51*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_9)+(kcat_pr_p51*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_9)+(kcat_pr_p51*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_9)+(kcat_pr_p51*tPRd_NC_TPF_p6pol_PR_p51_p15_9)+(kcat_pr_p51*tPRd_TPF_p6pol_PR_p51_p15_9)+(kcat_pr_p51*tPRd_p6pol_PR_p51_p15_9)+(kcat_pr_p51*tPRd_PR_p51_p15_9)-(kcat_p51_p15*tPRd_p51_p15_10)+(koff_rt_heterodimer*RT)-(kon_rt_heterodimer*p51_p15*p51)
    d/dt(MA_CA_p2_NC_TPF_p6pol) <- (kcat_p6pol_pr*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_8)+(kcat_p6pol_pr*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_8)+(kcat_p6pol_pr*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_8)+(kcat_p6pol_pr*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_8)-(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_p6pol_3)-(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_p6pol_4)-(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_p6pol_5)-(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_p6pol_6)-(kcat_tfp_p6pol*tPRd_MA_CA_p2_NC_TPF_p6pol_7)+(kcat_autocleavage_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdPR_p51_p15_INT)+(kcat_autocleavage_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdMA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)
    d/dt(p1_p6gag) <- (kcat_nc_sp2*tPRd_MA_CA_p2_NC_p1_p6gag_1)+(kcat_nc_sp2*tPRd_CA_p2_NC_p1_p6gag_1)+(kcat_nc_sp2*tPRd_p2_NC_p1_p6gag_1)+(kcat_nc_sp2*tPRd_NC_p1_p6gag_1)-(kcat_sp2_p6gag*tPRd_p1_p6gag_2)
    d/dt(TPF_p6pol_PR_p51) <- (kcat_p51_p15*tPRd_TPF_p6pol_PR_p51_p15_INT_10)+(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_6)+(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_6)+(kcat_nc_tfp*tPRd_p2_NC_TPF_p6pol_PR_p51_6)+(kcat_nc_tfp*tPRd_NC_TPF_p6pol_PR_p51_6)+(kcat_p51_p15*tPRd_TPF_p6pol_PR_p51_p15_10)-(kcat_tfp_p6pol*tPRd_TPF_p6pol_PR_p51_7)-(kcat_p6pol_pr*tPRd_TPF_p6pol_PR_p51_8)-(kcat_pr_p51*tPRd_TPF_p6pol_PR_p51_9)
    d/dt(NC_TPF_p6pol) <- (kcat_p6pol_pr*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_8)+(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_p6pol_5)+(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_p6pol_5)+(kcat_sp1_nc*tPRd_p2_NC_TPF_p6pol_5)+(kcat_p6pol_pr*tPRd_NC_TPF_p6pol_PR_8)+(kcat_p6pol_pr*tPRd_NC_TPF_p6pol_PR_p51_8)+(kcat_p6pol_pr*tPRd_NC_TPF_p6pol_PR_p51_p15_8)-(kcat_nc_tfp*tPRd_NC_TPF_p6pol_6)-(kcat_tfp_p6pol*tPRd_NC_TPF_p6pol_7)
    d/dt(NC_TPF_p6pol_PR_p51_p15) <- (kcat_p15_integrase*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_11)+(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_5)+(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_5)+(kcat_sp1_nc*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_5)-(kcat_nc_tfp*tPRd_NC_TPF_p6pol_PR_p51_p15_6)-(kcat_tfp_p6pol*tPRd_NC_TPF_p6pol_PR_p51_p15_7)-(kcat_p6pol_pr*tPRd_NC_TPF_p6pol_PR_p51_p15_8)-(kcat_pr_p51*tPRd_NC_TPF_p6pol_PR_p51_p15_9)-(kcat_p51_p15*tPRd_NC_TPF_p6pol_PR_p51_p15_10)
    d/dt(CA_p2_NC_TPF_p6pol_PR) <- (kcat_pr_p51*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_9)+(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_3)+(kcat_pr_p51*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_9)+(kcat_pr_p51*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_9)-(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_p6pol_PR_4)-(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_p6pol_PR_5)-(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_p6pol_PR_6)-(kcat_tfp_p6pol*tPRd_CA_p2_NC_TPF_p6pol_PR_7)-(kcat_p6pol_pr*tPRd_CA_p2_NC_TPF_p6pol_PR_8)
    d/dt(NC_TPF_p6pol_PR) <- (kcat_pr_p51*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_9)+(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_5)+(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_p6pol_PR_5)+(kcat_sp1_nc*tPRd_p2_NC_TPF_p6pol_PR_5)+(kcat_pr_p51*tPRd_NC_TPF_p6pol_PR_p51_9)+(kcat_pr_p51*tPRd_NC_TPF_p6pol_PR_p51_p15_9)-(kcat_nc_tfp*tPRd_NC_TPF_p6pol_PR_6)-(kcat_tfp_p6pol*tPRd_NC_TPF_p6pol_PR_7)-(kcat_p6pol_pr*tPRd_NC_TPF_p6pol_PR_8)
    d/dt(p2_NC_TPF_p6pol_PR_p51) <- (kcat_p51_p15*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_10)+(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_4)+(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_4)+(kcat_p51_p15*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_10)-(kcat_sp1_nc*tPRd_p2_NC_TPF_p6pol_PR_p51_5)-(kcat_nc_tfp*tPRd_p2_NC_TPF_p6pol_PR_p51_6)-(kcat_tfp_p6pol*tPRd_p2_NC_TPF_p6pol_PR_p51_7)-(kcat_p6pol_pr*tPRd_p2_NC_TPF_p6pol_PR_p51_8)-(kcat_pr_p51*tPRd_p2_NC_TPF_p6pol_PR_p51_9)
    d/dt(PR_p51) <- (kcat_p51_p15*tPRd_PR_p51_p15_INT_10)+(kcat_p6pol_pr*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_8)+(kcat_p6pol_pr*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_8)+(kcat_p6pol_pr*tPRd_p2_NC_TPF_p6pol_PR_p51_8)+(kcat_p6pol_pr*tPRd_NC_TPF_p6pol_PR_p51_8)+(kcat_p6pol_pr*tPRd_TPF_p6pol_PR_p51_8)+(kcat_p6pol_pr*tPRd_p6pol_PR_p51_8)+(kcat_p51_p15*tPRd_PR_p51_p15_10)-(kcat_pr_p51*tPRd_PR_p51_9)-(kon_intermediate_enzyme*PR*PR_p51)+(koff_intermediate_enzyme*PRdPR_p51)-2.0*(kon_intermediate_enzyme*PR_p51*PR_p51)+2.0*(koff_intermediate_enzyme*PR_p51dPR_p51)-(kon_intermediate_enzyme*PR_p51*PR_p51_p15)+(koff_intermediate_enzyme*PR_p51dPR_p51_p15)-(kon_intermediate_enzyme*PR_p51*PR_p51_p15_INT)+(koff_intermediate_enzyme*PR_p51dPR_p51_p15_INT)-(dimIka*inhib_mono*PR_p51)
    d/dt(p2_NC_TPF_p6pol_PR) <- (kcat_pr_p51*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_9)+(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_4)+(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_p6pol_PR_4)+(kcat_pr_p51*tPRd_p2_NC_TPF_p6pol_PR_p51_9)+(kcat_pr_p51*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_9)-(kcat_sp1_nc*tPRd_p2_NC_TPF_p6pol_PR_5)-(kcat_nc_tfp*tPRd_p2_NC_TPF_p6pol_PR_6)-(kcat_tfp_p6pol*tPRd_p2_NC_TPF_p6pol_PR_7)-(kcat_p6pol_pr*tPRd_p2_NC_TPF_p6pol_PR_8)
    d/dt(CA_p2_NC_TPF_p6pol_PR_p51_p15) <- (kcat_p15_integrase*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_11)+(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_3)-(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_4)-(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_5)-(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_6)-(kcat_tfp_p6pol*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_7)-(kcat_p6pol_pr*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_8)-(kcat_pr_p51*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_9)-(kcat_p51_p15*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_10)
    d/dt(NC_p1) <- (kcat_sp2_p6gag*tPRd_NC_p1_p6gag_2)+(kcat_sp1_nc*tPRd_MA_CA_p2_NC_p1_5)+(kcat_sp1_nc*tPRd_CA_p2_NC_p1_5)+(kcat_sp1_nc*tPRd_p2_NC_p1_5)-(kcat_nc_sp2*tPRd_NC_p1_1)
    d/dt(CA_p2) <- (kcat_sp1_nc*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_5)+(kcat_ma_ca*tPRd_MA_CA_p2_3)+(kcat_sp1_nc*tPRd_CA_p2_NC_p1_p6gag_5)+(kcat_sp1_nc*tPRd_CA_p2_NC_5)+(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_5)+(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_p6pol_5)+(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_p6pol_PR_5)+(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_5)+(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_5)+(kcat_sp1_nc*tPRd_CA_p2_NC_p1_5)-(kcat_ca_sp1*tPRd_CA_p2_4)
    d/dt(MA_CA_p2_NC) <- (kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_6)+(kcat_nc_sp2*tPRd_MA_CA_p2_NC_p1_p6gag_1)+(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_6)+(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_p6pol_6)+(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_6)+(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_6)+(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_6)+(kcat_nc_sp2*tPRd_MA_CA_p2_NC_p1_1)-(kcat_ma_ca*tPRd_MA_CA_p2_NC_3)-(kcat_ca_sp1*tPRd_MA_CA_p2_NC_4)-(kcat_sp1_nc*tPRd_MA_CA_p2_NC_5)
    d/dt(CA_p2_NC_TPF) <- (kcat_tfp_p6pol*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_7)+(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_3)+(kcat_tfp_p6pol*tPRd_CA_p2_NC_TPF_p6pol_7)+(kcat_tfp_p6pol*tPRd_CA_p2_NC_TPF_p6pol_PR_7)+(kcat_tfp_p6pol*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_7)+(kcat_tfp_p6pol*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_7)-(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_4)-(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_5)-(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_6)
    d/dt(p2_NC_TPF_p6pol_PR_p51_p15) <- (kcat_p15_integrase*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_11)+(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_4)+(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_4)-(kcat_sp1_nc*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_5)-(kcat_nc_tfp*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_6)-(kcat_tfp_p6pol*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_7)-(kcat_p6pol_pr*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_8)-(kcat_pr_p51*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_9)-(kcat_p51_p15*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_10)
    d/dt(TPF_p6pol) <- (kcat_p6pol_pr*tPRd_TPF_p6pol_PR_p51_p15_INT_8)+(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_p6pol_6)+(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_p6pol_6)+(kcat_nc_tfp*tPRd_p2_NC_TPF_p6pol_6)+(kcat_nc_tfp*tPRd_NC_TPF_p6pol_6)+(kcat_p6pol_pr*tPRd_TPF_p6pol_PR_8)+(kcat_p6pol_pr*tPRd_TPF_p6pol_PR_p51_8)+(kcat_p6pol_pr*tPRd_TPF_p6pol_PR_p51_p15_8)-(kcat_tfp_p6pol*tPRd_TPF_p6pol_7)
    d/dt(MA_CA_p2_NC_TPF) <- (kcat_tfp_p6pol*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_7)+(kcat_tfp_p6pol*tPRd_MA_CA_p2_NC_TPF_p6pol_7)+(kcat_tfp_p6pol*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_7)+(kcat_tfp_p6pol*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_7)+(kcat_tfp_p6pol*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_7)-(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_3)-(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_4)-(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_5)-(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_6)
    d/dt(p6pol_PR_p51_p15_INT) <- (kcat_tfp_p6pol*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_7)+(kcat_tfp_p6pol*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_7)+(kcat_tfp_p6pol*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_7)+(kcat_tfp_p6pol*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_7)+(kcat_tfp_p6pol*tPRd_TPF_p6pol_PR_p51_p15_INT_7)-(kcat_p6pol_pr*tPRd_p6pol_PR_p51_p15_INT_8)-(kcat_pr_p51*tPRd_p6pol_PR_p51_p15_INT_9)-(kcat_p51_p15*tPRd_p6pol_PR_p51_p15_INT_10)-(kcat_p15_integrase*tPRd_p6pol_PR_p51_p15_INT_11)
    d/dt(p51_p15_INT) <- (kcat_pr_p51*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_9)+(kcat_pr_p51*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_9)+(kcat_pr_p51*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_9)+(kcat_pr_p51*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_9)+(kcat_pr_p51*tPRd_TPF_p6pol_PR_p51_p15_INT_9)+(kcat_pr_p51*tPRd_p6pol_PR_p51_p15_INT_9)+(kcat_pr_p51*tPRd_PR_p51_p15_INT_9)-(kcat_p51_p15*tPRd_p51_p15_INT_10)-(kcat_p15_integrase*tPRd_p51_p15_INT_11)
    d/dt(TPF_p6pol_PR) <- (kcat_pr_p51*tPRd_TPF_p6pol_PR_p51_p15_INT_9)+(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_6)+(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_p6pol_PR_6)+(kcat_nc_tfp*tPRd_p2_NC_TPF_p6pol_PR_6)+(kcat_nc_tfp*tPRd_NC_TPF_p6pol_PR_6)+(kcat_pr_p51*tPRd_TPF_p6pol_PR_p51_9)+(kcat_pr_p51*tPRd_TPF_p6pol_PR_p51_p15_9)-(kcat_tfp_p6pol*tPRd_TPF_p6pol_PR_7)-(kcat_p6pol_pr*tPRd_TPF_p6pol_PR_8)
    d/dt(MA_CA_p2_NC_p1_p6gag) <- -(kcat_ma_ca*tPRd_MA_CA_p2_NC_p1_p6gag_3)-(kcat_ca_sp1*tPRd_MA_CA_p2_NC_p1_p6gag_4)-(kcat_sp1_nc*tPRd_MA_CA_p2_NC_p1_p6gag_5)-(kcat_nc_sp2*tPRd_MA_CA_p2_NC_p1_p6gag_1)-(kcat_sp2_p6gag*tPRd_MA_CA_p2_NC_p1_p6gag_2)
    d/dt(CA_p2_NC_TPF_p6pol) <- (kcat_p6pol_pr*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_8)+(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_p6pol_3)+(kcat_p6pol_pr*tPRd_CA_p2_NC_TPF_p6pol_PR_8)+(kcat_p6pol_pr*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_8)+(kcat_p6pol_pr*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_8)-(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_p6pol_4)-(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_p6pol_5)-(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_p6pol_6)-(kcat_tfp_p6pol*tPRd_CA_p2_NC_TPF_p6pol_7)
    d/dt(CA_p2_NC_TPF_p6pol_PR_p51) <- (kcat_p51_p15*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_10)+(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_3)+(kcat_p51_p15*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_10)-(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_4)-(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_5)-(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_6)-(kcat_tfp_p6pol*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_7)-(kcat_p6pol_pr*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_8)-(kcat_pr_p51*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_9)
    d/dt(p6pol_PR_p51_p15) <- (kcat_p15_integrase*tPRd_p6pol_PR_p51_p15_INT_11)+(kcat_tfp_p6pol*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_7)+(kcat_tfp_p6pol*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_7)+(kcat_tfp_p6pol*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_7)+(kcat_tfp_p6pol*tPRd_NC_TPF_p6pol_PR_p51_p15_7)+(kcat_tfp_p6pol*tPRd_TPF_p6pol_PR_p51_p15_7)-(kcat_p6pol_pr*tPRd_p6pol_PR_p51_p15_8)-(kcat_pr_p51*tPRd_p6pol_PR_p51_p15_9)-(kcat_p51_p15*tPRd_p6pol_PR_p51_p15_10)
    d/dt(TPF_p6pol_PR_p51_p15_INT) <- (kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_6)+(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_6)+(kcat_nc_tfp*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_6)+(kcat_nc_tfp*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_6)-(kcat_tfp_p6pol*tPRd_TPF_p6pol_PR_p51_p15_INT_7)-(kcat_p6pol_pr*tPRd_TPF_p6pol_PR_p51_p15_INT_8)-(kcat_pr_p51*tPRd_TPF_p6pol_PR_p51_p15_INT_9)-(kcat_p51_p15*tPRd_TPF_p6pol_PR_p51_p15_INT_10)-(kcat_p15_integrase*tPRd_TPF_p6pol_PR_p51_p15_INT_11)
    d/dt(MA_CA_p2_NC_TPF_p6pol_PR) <- (kcat_pr_p51*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_9)+(kcat_pr_p51*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_9)+(kcat_pr_p51*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_9)-(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_3)-(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_4)-(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_5)-(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_6)-(kcat_tfp_p6pol*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_7)-(kcat_p6pol_pr*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_8)
    d/dt(p15_INT) <- (kcat_p51_p15*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_10)+(kcat_p51_p15*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_10)+(kcat_p51_p15*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_10)+(kcat_p51_p15*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_10)+(kcat_p51_p15*tPRd_TPF_p6pol_PR_p51_p15_INT_10)+(kcat_p51_p15*tPRd_p6pol_PR_p51_p15_INT_10)+(kcat_p51_p15*tPRd_PR_p51_p15_INT_10)+(kcat_p51_p15*tPRd_p51_p15_INT_10)-(kcat_p15_integrase*tPRd_p15_INT_11)
    d/dt(CA_p2_NC_p1_p6gag) <- (kcat_ma_ca*tPRd_MA_CA_p2_NC_p1_p6gag_3)-(kcat_ca_sp1*tPRd_CA_p2_NC_p1_p6gag_4)-(kcat_sp1_nc*tPRd_CA_p2_NC_p1_p6gag_5)-(kcat_nc_sp2*tPRd_CA_p2_NC_p1_p6gag_1)-(kcat_sp2_p6gag*tPRd_CA_p2_NC_p1_p6gag_2)
    d/dt(p2_NC_TPF_p6pol) <- (kcat_p6pol_pr*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_8)+(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_p6pol_4)+(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_p6pol_4)+(kcat_p6pol_pr*tPRd_p2_NC_TPF_p6pol_PR_8)+(kcat_p6pol_pr*tPRd_p2_NC_TPF_p6pol_PR_p51_8)+(kcat_p6pol_pr*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_8)-(kcat_sp1_nc*tPRd_p2_NC_TPF_p6pol_5)-(kcat_nc_tfp*tPRd_p2_NC_TPF_p6pol_6)-(kcat_tfp_p6pol*tPRd_p2_NC_TPF_p6pol_7)
    d/dt(NC_TPF_p6pol_PR_p51) <- (kcat_p51_p15*tPRd_NC_TPF_p6pol_PR_p51_p15_INT_10)+(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_5)+(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_5)+(kcat_sp1_nc*tPRd_p2_NC_TPF_p6pol_PR_p51_5)+(kcat_p51_p15*tPRd_NC_TPF_p6pol_PR_p51_p15_10)-(kcat_nc_tfp*tPRd_NC_TPF_p6pol_PR_p51_6)-(kcat_tfp_p6pol*tPRd_NC_TPF_p6pol_PR_p51_7)-(kcat_p6pol_pr*tPRd_NC_TPF_p6pol_PR_p51_8)-(kcat_pr_p51*tPRd_NC_TPF_p6pol_PR_p51_9)
    d/dt(MA_CA_p2) <- (kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_5)+(kcat_sp1_nc*tPRd_MA_CA_p2_NC_p1_p6gag_5)+(kcat_sp1_nc*tPRd_MA_CA_p2_NC_5)+(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_5)+(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_p6pol_5)+(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_5)+(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_5)+(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_5)+(kcat_sp1_nc*tPRd_MA_CA_p2_NC_p1_5)-(kcat_ma_ca*tPRd_MA_CA_p2_3)-(kcat_ca_sp1*tPRd_MA_CA_p2_4)
    d/dt(TPF_p6pol_PR_p51_p15) <- (kcat_p15_integrase*tPRd_TPF_p6pol_PR_p51_p15_INT_11)+(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_6)+(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_6)+(kcat_nc_tfp*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_6)+(kcat_nc_tfp*tPRd_NC_TPF_p6pol_PR_p51_p15_6)-(kcat_tfp_p6pol*tPRd_TPF_p6pol_PR_p51_p15_7)-(kcat_p6pol_pr*tPRd_TPF_p6pol_PR_p51_p15_8)-(kcat_pr_p51*tPRd_TPF_p6pol_PR_p51_p15_9)-(kcat_p51_p15*tPRd_TPF_p6pol_PR_p51_p15_10)
    d/dt(NC_p1_p6gag) <- (kcat_sp1_nc*tPRd_MA_CA_p2_NC_p1_p6gag_5)+(kcat_sp1_nc*tPRd_CA_p2_NC_p1_p6gag_5)+(kcat_sp1_nc*tPRd_p2_NC_p1_p6gag_5)-(kcat_nc_sp2*tPRd_NC_p1_p6gag_1)-(kcat_sp2_p6gag*tPRd_NC_p1_p6gag_2)
    d/dt(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15) <- (kcat_p15_integrase*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_11)-(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_3)-(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_4)-(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_5)-(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_6)-(kcat_tfp_p6pol*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_7)-(kcat_p6pol_pr*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_8)-(kcat_pr_p51*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_9)-(kcat_p51_p15*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_10)
    d/dt(CA_p2_NC_TPF_p6pol_PR_p51_p15_INT) <- (kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_3)-(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_4)-(kcat_sp1_nc*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_5)-(kcat_nc_tfp*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_6)-(kcat_tfp_p6pol*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_7)-(kcat_p6pol_pr*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_8)-(kcat_pr_p51*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_9)-(kcat_p51_p15*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_10)-(kcat_p15_integrase*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_11)
    d/dt(MA_CA) <- (kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_4)+(kcat_ca_sp1*tPRd_MA_CA_p2_NC_p1_p6gag_4)+(kcat_ca_sp1*tPRd_MA_CA_p2_4)+(kcat_ca_sp1*tPRd_MA_CA_p2_NC_4)+(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_4)+(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_p6pol_4)+(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_4)+(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_4)+(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_4)+(kcat_ca_sp1*tPRd_MA_CA_p2_NC_p1_4)-(kcat_ma_ca*tPRd_MA_CA_3)
    d/dt(p2_NC_p1_p6gag) <- (kcat_ca_sp1*tPRd_MA_CA_p2_NC_p1_p6gag_4)+(kcat_ca_sp1*tPRd_CA_p2_NC_p1_p6gag_4)-(kcat_sp1_nc*tPRd_p2_NC_p1_p6gag_5)-(kcat_nc_sp2*tPRd_p2_NC_p1_p6gag_1)-(kcat_sp2_p6gag*tPRd_p2_NC_p1_p6gag_2)
    d/dt(MA_CA_p2_NC_p1) <- (kcat_sp2_p6gag*tPRd_MA_CA_p2_NC_p1_p6gag_2)-(kcat_ma_ca*tPRd_MA_CA_p2_NC_p1_3)-(kcat_ca_sp1*tPRd_MA_CA_p2_NC_p1_4)-(kcat_sp1_nc*tPRd_MA_CA_p2_NC_p1_5)-(kcat_nc_sp2*tPRd_MA_CA_p2_NC_p1_1)
    d/dt(p6pol_PR_p51) <- (kcat_p51_p15*tPRd_p6pol_PR_p51_p15_INT_10)+(kcat_tfp_p6pol*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_7)+(kcat_tfp_p6pol*tPRd_CA_p2_NC_TPF_p6pol_PR_p51_7)+(kcat_tfp_p6pol*tPRd_p2_NC_TPF_p6pol_PR_p51_7)+(kcat_tfp_p6pol*tPRd_NC_TPF_p6pol_PR_p51_7)+(kcat_tfp_p6pol*tPRd_TPF_p6pol_PR_p51_7)+(kcat_p51_p15*tPRd_p6pol_PR_p51_p15_10)-(kcat_p6pol_pr*tPRd_p6pol_PR_p51_8)-(kcat_pr_p51*tPRd_p6pol_PR_p51_9)
    d/dt(p2_NC_TPF) <- (kcat_tfp_p6pol*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_7)+(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_4)+(kcat_ca_sp1*tPRd_CA_p2_NC_TPF_4)+(kcat_tfp_p6pol*tPRd_p2_NC_TPF_p6pol_7)+(kcat_tfp_p6pol*tPRd_p2_NC_TPF_p6pol_PR_7)+(kcat_tfp_p6pol*tPRd_p2_NC_TPF_p6pol_PR_p51_7)+(kcat_tfp_p6pol*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_7)-(kcat_sp1_nc*tPRd_p2_NC_TPF_5)-(kcat_nc_tfp*tPRd_p2_NC_TPF_6)
    d/dt(MA_CA_p2_NC_TPF_p6pol_PR_p51) <- (kcat_p51_p15*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_10)+(kcat_p51_p15*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_10)-(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_3)-(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_4)-(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_5)-(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_6)-(kcat_tfp_p6pol*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_7)-(kcat_p6pol_pr*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_8)-(kcat_pr_p51*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_9)
    d/dt(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT) <- -(kcat_ma_ca*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_3)-(kcat_ca_sp1*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_4)-(kcat_sp1_nc*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_5)-(kcat_nc_tfp*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_6)-(kcat_tfp_p6pol*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_7)-(kcat_p6pol_pr*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_8)-(kcat_pr_p51*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_9)-(kcat_p51_p15*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_10)-(kcat_p15_integrase*tPRd_MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT_11)-2.0*(kon_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)+2.0*(koff_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdMA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)-(kon_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT*PR_p51_p15_INT)+(koff_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdPR_p51_p15_INT)-(ondimIka*inhib_automono*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)
    d/dt(p2_NC) <- (kcat_nc_tfp*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_INT_6)+(kcat_ca_sp1*tPRd_MA_CA_p2_NC_4)+(kcat_nc_sp2*tPRd_p2_NC_p1_p6gag_1)+(kcat_ca_sp1*tPRd_CA_p2_NC_4)+(kcat_nc_tfp*tPRd_p2_NC_TPF_6)+(kcat_nc_tfp*tPRd_p2_NC_TPF_p6pol_6)+(kcat_nc_tfp*tPRd_p2_NC_TPF_p6pol_PR_6)+(kcat_nc_tfp*tPRd_p2_NC_TPF_p6pol_PR_p51_6)+(kcat_nc_tfp*tPRd_p2_NC_TPF_p6pol_PR_p51_p15_6)+(kcat_nc_sp2*tPRd_p2_NC_p1_1)-(kcat_sp1_nc*tPRd_p2_NC_5)
    d/dt(PRdPR) <- (kon_pr_homodimer*PR*PR)-(koff_pr_homodimer*PRdPR)-(kon_darunavir_pr_dimer*darunavir*PRdPR)+(koff_darunavir_pr_dimer*dar_PRdPR)
    d/dt(PRdPR_p51) <- (kon_intermediate_enzyme*PR*PR_p51)-(koff_intermediate_enzyme*PRdPR_p51)-(kon_darunavir_pr_dimer*darunavir*PRdPR_p51)+(koff_darunavir_pr_dimer*dar_PRdPR_p51)
    d/dt(PRdPR_p51_p15) <- (kon_intermediate_enzyme*PR*PR_p51_p15)-(koff_intermediate_enzyme*PRdPR_p51_p15)-(kon_darunavir_pr_dimer*darunavir*PRdPR_p51_p15)+(koff_darunavir_pr_dimer*dar_PRdPR_p51_p15)
    d/dt(PRdPR_p51_p15_INT) <- (kon_intermediate_enzyme*PR*PR_p51_p15_INT)-(koff_intermediate_enzyme*PRdPR_p51_p15_INT)-(kon_darunavir_pr_dimer*darunavir*PRdPR_p51_p15_INT)+(koff_darunavir_pr_dimer*dar_PRdPR_p51_p15_INT)
    d/dt(PR_p51dPR_p51) <- (kon_intermediate_enzyme*PR_p51*PR_p51)-(koff_intermediate_enzyme*PR_p51dPR_p51)-(kon_darunavir_pr_dimer*darunavir*PR_p51dPR_p51)+(koff_darunavir_pr_dimer*dar_PR_p51dPR_p51)
    d/dt(PR_p51dPR_p51_p15) <- (kon_intermediate_enzyme*PR_p51*PR_p51_p15)-(koff_intermediate_enzyme*PR_p51dPR_p51_p15)-(kon_darunavir_pr_dimer*darunavir*PR_p51dPR_p51_p15)+(koff_darunavir_pr_dimer*dar_PR_p51dPR_p51_p15)
    d/dt(PR_p51dPR_p51_p15_INT) <- (kon_intermediate_enzyme*PR_p51*PR_p51_p15_INT)-(koff_intermediate_enzyme*PR_p51dPR_p51_p15_INT)-(kon_darunavir_pr_dimer*darunavir*PR_p51dPR_p51_p15_INT)+(koff_darunavir_pr_dimer*dar_PR_p51dPR_p51_p15_INT)
    d/dt(PR_p51_p15dPR_p51_p15) <- (kon_intermediate_enzyme*PR_p51_p15*PR_p51_p15)-(koff_intermediate_enzyme*PR_p51_p15dPR_p51_p15)-(kon_darunavir_pr_dimer*darunavir*PR_p51_p15dPR_p51_p15)+(koff_darunavir_pr_dimer*dar_PR_p51_p15dPR_p51_p15)
    d/dt(PR_p51_p15dPR_p51_p15_INT) <- (kon_intermediate_enzyme*PR_p51_p15*PR_p51_p15_INT)-(koff_intermediate_enzyme*PR_p51_p15dPR_p51_p15_INT)-(kon_darunavir_pr_dimer*darunavir*PR_p51_p15dPR_p51_p15_INT)+(koff_darunavir_pr_dimer*dar_PR_p51_p15dPR_p51_p15_INT)
    d/dt(PR_p51_p15_INTdPR_p51_p15_INT) <- (kon_intermediate_enzyme*PR_p51_p15_INT*PR_p51_p15_INT)-(koff_intermediate_enzyme*PR_p51_p15_INTdPR_p51_p15_INT)+(kcat_autocleavage_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdPR_p51_p15_INT)-(kon_darunavir_pr_dimer*darunavir*PR_p51_p15_INTdPR_p51_p15_INT)+(koff_darunavir_pr_dimer*dar_PR_p51_p15_INTdPR_p51_p15_INT)
    d/dt(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdMA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT) <- (kon_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)-(koff_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdMA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)-(kcat_autocleavage_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdMA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)-(onIka*inhib_auto*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdMA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)
    d/dt(MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdPR_p51_p15_INT) <- (kon_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT*PR_p51_p15_INT)-(koff_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdPR_p51_p15_INT)-(kcat_autocleavage_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdPR_p51_p15_INT)+(kcat_autocleavage_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdMA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)-(onIka*inhib_auto*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdPR_p51_p15_INT)
    d/dt(RT) <- (kon_rt_heterodimer*p51_p15*p51)-(koff_rt_heterodimer*RT)
    d/dt(darunavir) <- -(kon_darunavir_pr_dimer*darunavir*PRdPR)-(kon_darunavir_pr_dimer*darunavir*PRdPR_p51)-(kon_darunavir_pr_dimer*darunavir*PRdPR_p51_p15)-(kon_darunavir_pr_dimer*darunavir*PRdPR_p51_p15_INT)-(kon_darunavir_pr_dimer*darunavir*PR_p51dPR_p51)-(kon_darunavir_pr_dimer*darunavir*PR_p51dPR_p51_p15)-(kon_darunavir_pr_dimer*darunavir*PR_p51dPR_p51_p15_INT)-(kon_darunavir_pr_dimer*darunavir*PR_p51_p15dPR_p51_p15)-(kon_darunavir_pr_dimer*darunavir*PR_p51_p15dPR_p51_p15_INT)-(kon_darunavir_pr_dimer*darunavir*PR_p51_p15_INTdPR_p51_p15_INT)+(koff_darunavir_pr_dimer*dar_PRdPR)+(koff_darunavir_pr_dimer*dar_PRdPR_p51)+(koff_darunavir_pr_dimer*dar_PRdPR_p51_p15)+(koff_darunavir_pr_dimer*dar_PRdPR_p51_p15_INT)+(koff_darunavir_pr_dimer*dar_PR_p51dPR_p51)+(koff_darunavir_pr_dimer*dar_PR_p51dPR_p51_p15)+(koff_darunavir_pr_dimer*dar_PR_p51dPR_p51_p15_INT)+(koff_darunavir_pr_dimer*dar_PR_p51_p15dPR_p51_p15)+(koff_darunavir_pr_dimer*dar_PR_p51_p15dPR_p51_p15_INT)+(koff_darunavir_pr_dimer*dar_PR_p51_p15_INTdPR_p51_p15_INT)
    d/dt(dar_PRdPR) <- (kon_darunavir_pr_dimer*darunavir*PRdPR)-(koff_darunavir_pr_dimer*dar_PRdPR)
    d/dt(dar_PRdPR_p51) <- (kon_darunavir_pr_dimer*darunavir*PRdPR_p51)-(koff_darunavir_pr_dimer*dar_PRdPR_p51)
    d/dt(dar_PRdPR_p51_p15) <- (kon_darunavir_pr_dimer*darunavir*PRdPR_p51_p15)-(koff_darunavir_pr_dimer*dar_PRdPR_p51_p15)
    d/dt(dar_PRdPR_p51_p15_INT) <- (kon_darunavir_pr_dimer*darunavir*PRdPR_p51_p15_INT)-(koff_darunavir_pr_dimer*dar_PRdPR_p51_p15_INT)
    d/dt(dar_PR_p51dPR_p51) <- (kon_darunavir_pr_dimer*darunavir*PR_p51dPR_p51)-(koff_darunavir_pr_dimer*dar_PR_p51dPR_p51)
    d/dt(dar_PR_p51dPR_p51_p15) <- (kon_darunavir_pr_dimer*darunavir*PR_p51dPR_p51_p15)-(koff_darunavir_pr_dimer*dar_PR_p51dPR_p51_p15)
    d/dt(dar_PR_p51dPR_p51_p15_INT) <- (kon_darunavir_pr_dimer*darunavir*PR_p51dPR_p51_p15_INT)-(koff_darunavir_pr_dimer*dar_PR_p51dPR_p51_p15_INT)
    d/dt(dar_PR_p51_p15dPR_p51_p15) <- (kon_darunavir_pr_dimer*darunavir*PR_p51_p15dPR_p51_p15)-(koff_darunavir_pr_dimer*dar_PR_p51_p15dPR_p51_p15)
    d/dt(dar_PR_p51_p15dPR_p51_p15_INT) <- (kon_darunavir_pr_dimer*darunavir*PR_p51_p15dPR_p51_p15_INT)-(koff_darunavir_pr_dimer*dar_PR_p51_p15dPR_p51_p15_INT)
    d/dt(dar_PR_p51_p15_INTdPR_p51_p15_INT) <- (kon_darunavir_pr_dimer*darunavir*PR_p51_p15_INTdPR_p51_p15_INT)-(koff_darunavir_pr_dimer*dar_PR_p51_p15_INTdPR_p51_p15_INT)
    d/dt(inhib_mono) <- -(dimIka*inhib_mono*PR)-(dimIka*inhib_mono*PR_p51)-(dimIka*inhib_mono*PR_p51_p15)-(dimIka*inhib_mono*PR_p51_p15_INT)
    d/dt(inhib_auto) <- -(onIka*inhib_auto*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdMA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)-(onIka*inhib_auto*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdPR_p51_p15_INT)
    d/dt(inhib_automono) <- -(ondimIka*inhib_automono*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT)-(ondimIka*inhib_automono*PR_p51_p15_INT)
    d/dt(dummy) <- (kcat_autocleavage_gag_pol*MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INTdPR_p51_p15_INT)

    # --- Derived observables for validation (not states) ---
    # CA.SP1 is the C source's CA_p2 fragment (SP1 = p2); its decay below 5%
    # of initial Gag content (0.05 * Gag0) is the trans-dominant-inhibition
    # maturation criterion. freeCA is liberated capsid monomer; 1 capsid unit
    # = 1500 CA molecules = 1500/2400 * Gag0 mM.
    CASP1  <- CA_p2
    CA_liberated <- CA
    Etot   <- tPRd
    gag_full <- MA_CA_p2_NC_p1_p6gag
    gagpol_full <- MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT

    # --- Initial conditions ---
    MA_CA_p2_NC_p1_p6gag(0) <- rbase_Gag
    MA_CA_p2_NC_TPF_p6pol_PR_p51_p15_INT(0) <- GagPol0
    darunavir(0) <- rbase_darunavir
    inhib_auto(0) <- inhib_auto0
    inhib_mono(0) <- inhib_mono0
    inhib_automono(0) <- inhib_automono0
  })
}
