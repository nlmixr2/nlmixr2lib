Lootens_2022_aflatoxinB1_rcyp1a2 <- function() {
  description <- paste(
    "In vitro (recombinant human CYP1A2 EasyCYP LR bactosomes). Michaelis-Menten",
    "substrate-depletion enzyme-kinetic model for the CYP1A2-mediated",
    "metabolism of aflatoxin B1 (AFB1) in human CYP1A2 low-reductase EasyCYP",
    "bactosomes (Tebu-Bio), together with the complete intersystem",
    "extrapolation factor (ISEF) and well-stirred liver IVIVE cascade to",
    "whole-liver hepatic blood and plasma clearance (Lootens 2022, Equations",
    "1-8 and 10). Parent AFB1 depletion was monitored over 5 min at 10 pmol/mL",
    "recombinant CYP1A2 across 0.5-100 uM AFB1 and fitted via kdep against log",
    "substrate concentration (Youdim and Dodia 2010), yielding Km = 58.2 uM",
    "and Vmax = 199 pmol/min/pmol P450. Scaling with CYP1A2 hepatic abundance",
    "(52 pmol/mg protein), phenacetin-derived ISEFs (Vmax ISEF = 1.42,",
    "CLint ISEF = 1.73), MPPGL = 40 mg/g, liver weight = 1,650 g,",
    "fu,mic = 0.9399, CYP1A2 AAF = 0.72, fu,B = 0.160, QH = 90 L/h and",
    "B:P = 1.03 reproduces the published ISEF-corrected Vmax",
    "(283 pmol/min/pmol P450, 14.7 nmol/(mg*min)), CLint,in vitro,ISEF",
    "(308 uL/(mg*min)), CLH,u,int (1,295 L/h), CLH,u,int,AAF (932 L/h),",
    "CLH,B (56.1 L/h) and CLH,P (57.8 L/h). Sibling models:",
    "Lootens_2022_aflatoxinB1_hlm (pooled HLM) and",
    "Lootens_2022_aflatoxinB1_rcyp3a4 (recombinant CYP3A4 Supersomes).",
    sep = " "
  )

  reference <- paste(
    "Lootens O, De Boevre M, Gasthuys E, Van Bocxlaer J, Vermeulen A,",
    "De Saeger S. Unravelling the pharmacokinetics of aflatoxin B1: In vitro",
    "determination of Michaelis-Menten constants, intrinsic clearance and the",
    "metabolic contribution of CYP1A2 and CYP3A4 in pooled human liver",
    "microsomes. Front Microbiol. 2022;13:988083.",
    "doi:10.3389/fmicb.2022.988083. PMID: 36110298. PMCID: PMC9469084.",
    "Km and Vmax estimates: Abstract, Table 3, Figure 3F, Discussion.",
    "ISEF and IVIVE equations: Methods, 'Applied formulas', Equations 1-8",
    "and 10. Hepatic clearances and scaling constants: Tables 3 and 5, Results.",
    sep = " "
  )

  vignette <- "Lootens_2022_aflatoxinB1_invitro"

  paper_specific_parameters <- c(
    "aaf_cyp1a2",
    "liverwt"
  )

  units <- list(
    time = "min",
    dosing = "uM",
    concentration = "uM"
  )

  # Static in vitro recombinant-CYP incubation: the "dose" is the initial
  # AFB1 concentration (uM) spiked into the incubation at t = 0.
  dosing <- c("aflatoxinB1")

  # Single ODE state holding AFB1 concentration in the incubation medium (uM).
  paper_specific_compartments <- c("aflatoxinB1")

  compartmentData <- list(
    aflatoxinB1 = list(
      analyte = "aflatoxin B1",
      units = "uM",
      specimen = "administration site",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (recombinant human CYP1A2 EasyCYP LR bactosomes)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = "Human CYP1A2 low-reductase (LR) EasyCYP bactosomes (Tebu-Bio, 1,000 pmol/mL stock) diluted to 10 pmol/mL final concentration in 0.2 M phosphate buffer (pH 7.4) with 1.15% KCl and 5 mM NADPH",
    temperature = "37 C",
    incubation_time = "5 min",
    concentration_range = "0.5 to 100 uM aflatoxin B1",
    replication = "Triplicate incubations; substrate depletion quantified by UPLC-MS/MS (zearalanone internal standard); nonlinear regression on kdep vs log[AFB1] performed in Excel Solver (Youdim and Dodia 2010)",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "Phenacetin (CYP1A2 probe; rhCYP1A2 Km 48.9 uM, Vmax 11.6 pmol/min/pmol",
      "P450; HLM Km 40.0 uM, Vmax 856 pmol/min/mg) was assayed in the same",
      "bactosome lot to derive Vmax ISEF = 1.42 (Eq. 7) and CLint ISEF = 1.73",
      "(Eq. 8) using the SimCYP hepatic CYP1A2 abundance of 52 pmol/mg protein.",
      "Note a unit typo in Results text: 'Vmax,ISEF of 14.7 pmol/min/pmol P450'",
      "actually states the per-mg-protein value 14.7 nmol/(mg*min) shown in",
      "Table 3, whereas the Abstract and Conclusion correctly report",
      "283 pmol/min/pmol P450 (= 199 * 1.42). The bactosome-extrapolated AFB1",
      "hepatic blood clearance (56.1 L/h) is 1.46-fold higher than the HLM",
      "CYP1A2 estimate (38.5 L/h).",
      sep = " "
    )
  )

  ini({
    # ---- Fitted Michaelis-Menten parameters in CYP1A2 bactosomes ----
    # Nonlinear regression on kdep vs log[AFB1] in Excel Solver (Youdim and
    # Dodia 2010). Point estimates only; no SE or RSE is printed.
    km_cyp1a2 <- 58.2
    label("Michaelis constant for aflatoxin B1 depletion in recombinant CYP1A2 bactosomes (uM)") # Abstract, Table 3, Discussion: Km = 58.2 uM
    vmax_cyp1a2 <- 199
    label("Maximum velocity of aflatoxin B1 depletion in recombinant CYP1A2 bactosomes; pmol/min/pmol CYP1A2 (pmol/min/pmol)") # Discussion: Vmax = 199 pmol/min/pmol P450 (Table 3 expresses per mg protein using 52 pmol/mg: 10.4 nmol/(mg.min))

    # ---- Assay design and ISEF / IVIVE scaling constants ----
    conc_cyp_incubation <- fixed(10)
    label("Recombinant CYP1A2 concentration of the kinetic incubation (pmol/mL)") # Methods 'Sample preparation and clean-up Km-Vmax-experiments': 50 uL of 50 pmol/mL achieving 10 pmol/mL final
    abund_cyp1a2 <- fixed(52)
    label("Hepatic microsomal CYP1A2 abundance, SimCYP default; per mg protein (pmol/mg)") # Results: CYP1A2 abundance = 52 pmol/mg protein (SimCYP)
    isef_vmax <- fixed(1.42)
    label("Intersystem extrapolation factor on Vmax for CYP1A2 bactosomes from phenacetin probe, Eq. 7 (unitless)") # Results, Discussion: Vmax ISEF = 1.42
    isef_clint <- fixed(1.73)
    label("Intersystem extrapolation factor on CLint for CYP1A2 bactosomes from phenacetin probe, Eq. 8 (unitless)") # Results, Discussion: CLint ISEF = 1.73
    aaf_cyp1a2 <- fixed(0.72)
    label("Activity adjustment factor for CYP1A2 derived from phenacetin probe in HLM, Eq. 6 (unitless)") # Results, Eq. 6: AAF = 0.72
    mppgl <- fixed(40)
    label("Microsomal protein per gram of human liver (mg/g)") # Methods 'Applied formulas', Eq. 2: MPPGL = 40 mg/g (Kazmi 2015)
    liverwt <- fixed(1650)
    label("Human liver weight (g)") # Methods 'Applied formulas', Eq. 2: LW = 1,650 g (Kazmi 2015)
    fu_microsomes <- fixed(0.9399)
    label("Fraction of aflatoxin B1 unbound in microsomal incubation, SimCYP Eq. 3 neutral-compound estimate (unitless)") # Results, Eq. 3: fu,mic = 0.9399 (Table 5 rounds to 0.940)
    fu_blood <- fixed(0.160)
    label("Fraction of aflatoxin B1 unbound in human blood, taken from Gilbert-Sandoval 2020 (unitless)") # Results, Table 5: fu,B = 0.160 (Gilbert-Sandoval et al. 2020)
    bpr <- fixed(1.03)
    label("Blood-to-plasma concentration ratio of aflatoxin B1, SimCYP estimate (unitless)") # Table 5: B:P = 1.03 (SimCYP)
    q_hepatic <- fixed(90)
    label("Human hepatic blood flow (L/h)") # Methods 'Applied formulas', Eq. 10: QH = 90 L/h

    # ---- Residual error ----
    addSd <- fixed(0)
    label("Additive residual SD of aflatoxin B1 incubation concentration; not reported by source (uM)") # Not reported: Excel Solver fit reports point estimates only
  })

  model({
    # 1. Instantaneous Michaelis-Menten velocity per pmol CYP1A2
    #    (pmol/min/pmol) and first-order substrate depletion rate constant kdep
    #    (1/min; Figure 3F, Youdim and Dodia 2010).
    v_dep <- vmax_cyp1a2 * aflatoxinB1 / (km_cyp1a2 + aflatoxinB1)
    kdep <- (vmax_cyp1a2 / (km_cyp1a2 + aflatoxinB1)) * conc_cyp_incubation / 1000

    # 2. Volumetric depletion ODE (uM/min).
    #    vmax_cyp1a2 [pmol/(min*pmol)] * cyp_inc [pmol/mL] = pmol/(min*mL);
    #    dividing by 1000 converts to uM/min.
    rate_dep <- v_dep * conc_cyp_incubation / 1000
    d/dt(aflatoxinB1) <- -rate_dep

    # 3. Complete ISEF + IVIVE cascade (Equations 1, 2, 4, 6-8, 10; Tables 3, 5).
    vmax_isef_pmol <- vmax_cyp1a2 * isef_vmax
    vmax_hlm_equiv <- vmax_cyp1a2 * abund_cyp1a2 / 1000
    vmax_isef_mg <- vmax_isef_pmol * abund_cyp1a2 / 1000

    #    HLM-equivalent intrinsic clearance before and after CLint ISEF, uL/(mg*min).
    clint_in_vitro <- vmax_cyp1a2 * abund_cyp1a2 / km_cyp1a2
    clint_in_vitro_isef <- clint_in_vitro * isef_clint

    #    Whole-liver intrinsic, unbound intrinsic, and AAF-corrected clearances (L/h).
    clh_int <- clint_in_vitro_isef * mppgl * liverwt * 60 * 1e-6
    clh_int_unbound <- clh_int / fu_microsomes
    clh_int_aaf_unbound <- clh_int_unbound * aaf_cyp1a2

    #    Eq. 10: Well-stirred whole-liver hepatic blood clearance (L/h).
    clh_b <- q_hepatic * fu_blood * clh_int_aaf_unbound / (q_hepatic + fu_blood * clh_int_aaf_unbound)

    #    Whole-liver hepatic plasma clearance (L/h; Table 5: CLH,P = CLH,B * B:P).
    clh_p <- clh_b * bpr

    # 4. Observation: measured aflatoxin B1 concentration in the incubation (uM).
    Cc <- aflatoxinB1
    Cc ~ add(addSd)
  })
}
