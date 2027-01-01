Lootens_2022_aflatoxinB1_rcyp3a4 <- function() {
  description <- paste(
    "In vitro (recombinant human CYP3A4 Supersomes). Michaelis-Menten",
    "substrate-depletion enzyme-kinetic model for the CYP3A4-mediated",
    "metabolism of aflatoxin B1 (AFB1) in Corning CYP3A4 + oxidoreductase",
    "Supersomes, together with the complete intersystem extrapolation factor",
    "(ISEF) and well-stirred liver IVIVE cascade to whole-liver hepatic blood",
    "and plasma clearance (Lootens 2022, Equations 1-8 and 10). Parent AFB1",
    "depletion was monitored over 5 min at 30 pmol/mL recombinant CYP3A4",
    "across 0.5-100 uM AFB1 and fitted via kdep against log substrate",
    "concentration (Youdim and Dodia 2010), yielding Km = 49.6 uM and",
    "Vmax = 88.1 pmol/min/pmol P450. Scaling with CYP3A4 hepatic abundance",
    "(137 pmol/mg protein), midazolam-derived ISEFs (Vmax ISEF = 0.495,",
    "CLint ISEF = 0.737), MPPGL = 40 mg/g, liver weight = 1,650 g,",
    "fu,mic = 0.9399, CYP3A4 AAF = 0.84, fu,B = 0.160, QH = 90 L/h and",
    "B:P = 1.03 reproduces the published ISEF-corrected Vmax",
    "(43.6 pmol/min/pmol P450, 5.97 nmol/(mg*min)), CLint,in vitro,ISEF",
    "(179 uL/(mg*min)), CLH,u,int (755 L/h), CLH,u,int,AAF (634 L/h),",
    "CLH,B (47.7 L/h) and CLH,P (49.1 L/h). Sibling models:",
    "Lootens_2022_aflatoxinB1_hlm (pooled HLM) and",
    "Lootens_2022_aflatoxinB1_rcyp1a2 (recombinant CYP1A2 bactosomes).",
    sep = " "
  )

  reference <- paste(
    "Lootens O, De Boevre M, Gasthuys E, Van Bocxlaer J, Vermeulen A,",
    "De Saeger S. Unravelling the pharmacokinetics of aflatoxin B1: In vitro",
    "determination of Michaelis-Menten constants, intrinsic clearance and the",
    "metabolic contribution of CYP1A2 and CYP3A4 in pooled human liver",
    "microsomes. Front Microbiol. 2022;13:988083.",
    "doi:10.3389/fmicb.2022.988083. PMID: 36110298. PMCID: PMC9469084.",
    "Km and Vmax estimates: Abstract, Table 3, Figure 3E, Discussion.",
    "ISEF and IVIVE equations: Methods, 'Applied formulas', Equations 1-8",
    "and 10. Hepatic clearances and scaling constants: Tables 3 and 5, Results.",
    sep = " "
  )

  vignette <- "Lootens_2022_aflatoxinB1_invitro"

  paper_specific_parameters <- c(
    "aaf_cyp3a4",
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
    species = "in vitro (recombinant human CYP3A4 Supersomes)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = "Supersomes human CYP3A4 + oxidoreductase (Corning, 1,000 pmol/mL stock) diluted to 30 pmol/mL final concentration in 0.2 M phosphate buffer (pH 7.4) with 1.15% KCl and 5 mM NADPH",
    temperature = "37 C",
    incubation_time = "5 min",
    concentration_range = "0.5 to 100 uM aflatoxin B1",
    replication = "Triplicate incubations; substrate depletion quantified by UPLC-MS/MS (zearalanone internal standard); nonlinear regression on kdep vs log[AFB1] performed in Excel Solver (Youdim and Dodia 2010)",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "Midazolam (CYP3A4 probe; rhCYP3A4 Km 3.20 uM, Vmax 14.1 pmol/min/pmol",
      "P450; HLM Km 2.15 uM, Vmax 956 pmol/min/mg) was assayed in the same",
      "Supersome lot to derive Vmax ISEF = 0.495 (Eq. 7) and CLint ISEF = 0.737",
      "(Eq. 8) using the SimCYP hepatic CYP3A4 abundance of 137 pmol/mg protein.",
      "The resulting Supersome-extrapolated AFB1 hepatic blood clearance",
      "(47.7 L/h) is 1.19-fold higher than the HLM CYP3A4 estimate (40.0 L/h).",
      sep = " "
    )
  )

  ini({
    # ---- Fitted Michaelis-Menten parameters in CYP3A4 Supersomes ----
    # Nonlinear regression on kdep vs log[AFB1] in Excel Solver (Youdim and
    # Dodia 2010). Point estimates only; no SE or RSE is printed.
    km_cyp3a4 <- 49.6
    label("Michaelis constant for aflatoxin B1 depletion in recombinant CYP3A4 Supersomes (uM)") # Abstract, Table 3, Discussion: Km = 49.6 uM
    vmax_cyp3a4 <- 88.1
    label("Maximum velocity of aflatoxin B1 depletion in recombinant CYP3A4 Supersomes; pmol/min/pmol CYP3A4 (pmol/min/pmol)") # Discussion: Vmax = 88.1 pmol/min/pmol P450 (Table 3 expresses per mg protein using 137 pmol/mg: 12.1 nmol/(mg.min))

    # ---- Assay design and ISEF / IVIVE scaling constants ----
    conc_cyp_incubation <- fixed(30)
    label("Recombinant CYP3A4 concentration of the kinetic incubation (pmol/mL)") # Methods 'Sample preparation and clean-up Km-Vmax-experiments': 50 uL of 150 pmol/mL achieving 30 pmol/mL final
    abund_cyp3a4 <- fixed(137)
    label("Hepatic microsomal CYP3A4 abundance, SimCYP default; per mg protein (pmol/mg)") # Results: CYP3A4 abundance = 137 pmol/mg protein (SimCYP)
    isef_vmax <- fixed(0.495)
    label("Intersystem extrapolation factor on Vmax for CYP3A4 Supersomes from midazolam probe, Eq. 7 (unitless)") # Results, Discussion: Vmax ISEF = 0.495
    isef_clint <- fixed(0.737)
    label("Intersystem extrapolation factor on CLint for CYP3A4 Supersomes from midazolam probe, Eq. 8 (unitless)") # Results, Discussion: CLint ISEF = 0.737
    aaf_cyp3a4 <- fixed(0.84)
    label("Activity adjustment factor for CYP3A4 derived from midazolam probe in HLM, Eq. 6 (unitless)") # Results, Eq. 6: AAF = 0.84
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
    # 1. Instantaneous Michaelis-Menten velocity per pmol CYP3A4
    #    (pmol/min/pmol) and first-order substrate depletion rate constant kdep
    #    (1/min; Figure 3E, Youdim and Dodia 2010).
    v_dep <- vmax_cyp3a4 * aflatoxinB1 / (km_cyp3a4 + aflatoxinB1)
    kdep <- (vmax_cyp3a4 / (km_cyp3a4 + aflatoxinB1)) * conc_cyp_incubation / 1000

    # 2. Volumetric depletion ODE (uM/min).
    #    vmax_cyp3a4 [pmol/(min*pmol)] * cyp_inc [pmol/mL] = pmol/(min*mL);
    #    dividing by 1000 converts to uM/min.
    rate_dep <- v_dep * conc_cyp_incubation / 1000
    d/dt(aflatoxinB1) <- -rate_dep

    # 3. Complete ISEF + IVIVE cascade (Equations 1, 2, 4, 6-8, 10; Tables 3, 5).
    vmax_isef_pmol <- vmax_cyp3a4 * isef_vmax
    vmax_hlm_equiv <- vmax_cyp3a4 * abund_cyp3a4 / 1000
    vmax_isef_mg <- vmax_isef_pmol * abund_cyp3a4 / 1000

    #    HLM-equivalent intrinsic clearance before and after CLint ISEF, uL/(mg*min).
    clint_in_vitro <- vmax_cyp3a4 * abund_cyp3a4 / km_cyp3a4
    clint_in_vitro_isef <- clint_in_vitro * isef_clint

    #    Whole-liver intrinsic, unbound intrinsic, and AAF-corrected clearances (L/h).
    clh_int <- clint_in_vitro_isef * mppgl * liverwt * 60 * 1e-6
    clh_int_unbound <- clh_int / fu_microsomes
    clh_int_aaf_unbound <- clh_int_unbound * aaf_cyp3a4

    #    Eq. 10: Well-stirred whole-liver hepatic blood clearance (L/h).
    clh_b <- q_hepatic * fu_blood * clh_int_aaf_unbound / (q_hepatic + fu_blood * clh_int_aaf_unbound)

    #    Whole-liver hepatic plasma clearance (L/h; Table 5: CLH,P = CLH,B * B:P).
    clh_p <- clh_b * bpr

    # 4. Observation: measured aflatoxin B1 concentration in the incubation (uM).
    Cc <- aflatoxinB1
    Cc ~ add(addSd)
  })
}
