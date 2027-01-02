Lootens_2022_aflatoxinB1_hlm <- function() {
  description <- paste(
    "In vitro (pooled human liver microsomes, 150 donors). Michaelis-Menten",
    "substrate-depletion enzyme-kinetic model for the phase I hepatic",
    "metabolism of aflatoxin B1 (AFB1) in pooled human liver microsomes",
    "(Corning UltraPool HLM 150), together with the complete in-vitro-to-in-vivo",
    "extrapolation (IVIVE) cascade to whole-liver hepatic blood and plasma",
    "clearance via the well-stirred liver model (Lootens 2022, Equations 1-6",
    "and 9). Because commercial analytical standards were unavailable for all",
    "AFB1 metabolites, the authors monitored parent AFB1 depletion over 5 min",
    "at 0.5 mg/mL microsomal protein across 0.5-50 uM AFB1 and fitted the",
    "initial first-order depletion rate constant kdep against substrate",
    "concentration (Youdim and Dodia 2010), yielding Km = 40.9 uM and",
    "Vmax = 11,536 pmol/(mg*min) (11.5 nmol/(mg*min)). Chemical inhibition",
    "assays with ketoconazole and alpha-naphthoflavone assigned 45% of HLM",
    "AFB1 intrinsic clearance to CYP3A4/3A5 and 49% to CYP1A2 (94% total).",
    "Applying the probe-derived activity adjustment factors (AAF 0.84 for",
    "CYP3A4 from midazolam; 0.72 for CYP1A2 from phenacetin), MPPGL = 40 mg/g,",
    "liver weight = 1,650 g, fu,mic = 0.9399, fu,B = 0.160, QH = 90 L/h and",
    "B:P = 1.03 reproduces the published pathway-specific well-stirred hepatic",
    "blood clearances (40.0 L/h CYP3A4, 38.5 L/h CYP1A2) and plasma clearances",
    "(41.2 L/h, 39.6 L/h). Sibling models: Lootens_2022_aflatoxinB1_rcyp3a4",
    "(recombinant CYP3A4 Supersomes) and Lootens_2022_aflatoxinB1_rcyp1a2",
    "(recombinant CYP1A2 EasyCYP bactosomes).",
    sep = " "
  )

  reference <- paste(
    "Lootens O, De Boevre M, Gasthuys E, Van Bocxlaer J, Vermeulen A,",
    "De Saeger S. Unravelling the pharmacokinetics of aflatoxin B1: In vitro",
    "determination of Michaelis-Menten constants, intrinsic clearance and the",
    "metabolic contribution of CYP1A2 and CYP3A4 in pooled human liver",
    "microsomes. Front Microbiol. 2022;13:988083.",
    "doi:10.3389/fmicb.2022.988083. PMID: 36110298. PMCID: PMC9469084.",
    "Km and Vmax estimates: Abstract, Table 3, Figure 2E, Discussion.",
    "IVIVE equations: Methods, 'Applied formulas', Equations 1-6 and 9.",
    "Hepatic clearances and scaling constants: Tables 3-5 and Results.",
    "CYP3A4/3A5 (45%) and CYP1A2 (49%) metabolic contributions: Results,",
    "'AFB1 inhibition assays'.",
    sep = " "
  )

  vignette <- "Lootens_2022_aflatoxinB1_invitro"

  paper_specific_parameters <- c(
    "liverwt",
    "aaf_cyp3a4",
    "aaf_cyp1a2"
  )

  units <- list(
    time = "min",
    dosing = "uM",
    concentration = "uM"
  )

  # Static in vitro microsomal incubation: the "dose" is the initial AFB1
  # concentration (uM) spiked into the incubation at t = 0. Same convention
  # as Zhou_2015_bms911543_hlm.R and Hyland_2008_maraviroc_hlm.R.
  dosing <- c("aflatoxinB1")

  # A microsomal incubation has no body compartments; the single ODE state is
  # the AFB1 concentration in the incubation medium (uM).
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
    species = "in vitro (pooled human liver microsomes, 150 donors)",
    n_subjects = 150L,
    n_studies = 1L,
    system = "Pooled human liver microsomes (Corning UltraPool HLM 150, mixed gender) at 0.5 mg/mL microsomal protein in 0.2 M phosphate buffer (pH 7.4) with 1.15% KCl and 5 mM NADPH",
    temperature = "37 C",
    incubation_time = "5 min (selected from 0-45 min linearity experiments at 0.25 and 0.50 mg/mL, Figure 1C); 10 min for chemical inhibition assays",
    concentration_range = "0.5 to 50 uM aflatoxin B1 for HLM Km-Vmax experiments; 5 uM for linearity and chemical inhibition assays",
    replication = "Triplicate incubations; substrate depletion quantified by UPLC-MS/MS (Waters Acquity / Xevo TQ-S, zearalanone internal standard); nonlinear regression on kdep vs log[AFB1] performed in Excel Solver (Youdim and Dodia 2010)",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "The Abstract misprints the chosen HLM microsomal protein concentration",
      "for AFB1 as 0.25 mg/mL; Methods ('Sample preparation and clean-up",
      "Km-Vmax-experiments'), Results ('Determination of optimal incubation",
      "conditions') and Equation 3 (fu,mic = 0.9399 at logP = 1.60) all confirm",
      "0.5 mg/mL. CYP probe substrates midazolam (CYP3A4; HLM Km 2.15 uM,",
      "Vmax 956 pmol/min/mg at 0.25 mg/mL, 5 min) and phenacetin (CYP1A2; HLM",
      "Km 40.0 uM, Vmax 856 pmol/min/mg at 0.5 mg/mL, 20 min) were run in",
      "parallel to validate the assay and determine AAFs (0.84 for CYP3A4,",
      "0.72 for CYP1A2). Chemical inhibition with 1 uM ketoconazole and 5 uM",
      "alpha-naphthoflavone attributed 45% of HLM AFB1 metabolism to CYP3A4/3A5",
      "and 49% to CYP1A2 (94% total; remaining 6% attributed in Discussion to",
      "other enzymes such as CYP2A13).",
      sep = " "
    )
  )

  ini({
    # ---- Fitted Michaelis-Menten parameters in pooled HLM ----
    # Nonlinear regression on kdep vs log[AFB1] in Excel Solver (Youdim and
    # Dodia 2010). Point estimates only; no SE or RSE is printed.
    km_hlm <- 40.9
    label("Michaelis constant for aflatoxin B1 depletion in pooled human liver microsomes (uM)") # Abstract, Table 3, Discussion: Km = 40.9 uM
    vmax_hlm <- 11536
    label("Maximum velocity of aflatoxin B1 depletion in pooled human liver microsomes; per mg protein (pmol/min/mg)") # Abstract, Discussion: Vmax = 11,536 pmol/(mg.min); Table 3 prints 11.5 nmol/(mg.min)

    # ---- Assay design and IVIVE physiological scaling constants ----
    prot_inc <- fixed(0.5)
    label("Microsomal protein concentration of the kinetic incubation (mg/mL)") # Methods 'Sample preparation and clean-up Km-Vmax-experiments', Results: 0.5 mg/mL (corroborated by Eq. 3 fu,mic = 0.9399)
    mppgl <- fixed(40)
    label("Microsomal protein per gram of human liver (mg/g)") # Methods 'Applied formulas', Eq. 2, Table 4: MPPGL = 40 mg/g (Kazmi 2015)
    liverwt <- fixed(1650)
    label("Human liver weight (g)") # Methods 'Applied formulas', Eq. 2, Table 4: LW = 1,650 g (Kazmi 2015)
    fu_microsomes <- fixed(0.9399)
    label("Fraction of aflatoxin B1 unbound in microsomal incubation at 0.5 mg/mL, SimCYP Eq. 3 neutral-compound estimate (unitless)") # Results 'Determination of optimal incubation conditions', Eq. 3: fu,mic = 0.9399 (Table 5 rounds to 0.940)
    fu_blood <- fixed(0.160)
    label("Fraction of aflatoxin B1 unbound in human blood, taken from Gilbert-Sandoval 2020 (unitless)") # Results, Table 5: fu,B = 0.160 (Gilbert-Sandoval et al. 2020)
    bpr <- fixed(1.03)
    label("Blood-to-plasma concentration ratio of aflatoxin B1, SimCYP estimate (unitless)") # Table 5: B:P = 1.03 (SimCYP)
    q_hepatic <- fixed(90)
    label("Human hepatic blood flow (L/h)") # Methods 'Applied formulas', Eq. 9: QH = 90 L/h

    # ---- CYP isoform contributions (inhibition assays) and probe AAFs ----
    fm_cyp3a4 <- fixed(0.45)
    label("Fraction of aflatoxin B1 microsomal clearance mediated by CYP3A4/3A5, ketoconazole inhibition assay (fraction)") # Abstract, Results 'AFB1 inhibition assays': 45%
    fm_cyp1a2 <- fixed(0.49)
    label("Fraction of aflatoxin B1 microsomal clearance mediated by CYP1A2, alpha-naphthoflavone inhibition assay (fraction)") # Abstract, Results 'AFB1 inhibition assays': 49%
    aaf_cyp3a4 <- fixed(0.84)
    label("Activity adjustment factor for CYP3A4 derived from midazolam probe in HLM, Eq. 6 (unitless)") # Results, Eq. 6: AAF = 0.84
    aaf_cyp1a2 <- fixed(0.72)
    label("Activity adjustment factor for CYP1A2 derived from phenacetin probe in HLM, Eq. 6 (unitless)") # Results, Eq. 6: AAF = 0.72

    # ---- Residual error ----
    # No residual-error variance or bioanalytical CV is reported for the fit.
    # Held at zero so the model returns the deterministic published curve.
    addSd <- fixed(0)
    label("Additive residual SD of aflatoxin B1 incubation concentration; not reported by source (uM)") # Not reported: Excel Solver fit reports point estimates only
  })

  model({
    # 1. Instantaneous Michaelis-Menten velocity per mg microsomal protein
    #    (pmol/min/mg) and first-order substrate depletion rate constant kdep
    #    (1/min; Figure 2E, Youdim and Dodia 2010).
    v_dep <- vmax_hlm * aflatoxinB1 / (km_hlm + aflatoxinB1)
    kdep <- (vmax_hlm / (km_hlm + aflatoxinB1)) * prot_inc / 1000

    # 2. Volumetric depletion ODE (uM/min).
    #    vmax_hlm [pmol/(min*mg)] * prot_inc [mg/mL] = pmol/(min*mL) = nM/min;
    #    dividing by 1000 converts to uM/min.
    rate_dep <- v_dep * prot_inc / 1000
    d/dt(aflatoxinB1) <- -rate_dep

    # 3. Complete IVIVE cascade (Equations 1, 2, 4, 6, 9; Tables 3-5).
    #    Eq. 1: CLint,in vitro in uL/(mg*min) (pmol/(mg*min) / (pmol/uL)).
    clint_in_vitro <- vmax_hlm / km_hlm

    #    Eq. 2: Whole-liver in vivo intrinsic hepatic clearance (L/h).
    clh_int <- clint_in_vitro * mppgl * liverwt * 60 * 1e-6

    #    Eq. 4: Unbound whole-liver intrinsic hepatic clearance (L/h).
    clh_int_unbound <- clh_int / fu_microsomes

    #    Pathway-apportioned unbound intrinsic clearances from inhibition assay.
    clh_int_cyp3a4_unbound <- clh_int_unbound * fm_cyp3a4
    clh_int_cyp1a2_unbound <- clh_int_unbound * fm_cyp1a2

    #    AAF-corrected unbound intrinsic clearances (Eq. 6).
    clh_int_aaf_cyp3a4_unbound <- clh_int_cyp3a4_unbound * aaf_cyp3a4
    clh_int_aaf_cyp1a2_unbound <- clh_int_cyp1a2_unbound * aaf_cyp1a2

    #    Eq. 9: Well-stirred whole-liver hepatic blood clearance (L/h).
    clh_b_cyp3a4 <- q_hepatic * fu_blood * clh_int_aaf_cyp3a4_unbound /
      (q_hepatic + fu_blood * clh_int_aaf_cyp3a4_unbound)
    clh_b_cyp1a2 <- q_hepatic * fu_blood * clh_int_aaf_cyp1a2_unbound /
      (q_hepatic + fu_blood * clh_int_aaf_cyp1a2_unbound)

    #    Whole-liver hepatic plasma clearance (L/h; Table 5: CLH,P = CLH,B * B:P).
    clh_p_cyp3a4 <- clh_b_cyp3a4 * bpr
    clh_p_cyp1a2 <- clh_b_cyp1a2 * bpr

    # 4. Observation: measured aflatoxin B1 concentration in the incubation (uM).
    Cc <- aflatoxinB1
    Cc ~ add(addSd)
  })
}
