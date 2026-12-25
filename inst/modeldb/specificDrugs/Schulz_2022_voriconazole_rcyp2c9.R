Schulz_2022_voriconazole_rcyp2c9 <- function() {
  description <- paste(
    "In vitro (recombinant human CYP2C9). Michaelis-Menten enzyme-kinetic",
    "model of voriconazole N-oxidation by recombinant human CYP2C9, with",
    "the authors' conversion of the recombinant intrinsic clearance to its",
    "human-liver-microsome equivalent through intersystem extrapolation",
    "factors (ISEF) derived from the diclofenac 4-hydroxylation marker",
    "reaction, by both the Vmax-ratio and the CLint-ratio definitions:",
    "v = Vmax * S / (Km + S) with Vmax per pmol of CYP and the substrate",
    "concentration S supplied as the covariate CP_VORICONAZOLE_UM.",
    "Siblings: Schulz_2022_voriconazole_rcyp2c19, _rcyp3a4 and _hlm.",
    sep = " "
  )

  reference <- paste(
    "Schulz J, Thomas A, Saleh A, Mikus G, Kloft C, Michelet R.",
    "Towards the Elucidation of the Pharmacokinetics of Voriconazole: A",
    "Quantitative Characterization of Its Metabolism.",
    "Pharmaceutics. 2022;14(3):477. doi:10.3390/pharmaceutics14030477.",
    "PMCID: PMC8948939. Voriconazole Km and Vmax: Table 1, row 'rhCYP2C9'.",
    "Marker-reaction (diclofenac 4-hydroxylation) Km and Vmax in HLM and in",
    "rhCYP2C9: Supplementary Table S3. Hepatic CYP2C9 abundance:",
    "Supplementary Table S1. ISEF and HLM-equivalent clearance equations:",
    "Equations (3)-(5). Printed ISEF and extrapolated clearances used as the",
    "check: Section 3.2.",
    sep = " "
  )

  vignette <- "Schulz_2022_voriconazole_invitro"

  units <- list(
    time = "min",
    dosing = "(none; the voriconazole incubation concentration is supplied as the covariate CP_VORICONAZOLE_UM)",
    concentration = "uM (incubation concentration of voriconazole); the output vNoxide is a velocity in pmol/min/pmol CYP2C9"
  )

  covariateData <- list(
    CP_VORICONAZOLE_UM = list(
      description = "Voriconazole concentration added to the recombinant-enzyme incubation (the substrate concentration S of Equation (2))",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Nominal (added, total) incubation concentration; Km is an apparent constant. Studied concentrations 0.5, 1, 2, 3, 4, 8, 30 and 100 uM.",
      source_name = "[S]"
    )
  )

  paper_specific_parameters <- c("km_rcyp2c9")

  population <- list(
    species = "in vitro (recombinant human CYP2C9)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    system = "Recombinant human CYP2C9 (Corning) at 100 pmol/mL (n = 5) in 50 mM TRIS-HCl, pH 7.5, with an NADPH re-generating system",
    temperature = "37 C",
    kinetic_incubation = "15 and 25 min; voriconazole N-oxide quantified by LC-MS/MS",
    concentration_range = "0.5, 1, 2, 3, 4, 8, 30 and 100 uM voriconazole",
    replication = "Figure 2D: n = 10 per concentration; Km and Vmax estimated by nonlinear least squares (R 'nls')",
    disease_state = "not applicable (in vitro)",
    notes = "Marker-reaction kinetics for the ISEF (Supplementary Section S1): HLM at 0.04 mg/mL and rhCYP2C9 at 2 pmol/mL, diclofenac 0.844-169 uM, sampled at 5 and 10 min. Per pmol of enzyme, CYP2C9 N-oxidises voriconazole 723-fold less efficiently than CYP2C19."
  )

  ini({
    km_rcyp2c9 <- 4.06
    label("Michaelis constant of voriconazole N-oxidation by recombinant CYP2C9 (uM)") # Table 1, rhCYP2C9: KM = 4.06 (3.32-4.81) uM

    vmax_rcyp2c9 <- 0.00705
    label("Maximum velocity of voriconazole N-oxide formation by recombinant CYP2C9, per pmol CYP (pmol/min/pmol)") # Table 1, rhCYP2C9: Vmax = 0.00705 (0.00665-0.00744) pmol/min/pmol

    # Marker reaction diclofenac 4-hydroxylation, estimated in a separate
    # fit and used here only as fixed inputs to the ISEF (Equations 3-4).
    km_mr_hlm <- fixed(4.15)
    label("Km of diclofenac 4-hydroxylation in pooled HLM (uM)") # Table S3, CYP2C9 HLM: KM = 4.15 uM

    vmax_mr_hlm <- fixed(1693)
    label("Vmax of diclofenac 4-hydroxylation in pooled HLM; per mg protein (pmol/min/mg)") # Table S3, CYP2C9 HLM: Vmax = 1693 pmol/min/mg

    km_mr_rcyp <- fixed(2.29)
    label("Km of diclofenac 4-hydroxylation by recombinant CYP2C9 (uM)") # Table S3, rhCYP2C9: KM = 2.29 uM

    vmax_mr_rcyp <- fixed(13.5)
    label("Vmax of diclofenac 4-hydroxylation by recombinant CYP2C9, per pmol CYP (pmol/min/pmol)") # Table S3, rhCYP2C9: Vmax = 13.5 pmol/min/pmol

    abund_cyp2c9 <- fixed(61)
    label("CYP2C9 abundance in human liver microsomes; per mg protein (pmol/mg)") # Table S1: CYP2C9 = 61 pmol/mg

    addSd <- fixed(0)
    label("Additive residual SD of the N-oxide formation velocity, zero because the source reports none, per pmol CYP (pmol/min/pmol)")
  })

  model({
    # Equation (2)
    vNoxide <- vmax_rcyp2c9 * CP_VORICONAZOLE_UM / (km_rcyp2c9 + CP_VORICONAZOLE_UM)

    # Vmax/Km, uL/min/pmol CYP (Section 3.1: 0.00173)
    clint_rcyp2c9 <- vmax_rcyp2c9 / km_rcyp2c9

    # Equation (3), Vmax-based ISEF (Section 3.2: 2.06)
    isef_vmax <- vmax_mr_hlm / (vmax_mr_rcyp * abund_cyp2c9)
    # Equation (4), CLint-based ISEF (Section 3.2: 1.13)
    isef_clint <- (vmax_mr_hlm / km_mr_hlm) / ((vmax_mr_rcyp / km_mr_rcyp) * abund_cyp2c9)

    # Equation (5): HLM-equivalent intrinsic clearance, uL/min/mg protein
    # (Section 3.2: 0.218 with the Vmax ISEF, 0.120 with the CLint ISEF)
    clint_hlm_isef_vmax <- isef_vmax * clint_rcyp2c9 * abund_cyp2c9
    clint_hlm_isef_clint <- isef_clint * clint_rcyp2c9 * abund_cyp2c9

    vNoxide ~ add(addSd)
  })
}
